"""NetPharm Dock - core logic (no Streamlit imports, so it can be unit-tested).

Pipeline: NetPharm Pro report -> hub genes + ligand SMILES -> RCSB structures -> receptor/ligand PDBQT
(Open Babel) -> AutoDock Vina -> ranked scores + poses.
Nothing is invented: any failed web call or preparation step raises DockError with the reason.
"""
from __future__ import annotations

import io
import json
import os
import re
import tempfile
import zipfile
from datetime import date
from importlib.metadata import version as _pkg_version

import numpy as np
import pandas as pd
import requests

HEADERS = {"User-Agent": "NetPharmDock/1.0 (academic research tool)"}
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_CORE = "https://data.rcsb.org/rest/v1/core/entry/"
RCSB_FILES = "https://files.rcsb.org/download/"
_WATER = {"HOH", "WAT", "DOD", "H2O"}
_ADDITIVES = {"SO4", "PO4", "GOL", "EDO", "PEG", "PG4", "PGE", "ACT", "DMS", "CL", "NA", "MG", "ZN", "CA", "K",
              "TRS", "MES", "FMT", "EPE", "BME", "NO3", "IOD", "BR", "MN", "FE", "CU", "NI", "CD", "CO", "HEM",
              "ACE", "NH2", "FLC", "CIT", "TLA", "MPD", "IMD", "PEO", "1PE", "SCN", "AZI"}


class DockError(Exception):
    """A step failed; the message says why."""


def _http(method, url, **kw):
    kw.setdefault("timeout", 40)
    kw["headers"] = {**HEADERS, **kw.get("headers", {})}
    try:
        r = requests.request(method, url, **kw)
        r.raise_for_status()
        return r
    except requests.RequestException as e:
        raise DockError(f"{url.split('/')[2]} - {e.__class__.__name__}: {str(e)[:150]}") from e


# ───────────── NetPharm Pro report ─────────────
def read_report(data: bytes):
    """Read the Excel report from NetPharm Pro. Returns dict(hubs, all_genes, smiles, compound)."""
    try:
        xl = pd.ExcelFile(io.BytesIO(data))
    except Exception as e:  # noqa: BLE001
        raise DockError(f"Could not open the Excel file: {e}") from e
    sheets = {s.lower(): s for s in xl.sheet_names}
    out = {"hubs": [], "all_genes": [], "smiles": None, "compound": ""}
    if "degree and hubs" not in sheets:
        raise DockError("No 'Degree and hubs' sheet found. Run the STRING step in NetPharm Pro, then export the report (tab 8).")
    d = xl.parse(sheets["degree and hubs"])
    if "Gene" not in d.columns:
        raise DockError("The 'Degree and hubs' sheet has no 'Gene' column.")
    d["Gene"] = d["Gene"].astype(str).str.upper().str.strip()
    out["all_genes"] = d["Gene"].tolist()
    hub = next((c for c in d.columns if str(c).strip().lower() == "hub"), None)
    if hub is not None:
        out["hubs"] = d.loc[d[hub].astype(str).str.lower().isin(["true", "1", "yes"]), "Gene"].tolist()
    if not out["hubs"]:
        out["hubs"] = d["Gene"].head(10).tolist()
    if "compound info" in sheets:
        c = xl.parse(sheets["compound info"])
        kv = dict(zip(c.iloc[:, 0].astype(str), c.iloc[:, 1]))
        for k in ("SMILES_final", "SMILES", "IsomericSMILES", "ConnectivitySMILES", "CanonicalSMILES"):
            if isinstance(kv.get(k), str) and kv[k].strip():
                out["smiles"] = kv[k].strip()
                break
    if "settings" in sheets:
        s = xl.parse(sheets["settings"])
        kv = dict(zip(s.iloc[:, 0].astype(str), s.iloc[:, 1]))
        out["compound"] = str(kv.get("Compound", "") or "")
    return out


# ───────────── RCSB search / download ─────────────
def build_search_query(gene, max_res, rows):
    nodes = [
        ("rcsb_entity_source_organism.rcsb_gene_name.value", "exact_match", gene),
        ("rcsb_entity_source_organism.ncbi_scientific_name", "exact_match", "Homo sapiens"),
        ("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
        ("rcsb_entry_info.resolution_combined", "less_or_equal", float(max_res)),
    ]
    return {"query": {"type": "group", "logical_operator": "and",
                      "nodes": [{"type": "terminal", "service": "text",
                                 "parameters": {"attribute": a, "operator": o, "value": v}} for a, o, v in nodes]},
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": rows},
                                "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}]}}


def parse_search_response(js):
    return [r["identifier"] for r in (js or {}).get("result_set", [])]


def parse_entry_meta(js, pid):
    info = js.get("rcsb_entry_info") or {}
    res = info.get("resolution_combined") or [None]
    rel = (js.get("rcsb_accession_info") or {}).get("initial_release_date") or ""
    comps = info.get("nonpolymer_bound_components") or []
    return {"PDB ID": pid, "Title": ((js.get("struct") or {}).get("title") or "")[:70],
            "Resolution": res[0], "Year": int(rel[:4]) if rel[:4].isdigit() else None,
            "Bound components": ", ".join(comps),
            "Has ligand": any(c not in _ADDITIVES and c not in _WATER for c in comps)}


def search_structures(gene, max_res=2.5, y0=2020, y1=2026, need_ligand=True, scan=25, show=8):
    r = _http("POST", RCSB_SEARCH, json=build_search_query(gene, max_res, scan))
    ids = [] if r.status_code == 204 else parse_search_response(r.json())  # 204 = no hits
    rows = []
    for pid in ids:
        try:
            m = parse_entry_meta(_http("GET", RCSB_CORE + pid).json(), pid)
        except (DockError, ValueError):
            continue
        if m["Year"] is not None and not (y0 <= m["Year"] <= y1):
            continue
        if need_ligand and not m["Has ligand"]:
            continue
        rows.append(m)
        if len(rows) >= show:
            break
    return pd.DataFrame(rows, columns=["PDB ID", "Title", "Resolution", "Year", "Bound components", "Has ligand"])


def download_pdb(pid):
    pid = pid.strip().upper()
    try:
        r = requests.get(f"{RCSB_FILES}{pid}.pdb", headers=HEADERS, timeout=60)
    except requests.RequestException as e:
        raise DockError(f"Download failed: {e}") from e
    if r.status_code == 404:
        raise DockError(f"{pid} has no legacy .pdb file (often large structures). Choose another entry or upload your own PDB.")
    if r.status_code != 200:
        raise DockError(f"RCSB returned HTTP {r.status_code} for {pid}.")
    return r.text


# ───────────── PDB handling (plain-text, no dependencies) ─────────────
def _xyz(line):
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


def first_model(text):
    out = []
    for line in text.splitlines():
        if line.startswith("ENDMDL"):
            break
        out.append(line)
    return "\n".join(out)


def pdb_chains(text):
    return sorted({l[21] for l in first_model(text).splitlines() if l.startswith("ATOM") and len(l) > 54})


def clean_receptor(text, chain):
    keep = []
    for l in first_model(text).splitlines():
        if l.startswith("ATOM") and len(l) > 54 and l[21] == chain and l[16] in " A":
            el = l[76:78].strip().upper() if len(l) >= 78 else ""
            if el == "H":
                continue
            keep.append(l)
    if not keep:
        raise DockError(f"Chain '{chain.strip() or '(blank)'}' has no protein atoms.")
    return "\n".join(keep + ["END"])


def hetero_groups(text, chain=None):
    groups = {}
    for l in first_model(text).splitlines():
        if l.startswith("HETATM") and len(l) > 54:
            res = l[17:20].strip()
            if res in _WATER or res in _ADDITIVES:
                continue
            if len(l) >= 78 and l[76:78].strip().upper() == "H":
                continue
            groups.setdefault((res, l[21], l[22:27].strip()), []).append(_xyz(l))
    out = []
    for (res, ch, seq), pts in groups.items():
        if len(pts) < 6 or (chain is not None and ch != chain):
            continue
        a = np.array(pts)
        out.append({"resname": res, "chain": ch, "resseq": seq, "atoms": len(pts),
                    "center": a.mean(0).round(3).tolist(), "extent": (a.max(0) - a.min(0)).round(3).tolist()})
    return sorted(out, key=lambda d: -d["atoms"])


def box_from_group(g, pad=6.0, min_size=20.0):
    return g["center"], [round(max(min_size, e + 2 * pad), 1) for e in g["extent"]]


def box_blind(clean_pdb, pad=5.0, max_size=120.0):
    pts = np.array([_xyz(l) for l in clean_pdb.splitlines() if l.startswith("ATOM")])
    lo, hi = pts.min(0), pts.max(0)
    size = hi - lo + 2 * pad
    return ((lo + hi) / 2).round(3).tolist(), np.minimum(size, max_size).round(1).tolist(), bool((size > max_size).any())


# ───────────── preparation (Open Babel) and docking (Vina) ─────────────
def _ob():
    """Use Open Babel's core API directly. (Its pybel wrapper can crash on import in some builds.)"""
    try:
        from openbabel import openbabel as ob
        return ob
    except Exception as e:  # noqa: BLE001
        raise DockError(f"Open Babel could not be loaded ({e.__class__.__name__}: {e}). "
                        "Check that 'openbabel-wheel' installed and the app uses Python 3.11.") from e


def _format_list(conv, kind):
    vec = conv.GetSupportedInputFormat() if kind == "in" else conv.GetSupportedOutputFormat()
    return [str(x) for x in vec]


def _read(ob, fmt, text):
    """Read one molecule; tries the in-memory reader, then a temporary file."""
    conv = ob.OBConversion()
    if not conv.SetInFormat(fmt):
        have = [x.split()[0] for x in _format_list(conv, "in") if x.strip()][:12]
        raise DockError(f"This Open Babel build does not offer the '{fmt}' format (formats seen: {have}). "
                        "Use the Open Babel check in the sidebar and send me the result.")
    mol = ob.OBMol()
    if conv.ReadString(mol, text) and mol.NumAtoms() > 0:
        return mol
    with tempfile.NamedTemporaryFile("w", suffix="." + fmt, delete=False) as f:
        f.write(text)
    mol = ob.OBMol()
    if conv.ReadFile(mol, f.name) and mol.NumAtoms() > 0:
        return mol
    raise DockError(f"Open Babel could not read the {fmt.upper()} input (it begins: {text[:60]!r}).")


def _norm_sdf(text):
    t = text.replace("\r\n", "\n").replace("\r", "\n")
    if "$$$$" not in t and "M  END" in t:
        t = t.rstrip("\n") + "\n$$$$\n"
    return t if t.endswith("\n") else t + "\n"


def _add_gasteiger(ob, mol):
    model = ob.OBChargeModel.FindType("gasteiger")
    if model is None or not model.ComputeCharges(mol):
        raise DockError("Open Babel could not compute Gasteiger charges.")


def receptor_to_pdbqt(clean_pdb):
    ob = _ob()
    try:
        mol = _read(ob, "pdb", clean_pdb)
        mol.AddHydrogens(False, True, 7.4)
        _add_gasteiger(ob, mol)
        w = ob.OBConversion()
        if not w.SetOutFormat("pdbqt"):
            raise DockError("This Open Babel build cannot write PDBQT.")
        w.AddOption("r", w.OUTOPTIONS)  # rigid receptor: no torsion tree
        txt = w.WriteString(mol)
    except DockError:
        raise
    except Exception as e:  # noqa: BLE001
        raise DockError(f"Receptor preparation failed: {e}") from e
    if "ATOM" not in txt:
        raise DockError("Receptor preparation produced no atoms.")
    return txt


def ligand_to_pdbqt(smiles=None, sdf_text=None):
    ob = _ob()
    try:
        if sdf_text:
            mol = _read(ob, "sdf", _norm_sdf(sdf_text))
            needs_3d = mol.GetDimension() != 3
        elif smiles and smiles.strip():
            smi = max(smiles.strip().split("."), key=len).split()[0]  # largest fragment, no title
            mol = _read(ob, "smi", smi)
            needs_3d = True
        else:
            raise DockError("Provide a SMILES string or an SDF file.")
        if needs_3d:
            ob.OBBuilder().Build(mol)
        mol.AddHydrogens(False, True, 7.4)
        if needs_3d:
            ff = ob.OBForceField.FindForceField("mmff94") or ob.OBForceField.FindForceField("uff")
            if ff is not None and ff.Setup(mol):
                ff.ConjugateGradients(500)
                ff.GetCoordinates(mol)
        _add_gasteiger(ob, mol)
        w = ob.OBConversion()
        if not w.SetOutFormat("pdbqt"):
            raise DockError("This Open Babel build cannot write PDBQT.")
        txt = w.WriteString(mol)
    except DockError:
        raise
    except Exception as e:  # noqa: BLE001
        raise DockError(f"Ligand preparation failed: {e}") from e
    if "ROOT" not in txt:
        raise DockError("Ligand preparation produced no torsion tree; check the structure.")
    tors = re.search(r"TORSDOF\s+(\d+)", txt)
    return txt, int(tors.group(1)) if tors else None


def ob_diagnostics():
    """Report what this Open Babel build can do, so problems can be pinpointed."""
    try:
        from openbabel import openbabel as ob
    except Exception as e:  # noqa: BLE001
        return {"import": f"FAILED - {e.__class__.__name__}: {e}"}
    info = {"import": "ok"}
    try:
        info["version"] = ob.OBReleaseVersion()
    except Exception as e:  # noqa: BLE001
        info["version"] = f"unknown ({e})"
    info["BABEL_LIBDIR"] = os.environ.get("BABEL_LIBDIR", "(not set)")
    info["BABEL_DATADIR"] = os.environ.get("BABEL_DATADIR", "(not set)")
    try:
        conv = ob.OBConversion()
        ins, outs = _format_list(conv, "in"), _format_list(conv, "out")
        in_names, out_names = {x.split()[0] for x in ins if x.strip()}, {x.split()[0] for x in outs if x.strip()}
        info["input formats"], info["output formats"] = len(ins), len(outs)
        for f in ("smi", "sdf", "pdb"):
            info[f"reads {f}"] = f in in_names
        info["writes pdbqt"] = "pdbqt" in out_names
        info["odd format entries (no ' -- ')"] = [x for x in ins + outs if " -- " not in x][:5]
    except Exception as e:  # noqa: BLE001
        info["format list"] = f"FAILED - {e}"
    try:
        ligand_to_pdbqt("CCO")
        info["test: ethanol SMILES -> PDBQT"] = "ok"
    except DockError as e:
        info["test: ethanol SMILES -> PDBQT"] = f"FAILED - {e}"
    return info


def vina_version():
    try:
        return _pkg_version("vina")
    except Exception:  # noqa: BLE001
        return "unknown"


def run_vina(receptor_pdbqt, ligand_pdbqt, center, size, exhaustiveness=8, n_poses=9, seed=42):
    try:
        from vina import Vina
    except ImportError as e:
        raise DockError("AutoDock Vina is not installed (pip package 'vina').") from e
    with tempfile.NamedTemporaryFile("w", suffix=".pdbqt", delete=False) as f:
        f.write(receptor_pdbqt)
        path = f.name
    try:
        v = Vina(sf_name="vina", cpu=0, seed=int(seed), verbosity=0)
        v.set_receptor(path)
        v.set_ligand_from_string(ligand_pdbqt)
        v.compute_vina_maps(center=list(map(float, center)), box_size=list(map(float, size)))
        v.dock(exhaustiveness=int(exhaustiveness), n_poses=int(n_poses))
        en = v.energies(n_poses=int(n_poses))
        return [round(float(r[0]), 3) for r in en], v.poses(n_poses=int(n_poses))
    except Exception as e:  # noqa: BLE001
        raise DockError(f"Vina failed: {e}") from e


# ───────────── viewing and export ─────────────
def first_pose_atoms(pdbqt):
    lines = []
    for l in pdbqt.splitlines():
        if l.startswith("ENDMDL"):
            break
        if l.startswith(("ATOM", "HETATM")):
            lines.append(l)
    return "\n".join(lines)


def viewer_html(receptor_pdb, pose_pdbqt, center, size, height=480):
    rec, pose = json.dumps(receptor_pdb), json.dumps(first_pose_atoms(pose_pdbqt))
    cx, cy, cz = center
    w, h, dd = size
    return f"""<div id="v" style="width:100%;height:{height}px;position:relative"></div>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<script>
var v=$3Dmol.createViewer("v",{{backgroundColor:"white"}});
v.addModel({rec},"pdb"); v.setStyle({{model:0}},{{cartoon:{{color:"spectrum"}}}});
v.addModel({pose},"pdbqt"); v.setStyle({{model:1}},{{stick:{{colorscheme:"orangeCarbon",radius:0.25}}}});
v.addBox({{center:{{x:{cx},y:{cy},z:{cz}}},dimensions:{{w:{w},h:{h},d:{dd}}},color:"blue",opacity:0.15}});
v.zoomTo({{model:1}}); v.render();
</script>"""


def build_zip(results_df, settings_df, poses):
    buf = io.BytesIO()
    xl = io.BytesIO()
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        results_df.to_excel(w, sheet_name="Docking results", index=False)
        settings_df.to_excel(w, sheet_name="Settings", index=False)
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(f"docking_report_{date.today().isoformat()}.xlsx", xl.getvalue())
        for name, txt in poses.items():
            z.writestr(f"poses/{name}.pdbqt", txt)
    return buf.getvalue()
