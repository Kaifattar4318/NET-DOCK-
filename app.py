"""NetPharm Dock - docking companion to NetPharm Pro (Streamlit UI). Logic lives in dock_core.py."""
from datetime import date

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

import dock_core as D

st.set_page_config(page_title="NetPharm Dock - Molecular Docking Workflow", page_icon="🧪", layout="wide")
ss = st.session_state
for k, v in {"hubs": [], "smiles": None, "sdf": None, "compound": "", "lig": None, "cands": {}, "pdb": {},
             "site": {}, "rec": {}, "results": {}}.items():
    ss.setdefault(k, v)


def dl(label, data, name, mime, key):
    st.download_button(label, data, file_name=name, mime=mime, key=key, on_click="ignore")


with st.sidebar:
    st.markdown("## 🧪 NetPharm Dock")
    st.caption("NetPharm Pro report → hub structures → AutoDock Vina")
    with st.expander("⚙️ Docking settings", expanded=True):
        S = {
            "exh": st.select_slider("Exhaustiveness", [4, 8, 16, 32], 8,
                                    help="Higher = more thorough search but slower. 8 is the Vina default."),
            "poses": st.select_slider("Poses kept", [3, 5, 9], 9),
            "seed": st.number_input("Random seed", 0, 99999, 42, help="Same seed gives repeatable results."),
            "pad": st.number_input("Box padding around ligand (Å)", 2.0, 15.0, 6.0, 0.5),
        }
    with st.expander("🔎 Structure search filters", expanded=True):
        S["res"] = st.slider("Max resolution (Å)", 1.0, 3.5, 2.5, 0.1)
        S["y0"], S["y1"] = st.slider("Release year", 2000, 2026, (2020, 2026))
        S["needlig"] = st.checkbox("Only entries with a bound ligand", True)
    with st.expander("🔧 Open Babel check"):
        if st.button("Run check"):
            st.json(D.ob_diagnostics())
    st.caption(f"Session date: {date.today().isoformat()}")

st.markdown("# 🧪 NetPharm Dock")
st.caption("Dock a compound against the core hubs from NetPharm Pro. Scores are Vina estimates, not measured affinities.")

tabs = st.tabs(["1. Input", "2. Structures", "3. Site setup", "4. Dock", "5. Results"])

# ───────── 1 input ─────────
with tabs[0]:
    st.subheader("Hubs and ligand")
    with st.form("input_form"):
        rep = st.file_uploader("NetPharm Pro Excel report (.xlsx)", type=["xlsx"])
        st.caption("Or enter things by hand (typed values override the report):")
        c1, c2 = st.columns(2)
        hubs_txt = c1.text_area("Hub genes (one per line)", height=110)
        smiles_txt = c2.text_input("Ligand SMILES")
        sdf = c2.file_uploader("…or ligand SDF", type=["sdf"])
        cname = c2.text_input("Compound name (optional)")
        go = st.form_submit_button("Load inputs", type="primary")
    if go:
        try:
            info = D.read_report(rep.getvalue()) if rep else {"hubs": [], "smiles": None, "compound": ""}
        except D.DockError as e:
            st.error(str(e))
            info = None
        if info is not None:
            manual = [g.strip().upper() for g in hubs_txt.replace(",", "\n").splitlines() if g.strip()]
            ss.hubs = manual or info["hubs"]
            ss.sdf = sdf.getvalue().decode("utf-8", "replace") if sdf else None
            ss.smiles = smiles_txt.strip() or info["smiles"]
            ss.compound = cname.strip() or info["compound"]
            ss.lig = None
            ss.cands, ss.pdb, ss.site, ss.rec, ss.results = {}, {}, {}, {}, {}
    if ss.hubs:
        st.write(f"**Compound:** {ss.compound or '(unnamed)'}  ·  **Hubs ({len(ss.hubs)}):** {', '.join(ss.hubs)}")
        st.code(ss.smiles or ("(ligand from SDF file)" if ss.sdf else "No SMILES yet"), language=None)
        if st.button("Prepare and check ligand"):
            try:
                ss.lig, tors = D.ligand_to_pdbqt(ss.smiles, ss.sdf)
                st.success(f"Ligand ready: {ss.lig.count('ATOM')} atoms, {tors} rotatable bonds (torsions).")
            except D.DockError as e:
                st.error(str(e))
        if ss.lig:
            st.caption("Ligand prepared (3D built with Open Babel MMFF94, Gasteiger charges).")

# ───────── 2 structures ─────────
with tabs[1]:
    st.subheader("Find a PDB structure for each hub")
    if not ss.hubs:
        st.info("Load your hubs in tab 1 first.")
    else:
        if st.button("Search RCSB for all hubs", type="primary"):
            bar = st.progress(0.0)
            for i, g in enumerate(ss.hubs):
                try:
                    ss.cands[g] = D.search_structures(g, S["res"], S["y0"], S["y1"], S["needlig"])
                except D.DockError as e:
                    ss.cands[g] = str(e)
                bar.progress((i + 1) / len(ss.hubs))
        for g in ss.hubs:
            c = ss.cands.get(g)
            if c is None:
                continue
            with st.expander(f"{g}", expanded=True):
                if isinstance(c, str):
                    st.error(c)
                elif c.empty:
                    st.warning("No entries matched the filters. Loosen them, or enter a PDB ID below.")
                else:
                    st.dataframe(c, hide_index=True)
                    st.selectbox("Use this entry", c["PDB ID"].tolist(), key=f"pick_{g}")
                st.text_input("…or type a PDB ID yourself (overrides the choice above)", key=f"man_{g}")
        st.caption("Check the title of each entry: the best-resolution structure may be a mutant, a fragment or a different domain.")

# ───────── 3 site setup ─────────
with tabs[2]:
    st.subheader("Download structures and set the docking box")
    if not ss.hubs:
        st.info("Load your hubs in tab 1 first.")
    else:
        def chosen(g):
            return (st.session_state.get(f"man_{g}", "").strip().upper() or st.session_state.get(f"pick_{g}") or "")
        if st.button("Download chosen structures", type="primary"):
            for g in ss.hubs:
                pid = chosen(g)
                if not pid:
                    continue
                try:
                    ss.pdb[g] = {"id": pid, "text": D.download_pdb(pid)}
                except D.DockError as e:
                    ss.pdb[g] = {"id": pid, "error": str(e)}
        for g in ss.hubs:
            p = ss.pdb.get(g)
            if not p:
                continue
            with st.expander(f"{g} · {p['id']}", expanded=False):
                if "error" in p:
                    st.error(p["error"])
                    continue
                chains = D.pdb_chains(p["text"])
                if not chains:
                    st.error("No protein chains found.")
                    continue
                ch = st.selectbox("Chain", chains, key=f"ch_{g}")
                groups = D.hetero_groups(p["text"], ch) or D.hetero_groups(p["text"])
                modes = ["Native ligand (recommended)"] if groups else []
                modes += ["Blind (whole protein)", "Manual box"]
                mode = st.radio("Binding site", modes, key=f"mode_{g}", horizontal=True)
                clean = D.clean_receptor(p["text"], ch)
                if mode.startswith("Native"):
                    gi = st.selectbox("Reference ligand", range(len(groups)), key=f"lg_{g}",
                                      format_func=lambda i: f"{groups[i]['resname']} ({groups[i]['atoms']} atoms, chain {groups[i]['chain']})")
                    center, size = D.box_from_group(groups[gi], S["pad"])
                elif mode.startswith("Blind"):
                    center, size, cut = D.box_blind(clean)
                    st.warning("Blind docking searches the whole protein and is much less reliable than site-directed docking."
                               + (" The box was capped at 120 Å." if cut else ""))
                else:
                    a = st.columns(3)
                    center = [a[i].number_input(f"Centre {x}", value=0.0, key=f"c{x}_{g}") for i, x in enumerate("xyz")]
                    b = st.columns(3)
                    size = [b[i].number_input(f"Size {x} (Å)", 5.0, 120.0, 25.0, key=f"s{x}_{g}") for i, x in enumerate("xyz")]
                st.caption(f"Box centre {center}, size {size} Å")
                ss.site[g] = {"id": p["id"], "chain": ch, "mode": mode.split(" (")[0], "center": center, "size": size, "clean": clean}

# ───────── 4 dock ─────────
with tabs[3]:
    st.subheader("Run AutoDock Vina")
    ready = [g for g in ss.hubs if g in ss.site]
    if ss.lig is None:
        st.info("Prepare the ligand in tab 1 first.")
    elif not ready:
        st.info("Set up at least one binding site in tab 3.")
    else:
        sel = st.multiselect("Targets to dock", ready, default=ready[:5])
        st.caption("Each target can take a few minutes on free hosting. Keep this tab open while it runs.")
        if st.button("Start docking", type="primary") and sel:
            bar = st.progress(0.0)
            for i, g in enumerate(sel):
                s = ss.site[g]
                with st.status(f"Docking {g} ({s['id']})…", expanded=False) as stt:
                    try:
                        key = (g, s["id"], s["chain"])
                        if key not in ss.rec:
                            ss.rec[key] = D.receptor_to_pdbqt(s["clean"])
                        en, poses = D.run_vina(ss.rec[key], ss.lig, s["center"], s["size"], S["exh"], S["poses"], S["seed"])
                        ss.results[g] = {"scores": en, "poses": poses, "site": s}
                        stt.update(label=f"{g}: best {en[0]} kcal/mol", state="complete")
                    except D.DockError as e:
                        ss.results[g] = {"error": str(e), "site": s}
                        stt.update(label=f"{g}: failed", state="error")
                        st.error(str(e))
                bar.progress((i + 1) / len(sel))
            st.toast("Docking finished")

# ───────── 5 results ─────────
with tabs[4]:
    st.subheader("Results")
    done = {g: r for g, r in ss.results.items() if "scores" in r}
    if not done:
        st.info("No docking results yet.")
    else:
        rows = [{"Gene": g, "PDB ID": r["site"]["id"], "Chain": r["site"]["chain"], "Site": r["site"]["mode"],
                 "Best score (kcal/mol)": r["scores"][0], "Poses": len(r["scores"]),
                 "Box centre": str(r["site"]["center"]), "Box size": str(r["site"]["size"])} for g, r in done.items()]
        R = pd.DataFrame(rows).sort_values("Best score (kcal/mol)").reset_index(drop=True)
        R.insert(0, "Rank", range(1, len(R) + 1))
        st.dataframe(R, hide_index=True)
        st.bar_chart(R.set_index("Gene")["Best score (kcal/mol)"])
        st.caption("More negative = stronger predicted binding. Compare against a known binder of the same target before drawing conclusions.")
        settings = pd.DataFrame([
            ("Date", date.today().isoformat()), ("Compound", ss.compound), ("Ligand SMILES", ss.smiles or "SDF upload"),
            ("Engine", f"AutoDock Vina {D.vina_version()}"), ("Exhaustiveness", S["exh"]), ("Poses kept", S["poses"]),
            ("Random seed", S["seed"]), ("Ligand/receptor prep", "Open Babel (MMFF94, Gasteiger)"),
        ], columns=["Parameter", "Value"])
        poses = {f"{g}_{r['site']['id']}": r["poses"] for g, r in done.items()}
        dl("⬇ Everything (ZIP: report + poses)", D.build_zip(R, settings, poses),
           f"netpharm_dock_{date.today().isoformat()}.zip", "application/zip", "zip")
        g = st.selectbox("View a target in 3D", list(done))
        r = done[g]
        components.html(D.viewer_html(r["site"]["clean"], r["poses"], r["site"]["center"], r["site"]["size"]), height=500)
        st.caption("Orange sticks = best pose; blue box = search space. The 3D view needs internet access to load the viewer.")
        dl(f"⬇ {g} poses (PDBQT)", r["poses"], f"{g}_{r['site']['id']}_poses.pdbqt", "text/plain", f"p_{g}")
    for g, r in ss.results.items():
        if "error" in r:
            st.warning(f"{g}: {r['error']}")
st.divider()
st.caption("For research and education. Docking scores are estimates; validate with redocking and experiments.")
