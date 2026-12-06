# NetPharm Dock

Docking companion to NetPharm Pro. Upload the Excel report from NetPharm Pro (tab 8) and the app reads the core hub genes and the compound's SMILES, finds PDB structures at RCSB, prepares receptor and ligand with Open Babel, and docks with AutoDock Vina.

## Files
- `app.py` – interface (5 tabs: Input, Structures, Site setup, Dock, Results)
- `dock_core.py` – all logic
- `requirements.txt`, `.streamlit/config.toml`

## Deploy (free)
1. Create a NEW GitHub repo (private is fine) and upload all files here.
2. share.streamlit.io -> Create app -> pick the repo, main file `app.py`.
3. IMPORTANT: open **Advanced settings** and choose **Python 3.11** before deploying. The `vina` and `openbabel-wheel` packages ship ready-made builds for common Python versions; the newest Python may force a slow or failing source build.
4. Set app sharing the same way you did for NetPharm Pro (free accounts allow one private app; make this one public or use another host).
5. Alternative host: Hugging Face Spaces (Streamlit template) usually gives more CPU for docking. Check their current free limits.

## Run on your own computer
```
pip install -r requirements.txt
streamlit run app.py
```

## Workflow
1. **Input** – upload the NetPharm Pro report (or type hubs and SMILES). Click "Prepare and check ligand".
2. **Structures** – search RCSB per hub (human, X-ray, resolution, year, bound ligand). Read the titles, pick one entry per gene or type your own PDB ID.
3. **Site setup** – download, choose the chain, and set the box: native ligand (recommended), blind, or manual.
4. **Dock** – choose targets (default 5) and start.
5. **Results** – ranked scores, 3D view, ZIP with Excel report and poses.

## What is NOT included yet
- Redocking validation (re-docking the original ligand and checking RMSD < 2 Å). Do this in PyRx for at least one target and cite it.
- Handling of structures without a legacy .pdb file (upload support can be added).
- Metals, cofactors and ligands other than the one you choose are removed from the receptor.

## Known limits
- Vina scores are estimates and rank poses; they are not measured binding affinities.
- A hub may have no suitable small-molecule pocket (cytokines, transcription factors). Mark those as "no suitable structure" in your write-up.
- Free hosting is slow for docking. Each target can take minutes.
- The RCSB search, Open Babel preparation and Vina calls were written from the tools' documentation and could not be run where this code was written. Test one known case first (e.g. a drug with a co-crystal structure) and compare with PyRx.

## Cite
AutoDock Vina (Eberhardt et al., J Chem Inf Model 2021), Open Babel (O'Boyle et al., J Cheminform 2011), RCSB PDB, 3Dmol.js.
