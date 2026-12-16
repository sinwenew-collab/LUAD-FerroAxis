"""
Phase 1.3: Download DepMap 24Q4 Public (Model, ProteinCoding TPM, CRISPRGeneEffect,
Somatic Mutations), PRISM Repurposing 19Q4 (primary + secondary screens), and
OSF oncoPredict CTRPv2 + GDSC2 pharmacogenomics training bundle (containing RSL3, ML162, ML210, Erastin).
Immediately slice clean LUAD cell line subsets for rapid downstream analysis.
"""

import time
import zipfile
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
DEP_DIR = ROOT / "data" / "depmap"
DEP_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "Mozilla/5.0 (LUAD-FerroAxis)"}


def download_file(url: str, dest: Path, timeout: int = 600) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  [Cached] {dest.name} ({dest.stat().st_size / 1024 / 1024:.2f} MB)", flush=True)
        return dest
    print(f"  [GET] {dest.name} ...", flush=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=timeout) as r:
                r.raise_for_status()
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            f.write(chunk)
            tmp.replace(dest)
            print(f"  [OK] {dest.name} ({dest.stat().st_size / 1024 / 1024:.2f} MB)", flush=True)
            return dest
        except Exception as e:
            print(f"  [Retry {attempt+1}/3] {dest.name}: {e}", flush=True)
            time.sleep(5)
    raise RuntimeError(f"Failed to download {url}")


print("=== 1. DepMap 24Q4 Public (Figshare 27993248) ===")
depmap_files = [
    ("https://ndownloader.figshare.com/files/51065297", DEP_DIR / "Model.csv"),
    ("https://ndownloader.figshare.com/files/51065489", DEP_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"),
    ("https://ndownloader.figshare.com/files/51064667", DEP_DIR / "CRISPRGeneEffect.csv"),
    ("https://ndownloader.figshare.com/files/51065750", DEP_DIR / "OmicsSomaticMutationsMatrixHotspot.csv"),
    ("https://ndownloader.figshare.com/files/51065747", DEP_DIR / "OmicsSomaticMutationsMatrixDamaging.csv"),
]
for u, p in depmap_files:
    download_file(u, p)

print("\n=== 2. PRISM Repurposing 19Q4 (Figshare 9393293) ===")
prism_files = [
    ("https://ndownloader.figshare.com/files/20237709", DEP_DIR / "PRISM_19Q4_primary_lfc.csv"),
    ("https://ndownloader.figshare.com/files/20237715", DEP_DIR / "PRISM_19Q4_primary_treatment_info.csv"),
    ("https://ndownloader.figshare.com/files/20237718", DEP_DIR / "PRISM_19Q4_primary_cell_line_info.csv"),
    ("https://ndownloader.figshare.com/files/20237739", DEP_DIR / "PRISM_19Q4_secondary_dose_response.csv"),
    ("https://ndownloader.figshare.com/files/20237763", DEP_DIR / "PRISM_19Q4_secondary_treatment_info.csv"),
]
for u, p in prism_files:
    download_file(u, p)

print("\n=== 3. OSF oncoPredict CTRPv2 & GDSC2 Training Bundle ===")
osf_zip = download_file("https://osf.io/download/temyk/", DEP_DIR / "oncoPredict_DataFiles.zip", timeout=600)
osf_dir = DEP_DIR / "oncoPredict_data"
if not osf_dir.exists() or not any(osf_dir.iterdir()):
    osf_dir.mkdir(exist_ok=True)
    with zipfile.ZipFile(osf_zip, "r") as zf:
        print("  oncoPredict zip entries:", zf.namelist()[:25], flush=True)
        zf.extractall(osf_dir)
else:
    print(f"  [Cached] Extracted {osf_dir}", flush=True)

print("\n=== 4. Slice LUAD Cell Lines Summary from DepMap 24Q4 ===")
models = pd.read_csv(DEP_DIR / "Model.csv")
luad_mask = models["OncotreeSubtype"].astype(str).str.contains("Lung Adenocarcinoma", case=False, na=False)
luad_models = models[luad_mask].copy()
luad_models.to_csv(DEP_DIR / "DepMap_24Q4_LUAD_models.csv", index=False)
luad_ids = set(luad_models["ModelID"].astype(str))
print(f"  Total DepMap 24Q4 models: {len(models)} | LUAD models: {len(luad_models)}", flush=True)

for src_name, out_name in [
    ("OmicsExpressionProteinCodingGenesTPMLogp1.csv", "DepMap_24Q4_LUAD_Expression_TPMLogp1.csv"),
    ("CRISPRGeneEffect.csv", "DepMap_24Q4_LUAD_CRISPRGeneEffect.csv"),
    ("OmicsSomaticMutationsMatrixHotspot.csv", "DepMap_24Q4_LUAD_MutHotspot.csv"),
    ("OmicsSomaticMutationsMatrixDamaging.csv", "DepMap_24Q4_LUAD_MutDamaging.csv"),
]:
    out_p = DEP_DIR / out_name
    if not out_p.exists():
        df_full = pd.read_csv(DEP_DIR / src_name, index_col=0)
        keep = [i for i in df_full.index if str(i) in luad_ids]
        df_sub = df_full.loc[keep].copy()
        # Clean column names 'GPX4 (2879)' -> 'GPX4'
        df_sub.columns = [c.split(" (")[0].strip() for c in df_sub.columns]
        df_sub.to_csv(out_p)
        print(f"  [Sliced] {out_name}: {df_sub.shape}", flush=True)
    else:
        df_sub = pd.read_csv(out_p, index_col=0)
        print(f"  [Cached] {out_name}: {df_sub.shape}", flush=True)

print("\n=== Phase 1.3 Complete ===", flush=True)
