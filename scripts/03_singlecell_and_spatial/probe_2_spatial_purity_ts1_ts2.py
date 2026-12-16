"""Feasibility Probe 2: Matched-purity tumor-spot spatial neighborhood analysis & purity-bin stratified tests across all 10 Visium slices."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon, spearmanr

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
RES = ROOT / "results"
OUT = RES / "feasibility_probes"
OUT.mkdir(parents=True, exist_ok=True)
sp = pd.read_csv(RES / "phase5_spatial/GSE343118_All10Slices_Spots_Deconv_Scored.csv.gz")

lines = []
def log(s):
    lines.append(s)
    print(s)

# For each slice: (1) restrict to high-purity tumor spots (Prop_Malignant >= 0.40);
# (2) split by residualized FDS (FDS residual after regressing on Prop_Malignant + n_counts INSIDE high-purity spots,
#     guaranteeing IDENTICAL malignant purity between High-FDS and Low-FDS tumor spots!);
# (3) compare BOTH same-spot micro-signatures AND outer-ring (r <= 4.5 array units, ~2 Visium rings) neighbor composition!
metrics = ["Prop_Malignant", "Prop_B_Cells", "Prop_T_Cells", "Prop_Myeloid", "Prop_CAF_Fibro",
           "B_TLS_sig", "MHC_II_sig", "CD8_IFNG_sig", "CAF_ECM_sig"]

rows_spot, rows_nbr = [], []
for sl, df in sp.groupby("Slice", sort=True):
    df = df.reset_index(drop=True)
    coords = df[["array_row", "array_col"]].values.astype(float)
    tree = cKDTree(coords)
    # 2-ring neighbors (distance in array coords: 1-ring ~2.0, 2-ring ~4.0)
    nbrs = tree.query_ball_point(coords, r=4.2)
    hi_mask = df["Prop_Malignant"] >= 0.40
    sub = df[hi_mask].copy()
    if len(sub) < 50:
        continue
    # Purity-matched FDS residual strictly within high-purity tumor spots
    X = np.column_stack([np.ones(len(sub)), sub["Prop_Malignant"].values, np.log1p(sub["n_counts"].values)])
    beta, *_ = np.linalg.lstsq(X, sub["FDS_slice"].values, rcond=None)
    sub["FDS_resid"] = sub["FDS_slice"].values - X @ beta
    hi_idx = sub.index[sub["FDS_resid"] >= sub["FDS_resid"].median()].values
    lo_idx = sub.index[sub["FDS_resid"] < sub["FDS_resid"].median()].values

    r_s = {"Slice": sl, "n_hi_pur": len(sub)}
    r_n = {"Slice": sl, "n_hi_pur": len(sub)}
    # Precompute neighbor mean (excluding self) for every high-purity spot
    mat = df[metrics].values
    nbr_hi = np.array([mat[[j for j in nbrs[i] if j != i]].mean(axis=0) for i in hi_idx if len(nbrs[i]) > 1])
    nbr_lo = np.array([mat[[j for j in nbrs[i] if j != i]].mean(axis=0) for i in lo_idx if len(nbrs[i]) > 1])
    for k, m in enumerate(metrics):
        r_s[m + "_hi"] = df.loc[hi_idx, m].mean()
        r_s[m + "_lo"] = df.loc[lo_idx, m].mean()
        r_n[m + "_hi"] = nbr_hi[:, k].mean()
        r_n[m + "_lo"] = nbr_lo[:, k].mean()
    rows_spot.append(r_s)
    rows_nbr.append(r_n)

df_s, df_n = pd.DataFrame(rows_spot), pd.DataFrame(rows_nbr)
log(f"=== PROBE 2A: Matched-Purity High-Tumor Spots (Prop_Malignant >= 0.40; n={len(df_s)} slices) ===")
log("  [Same-Spot Comparison: Purity-Residualized High-FDS vs Low-FDS Tumor Spots]")
for m in metrics:
    d = df_s[m + "_hi"] - df_s[m + "_lo"]
    p = wilcoxon(d).pvalue
    log(f"    {m:16s}: Hi={df_s[m+'_hi'].mean():+.4f} vs Lo={df_s[m+'_lo'].mean():+.4f} | mean_d={d.mean():+.4f} | n_pos={(d>0).sum()}/{len(d)} | paired P={p:.4f}")

log("  [2-Ring Spatial Neighborhood Around Purity-Matched High-FDS vs Low-FDS Tumor Spots]")
for m in metrics:
    d = df_n[m + "_hi"] - df_n[m + "_lo"]
    p = wilcoxon(d).pvalue
    log(f"    {m:16s}: HiNbr={df_n[m+'_hi'].mean():+.4f} vs LoNbr={df_n[m+'_lo'].mean():+.4f} | mean_d={d.mean():+.4f} | n_pos={(d>0).sum()}/{len(d)} | paired P={p:.4f}")

# Check if raw visium h5/mtx exists to score zero-overlap tS1/tS2 inside high-purity spots
vis_dir = ROOT / "data/spatial/visium_10slices"
log(f"=== VISIUM RAW DIR EXISTS: {vis_dir.exists()} | items: {[p.name for p in vis_dir.iterdir()][:5] if vis_dir.exists() else []} ===")
(OUT / "probe2_spatial_purity.txt").write_text("\n".join(lines), encoding="utf-8")
