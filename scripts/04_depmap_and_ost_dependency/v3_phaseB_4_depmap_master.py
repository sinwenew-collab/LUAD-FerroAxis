"""Phase B.4: Export plotting-ready V3 DepMap Fig 3 tables (GW CRISPR + CTRPv2 + Double-WT subset)."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr, false_discovery_control

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
RES = ROOT / "results"
TDIR = RES / "v3_rebuild" / "tables"

dm = pd.read_csv(TDIR / "V3_DepMap_LUAD_master.csv").set_index("ModelID")
crispr = pd.read_csv(RES / "cleaned/depmap/DepMap_LUAD_CRISPR_genesXcells.csv.gz", index_col=0)
ctrp = pd.read_csv(RES / "cleaned/depmap/CTRPv2_LUAD_AUC.csv.gz", index_col=0)
if ctrp.index.isin(dm.index).any(): ctrp = ctrp.T

# 1. Genome-wide CRISPR correlation with FDS (all LUAD n=51 + pure KEAP1-WT & NFE2L2-WT n=42)
c_all = crispr.columns.intersection(dm.index)
wt_mask = (dm.loc[c_all, "MUT_KEAP1"] == 0) & (dm.loc[c_all, "MUT_NFE2L2"] == 0)
c_wt = c_all[wt_mask]
fds_all = dm.loc[c_all, "FDS"].values
fds_wt  = dm.loc[c_wt, "FDS"].values

rows = []
for g, vals in crispr[c_all].iterrows():
    v = vals.values
    ok = ~np.isnan(v)
    if ok.sum() < 40: continue
    r_a, p_a = pearsonr(fds_all[ok], v[ok])
    vw = crispr.loc[g, c_wt].values
    okw = ~np.isnan(vw)
    r_w, p_w = pearsonr(fds_wt[okw], vw[okw]) if okw.sum() >= 30 else (np.nan, np.nan)
    rows.append({"Gene": g, "Mean_Chronos": float(np.nanmean(v)), "r_all": r_a, "P_all": p_a,
                 "r_DoubleWT": r_w, "P_DoubleWT": p_w, "n_all": int(ok.sum()), "n_DoubleWT": int(okw.sum())})
gw = pd.DataFrame(rows)
gw["GW_q"] = false_discovery_control(gw["P_all"].values, method="bh")
gw = gw.sort_values("P_all").reset_index(drop=True)
gw["Rank_Neg"] = gw["r_all"].rank(ascending=True)
gw.to_csv(TDIR / "V3_DepMap_GW_CRISPR_Ranking.csv", index=False)
print("Top 8 GW CRISPR hits (r_all < 0):")
print(gw[gw["r_all"] < 0][["Gene","Mean_Chronos","r_all","P_all","GW_q","r_DoubleWT","P_DoubleWT"]].head(8).to_string(index=False))

# 2. Per-cell-line master table for Fig 3 scatter panels (FDS + mut status + 4 ferroptosis inducers + STT3B/NFE2L2/CUBN)
cell_df = dm[["CellLineName","K2_Ecotype","Ecotype","FDS","FVS","MUT_KEAP1","MUT_NFE2L2","MUT_STK11","MUT_SMARCA4","MUT_KRAS","MUT_TP53"]].copy()
cell_df["Double_WT"] = ((cell_df["MUT_KEAP1"] == 0) & (cell_df["MUT_NFE2L2"] == 0)).astype(int)
for drg in ["ML210", "ML162", "erastin", "1S,3R-RSL-3"]:
    if drg in ctrp.index:
        cell_df[f"CTRP_{drg}"] = ctrp.loc[drg].reindex(cell_df.index)
for g in ["STT3B", "NFE2L2", "CUBN", "CLEC18A", "GPX4", "SLC7A11", "AIFM2", "DHODH", "PGD"]:
    if g in crispr.index:
        cell_df[f"CRISPR_{g}"] = crispr.loc[g].reindex(cell_df.index)
cell_df.reset_index().to_csv(TDIR / "V3_DepMap_CellLine_PanelTable.csv", index=False)
print(f"Saved V3_DepMap_CellLine_PanelTable.csv | shape={cell_df.shape}")
