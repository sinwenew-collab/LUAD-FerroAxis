"""V4 Step 1a: Build audited V4 master tables (DepMap clean QC, TCGA CNV-clean lesions, Hex 2-ring spatial, scRNA pseudobulk)."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr, fisher_exact, wilcoxon, false_discovery_control

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
RES  = ROOT / "results"
T3   = RES / "v3_rebuild" / "tables"
AUD  = RES / "V3_Audit_20261214"
OUT  = RES / "v4_final" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

# 1. DepMap clean mutation-profiled flag + 17,787 GW CRISPR (Pearson + Spearman + Double-Neg BH q)
dm = pd.read_csv(T3 / "V3_DepMap_CellLine_PanelTable.csv").set_index("ModelID")
crispr = pd.read_csv(RES / "cleaned/depmap/DepMap_LUAD_CRISPR_genesXcells.csv.gz", index_col=0)
prof = pd.Series(True, index=dm.index)
for f in (ROOT / "data/depmap").glob("*LUAD_Mut*"):
    m = pd.read_csv(f, index_col=0)
    prof &= m[["KEAP1", "NFE2L2"]].reindex(dm.index).notna().all(axis=1)
dm["Mut_Profiled"] = prof.astype(int)
dm["Double_Neg_Known"] = ((dm["Mut_Profiled"] == 1) & (dm["MUT_KEAP1"] == 0) & (dm["MUT_NFE2L2"] == 0)).astype(int)
for g in ("STT3A", "SLC3A2"):
    if g in crispr.index: dm[f"CRISPR_{g}"] = crispr.loc[g].reindex(dm.index)
dm.reset_index().to_csv(OUT / "V4_DepMap_CellLine_Clean.csv", index=False)

c_all = crispr.columns.intersection(dm.index)
c_dn  = c_all[dm.loc[c_all, "Double_Neg_Known"] == 1]
fds_a, fds_d = dm.loc[c_all, "FDS"].values, dm.loc[c_dn, "FDS"].values
rows = []
for g, vals in crispr[c_all].iterrows():
    v = vals.values; ok = ~np.isnan(v)
    if ok.sum() < 40: continue
    ra, pa = pearsonr(fds_a[ok], v[ok])
    sa, psa = spearmanr(fds_a[ok], v[ok])
    vd = crispr.loc[g, c_dn].values; okd = ~np.isnan(vd)
    rd, pd_ = pearsonr(fds_d[okd], vd[okd]) if okd.sum() >= 30 else (np.nan, np.nan)
    rows.append(dict(Gene=g, Mean_Chronos=float(np.nanmean(v)), n_all=int(ok.sum()), r_all=ra, P_all=pa,
                     rho_all=sa, P_rho=psa, n_dn=int(okd.sum()), r_dn=rd, P_dn=pd_))
gw = pd.DataFrame(rows)
gw["GW_q"] = false_discovery_control(gw["P_all"].values, method="bh")
gw["GW_q_rho"] = false_discovery_control(gw["P_rho"].values, method="bh")
ok_dn = gw["P_dn"].notna()
gw.loc[ok_dn, "GW_q_dn"] = false_discovery_control(gw.loc[ok_dn, "P_dn"].values, method="bh")
gw.sort_values("P_all").to_csv(OUT / "V4_DepMap_GW_CRISPR_17787.csv", index=False)
print(f"DepMap GW tested={len(gw)} | Mut_Profiled={int(dm['Mut_Profiled'].sum())}/80 | Double_Neg_Known={int(dm['Double_Neg_Known'].sum())}")
print("GW_q < 0.05 (both dirs):", gw.loc[gw["GW_q"] < 0.05, ["Gene","r_all","GW_q","r_dn","GW_q_dn"]].to_string(index=False))

# 2. TCGA KEAP1-WT clean lesions table (explicit complete-case denominators, incl. CUL3 & narrow mut+deepCNV)
tc = pd.read_csv(T3 / "V3_TCGA_KEAP1_WT_Phenocopy_PatientTable.csv")
wt = tc[tc["MUT_KEAP1"] == 0].copy()
wt_cn = wt.dropna(subset=["CNV_KEAP1", "CNV_NFE2L2", "CNV_CUL3"]).copy()
les_rows = []
specs = [
    ("KEAP1 CNV loss",  wt_cn, lambda d: d["CNV_KEAP1"] <= -1),
    ("NFE2L2 CNV gain", wt_cn, lambda d: d["CNV_NFE2L2"] >= 1),
    ("CUL3 CNV loss",   wt_cn, lambda d: d["CNV_CUL3"] <= -1),
    ("SMARCA4 mut",     wt,    lambda d: d["MUT_SMARCA4"] == 1),
    ("NFE2L2 mut",      wt,    lambda d: d["MUT_NFE2L2"] == 1),
    ("STK11 mut",       wt,    lambda d: d["MUT_STK11"] == 1),
    ("Any mut or deep CNV (±2)", wt_cn, lambda d: (d["MUT_SMARCA4"]==1)|(d["MUT_NFE2L2"]==1)|(d["MUT_STK11"]==1)|(d["CNV_KEAP1"]<=-2)|(d["CNV_NFE2L2"]>=2)|(d["CNV_CUL3"]<=-2)),
    ("Any >=1 of 6 lesions",     wt_cn, lambda d: (d["MUT_SMARCA4"]==1)|(d["MUT_NFE2L2"]==1)|(d["MUT_STK11"]==1)|(d["CNV_KEAP1"]<=-1)|(d["CNV_NFE2L2"]>=1)|(d["CNV_CUL3"]<=-1)),
]
for lbl, sub, fn in specs:
    fw = sub[sub["K3_Ecotype"] == "FE1_Fortified"]; nw = sub[sub["K3_Ecotype"] != "FE1_Fortified"]
    a1, n1 = int(fn(fw).sum()), len(fw); a0, n0 = int(fn(nw).sum()), len(nw)
    p = fisher_exact([[a1, n1-a1], [a0, n0-a0]])[1]
    les_rows.append(dict(Lesion=lbl, FE1_WT_n=a1, FE1_WT_tot=n1, FE1_WT_pct=100*a1/n1,
                         NonFE1_WT_n=a0, NonFE1_WT_tot=n0, NonFE1_WT_pct=100*a0/n0, P=p))
les_df = pd.DataFrame(les_rows)
les_df.loc[:5, "BH_q6"] = false_discovery_control(les_df.loc[:5, "P"].values, method="bh")
les_df.to_csv(OUT / "V4_TCGA_KEAP1_WT_Lesions_Clean.csv", index=False)

# 3. Spatial GSE343118 strict hexagonal 2-ring geometry (3*drow^2 + dcol^2 <= 16, max 18 neighbors, excl. self)
sp = pd.read_csv(RES / "phase5_spatial/GSE343118_All10Slices_Spots_Deconv_Scored.csv.gz")
metrics = ["Prop_Malignant", "Prop_B_Cells", "B_TLS_sig", "Prop_Myeloid", "Prop_T_Cells", "Prop_CAF_Fibro"]
s_rows = []
for sl, df in sp.groupby("Slice", sort=True):
    df = df.reset_index(drop=True)
    rr, cc = df["array_row"].values.astype(int), df["array_col"].values.astype(int)
    # Build exact hexagonal 2-ring adjacency via fast bounding-box coordinate lookup
    coord_map = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(rr, cc))}
    offsets = [(dr, dc) for dr in range(-2, 3) for dc in range(-4, 5) if 0 < 3*dr*dr + dc*dc <= 16]
    nbrs = [[coord_map[(r+dr, c+dc)] for dr, dc in offsets if (r+dr, c+dc) in coord_map] for r, c in zip(rr, cc)]
    sub = df[df["Prop_Malignant"] >= 0.40].copy()
    X = np.column_stack([np.ones(len(sub)), sub["Prop_Malignant"].values, np.log1p(sub["n_counts"].values)])
    beta, *_ = np.linalg.lstsq(X, sub["FDS_slice"].values, rcond=None)
    resid = sub["FDS_slice"].values - X @ beta
    hi_i = sub.index[resid >= np.median(resid)].values
    lo_i = sub.index[resid <  np.median(resid)].values
    hi_set = {j for i in hi_i for j in nbrs[i]}; lo_set = {j for i in lo_i for j in nbrs[i]}
    iou = len(hi_set & lo_set) / max(1, len(hi_set | lo_set))
    mat = df[metrics].values
    nhi = np.array([mat[nbrs[i]].mean(0) for i in hi_i if nbrs[i]])
    nlo = np.array([mat[nbrs[i]].mean(0) for i in lo_i if nbrs[i]])
    rec = dict(Slice=sl, Tissue_Type=("LN_Met" if "LN" in sl else "Primary"), n_hi_pur=len(sub), Hex2Ring_IoU=round(iou, 4))
    for k, m in enumerate(metrics):
        nm = "TwoGene_B_sig" if m == "B_TLS_sig" else m
        rec[f"Spot_{nm}_hi"], rec[f"Spot_{nm}_lo"] = float(df.loc[hi_i, m].mean()), float(df.loc[lo_i, m].mean())
        rec[f"Hex2_{nm}_hi"], rec[f"Hex2_{nm}_lo"] = float(nhi[:, k].mean()), float(nlo[:, k].mean())
    s_rows.append(rec)
sp_df = pd.DataFrame(s_rows)
sp_df.to_csv(OUT / "V4_Spatial_10Slice_Hex2Ring.csv", index=False)
prim = sp_df[sp_df["Tissue_Type"] == "Primary"]
print(f"Hex 2-ring Spatial: All10 B_spot P={wilcoxon(sp_df['Spot_Prop_B_Cells_hi'], sp_df['Spot_Prop_B_Cells_lo']).pvalue:.4f}, Hex2 P={wilcoxon(sp_df['Hex2_Prop_B_Cells_hi'], sp_df['Hex2_Prop_B_Cells_lo']).pvalue:.4f}")
print(f"  Primary8 only: B_spot P={wilcoxon(prim['Spot_Prop_B_Cells_hi'], prim['Spot_Prop_B_Cells_lo']).pvalue:.4f} ({int((prim['Spot_Prop_B_Cells_hi']<prim['Spot_Prop_B_Cells_lo']).sum())}/8), Hex2 P={wilcoxon(prim['Hex2_Prop_B_Cells_hi'], prim['Hex2_Prop_B_Cells_lo']).pvalue:.4f} ({int((prim['Hex2_Prop_B_Cells_hi']<prim['Hex2_Prop_B_Cells_lo']).sum())}/8), mean IoU={sp_df['Hex2Ring_IoU'].mean():.3f}")
