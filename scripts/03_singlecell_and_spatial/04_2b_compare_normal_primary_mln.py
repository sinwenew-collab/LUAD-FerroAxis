"""Phase 4.2b: Unified Normal (11 pts) -> Primary tS1/tS2 (11 pts) -> LN Metastasis mLN (7 pts) comparison."""
import os
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy import stats

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
SC_DIR = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\results\step4_cache\GSE131907_tLung_nLung_10x"
OUT = os.path.join(ROOT, "results", "phase4_scrna")

core = pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))
def_genes = core[core["Axis"] == "Defense"]["Gene"].tolist()
vul_genes = core[core["Axis"] == "Vulnerability"]["Gene"].tolist()
branches = {b: grp["Gene"].tolist() for b, grp in core.groupby("Branch", sort=False)}
fdvi_sig = pd.read_csv(os.path.join(ROOT, "results", "phase3_fdvi", "LOCKED_FDVI_Signature_Genes.csv"))

mln_norm = pd.read_csv(os.path.join(OUT, "GSE131907_mLN_Malignant_TargetPanel_log1pCP10K.csv.gz"), index_col=0)
mln_meta = pd.read_csv(os.path.join(OUT, "GSE131907_mLN_Malignant_Meta.csv"), index_col=0)
epi_obs = pd.read_csv(os.path.join(OUT, "GSE131907_Epithelial_Obs_Scored.csv"), index_col=0)

# Extract exact same 97 target genes log1p(CP10K) for Normal + Primary epithelial cells from 10x sparse mtx
X = sio.mmread(os.path.join(SC_DIR, "matrix.mtx.gz")).T.tocsr()
genes = pd.read_csv(os.path.join(SC_DIR, "features.tsv.gz"), sep="\t", header=None)[0].astype(str).values
bcs = pd.read_csv(os.path.join(SC_DIR, "barcodes.tsv.gz"), sep="\t", header=None)[0].astype(str).values
bc2i = {b: i for i, b in enumerate(bcs)}
g2i = {g: i for i, g in enumerate(genes)}

epi_idx = [bc2i[b] for b in epi_obs.index]
tcols = [g for g in mln_norm.columns if g in g2i]
g_idx = [g2i[g] for g in tcols]
lib = np.asarray(X[epi_idx, :].sum(axis=1)).ravel()
sub_raw = X[epi_idx, :][:, g_idx].toarray().astype(np.float32)
epi_norm = pd.DataFrame(np.log1p(sub_raw / np.maximum(lib[:, None], 1.0) * 1e4), index=epi_obs.index, columns=tcols)

# Stack Normal + Primary + mLN into ONE unified log1p(CP10K) table (n = 12,956 epithelial cells across 29 samples!)
comb = pd.concat([epi_norm[tcols], mln_norm[tcols]], axis=0)
Z = (comb - comb.mean(axis=0)) / comb.std(axis=0).replace(0, 1.0)

meta_epi = epi_obs[["Sample", "Sample_Origin", "Cell_subtype"]].copy()
meta_epi["Stage_Group"] = np.where(meta_epi["Sample_Origin"] == "nLung", "1_Normal_Lung",
                           np.where(meta_epi["Cell_subtype"] == "tS1", "2_Primary_tS1", "3_Primary_tS2_tS3"))
meta_mln = mln_meta[["Sample", "Sample_Origin", "Cell_subtype"]].copy()
meta_mln["Stage_Group"] = "4_LN_Metastasis"
meta_all = pd.concat([meta_epi, meta_mln], axis=0)

meta_all["FDS"] = Z[[g for g in def_genes if g in Z.columns]].mean(axis=1)
meta_all["FVS"] = Z[[g for g in vul_genes if g in Z.columns]].mean(axis=1)
meta_all["Net_Axis"] = meta_all["FDS"] - meta_all["FVS"]
fg = fdvi_sig[fdvi_sig["Gene"].isin(Z.columns)]
meta_all["FDVI"] = Z[fg["Gene"].values].values @ fg["Beta"].values
for b, bg in branches.items():
    meta_all[f"BR_{b}"] = Z[[g for g in bg if g in Z.columns]].mean(axis=1)
meta_all["AT2_sig"] = Z[[g for g in ["SFTPB","SFTPC","SFTPD","NAPSA","NKX2-1"] if g in Z.columns]].mean(axis=1)

meta_all.to_csv(os.path.join(OUT, "GSE131907_Unified_Normal_Primary_mLN_Cells.csv"))
pat = meta_all.groupby(["Stage_Group", "Sample"])[["FDS", "FVS", "Net_Axis", "FDVI", "BR_NRF2_Redox_Detox", "BR_SystemXc_GSH_GPX4", "BR_FSP1_CoQ10_BH4", "BR_PUFA_Peroxidation", "AT2_sig"]].mean().reset_index()
pat.to_csv(os.path.join(OUT, "GSE131907_Unified_Normal_Primary_mLN_PatientMeans.csv"), index=False)

print(f"=== Unified Single-Cell Progression (Normal -> tS1 -> tS2/tS3 -> LN Met, total cells={len(meta_all)}) ===")
print(pat.groupby("Stage_Group")[["FDS", "FVS", "Net_Axis", "FDVI", "BR_NRF2_Redox_Detox", "BR_SystemXc_GSH_GPX4", "BR_PUFA_Peroxidation", "AT2_sig"]].mean().round(3).to_string())
print("\nPatient-level Kruskal-Wallis & Trend (1_Normal -> 2_tS1 -> 3_tS2 -> 4_mLN):")
pat["Ord"] = pat["Stage_Group"].str[0].astype(int)
for col in ["FDS", "Net_Axis", "FDVI", "BR_NRF2_Redox_Detox", "BR_SystemXc_GSH_GPX4", "BR_FSP1_CoQ10_BH4", "BR_PUFA_Peroxidation"]:
    grps = [g[col].values for _, g in pat.groupby("Stage_Group")]
    p_kw = stats.kruskal(*grps)[1]
    r_tr, p_tr = stats.spearmanr(pat["Ord"], pat[col])
    p_mln_vs_n = stats.mannwhitneyu(pat.loc[pat["Ord"]==4, col], pat.loc[pat["Ord"]==1, col])[1]
    p_mln_vs_s1 = stats.mannwhitneyu(pat.loc[pat["Ord"]==4, col], pat.loc[pat["Ord"]==2, col])[1]
    print(f"  {col:22s}: KW P={p_kw:.3g} | Trend r={r_tr:+.3f} (P={p_tr:.3g}) | mLN vs Normal P={p_mln_vs_n:.3g} | mLN vs tS1 P={p_mln_vs_s1:.3g}")
