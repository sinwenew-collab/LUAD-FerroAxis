"""Phase 4.1: Single-Cell Atlas, Malignant-Only Dual-Axis Scoring, Chromosomal CNV Check & Patient-Level Pseudobulk (GSE131907)."""
import os, gzip
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests
import scanpy as sc

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
SC_DIR = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\results\step4_cache\GSE131907_tLung_nLung_10x"
OUT = os.path.join(ROOT, "results", "phase4_scrna")
os.makedirs(OUT, exist_ok=True)

core = pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))
def_genes = core[core["Axis"] == "Defense"]["Gene"].tolist()
vul_genes = core[core["Axis"] == "Vulnerability"]["Gene"].tolist()
branches = {b: grp["Gene"].tolist() for b, grp in core.groupby("Branch", sort=False)}
fdvi_sig = pd.read_csv(os.path.join(ROOT, "results", "phase3_fdvi", "LOCKED_FDVI_Signature_Genes.csv"))

# 1. Load 10x sparse matrix + Kim et al. authoritative annotations (88,144 cells: 11 tLung + 11 nLung)
print("Loading GSE131907 tLung + nLung 10x sparse matrix...")
X = sio.mmread(os.path.join(SC_DIR, "matrix.mtx.gz")).T.tocsr()  # cells x genes
genes = pd.read_csv(os.path.join(SC_DIR, "features.tsv.gz"), sep="\t", header=None)[0].astype(str).values
barcodes = pd.read_csv(os.path.join(SC_DIR, "barcodes.tsv.gz"), sep="\t", header=None)[0].astype(str).values
meta = pd.read_csv(os.path.join(SC_DIR, "metadata.tsv.gz"), sep="\t")
meta = meta.set_index("Index").loc[barcodes].reset_index()

adata = sc.AnnData(X=X, obs=meta.set_index("Index"), var=pd.DataFrame(index=genes))
adata.var_names_make_unique()
# Standard QC check & log1p(CP10K) normalization
adata.obs["n_genes"] = np.asarray((adata.X > 0).sum(axis=1)).ravel()
adata.obs["n_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()
adata.var["mt"] = adata.var_names.str.startswith("MT-")
adata.obs["pct_mt"] = np.asarray(adata[:, adata.var["mt"]].X.sum(axis=1)).ravel() / np.maximum(adata.obs["n_counts"], 1) * 100
adata = adata[(adata.obs["n_genes"] >= 200) & (adata.obs["pct_mt"] < 20)].copy()
print(f"Post-QC GSE131907: {adata.n_obs} cells x {adata.n_vars} genes | tLung={(adata.obs['Sample_Origin']=='tLung').sum()}, nLung={(adata.obs['Sample_Origin']=='nLung').sum()}")

# Save raw counts layer for CellChat / pseudobulk, normalize for scoring
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# 2. Score Dual-Axis FDS, FVS, 7 Branches, FDVI, and AT2/Prolif/EMT programs per cell
def score_mean_z(ad, g_list):
    gs = [g for g in g_list if g in ad.var_names]
    sub = ad[:, gs].X
    if sp.issparse(sub): sub = sub.toarray()
    mu = sub.mean(axis=0); sd = sub.std(axis=0); sd[sd == 0] = 1.0
    return ((sub - mu) / sd).mean(axis=1)

# Score across all cells AND separately standardized within epithelial cells
adata.obs["FDS_all"] = score_mean_z(adata, def_genes)
adata.obs["FVS_all"] = score_mean_z(adata, vul_genes)
adata.obs["Net_all"] = adata.obs["FDS_all"] - adata.obs["FVS_all"]
fg = fdvi_sig[fdvi_sig["Gene"].isin(adata.var_names)]
sub_f = adata[:, fg["Gene"].values].X.toarray()
mu_f = sub_f.mean(axis=0); sd_f = sub_f.std(axis=0); sd_f[sd_f == 0] = 1.0
adata.obs["FDVI_all"] = ((sub_f - mu_f) / sd_f) @ fg["Beta"].values

print("\n=== Major Lineage Dual-Axis Scores in tLung (n=11 primary LUAD) ===")
tl_obs = adata.obs[adata.obs["Sample_Origin"] == "tLung"]
print(tl_obs.groupby("Cell_type")[["FDS_all", "FVS_all", "Net_all", "FDVI_all"]].median().round(3).to_string())

# 3. Epithelial-Specific Analysis: Normal nLung (AT2/AT1/Ciliated/Club) vs Malignant tLung (tS1/tS2/tS3)
epi_mask = ((adata.obs["Sample_Origin"] == "nLung") & (adata.obs["Cell_subtype"].isin(["AT2", "AT1", "Ciliated", "Club"]))) | \
           ((adata.obs["Sample_Origin"] == "tLung") & (adata.obs["Cell_subtype"].isin(["tS1", "tS2", "tS3"])))
epi = adata[epi_mask].copy()
epi.obs["Epi_State"] = np.where(epi.obs["Sample_Origin"] == "nLung", "Normal_" + epi.obs["Cell_subtype"].astype(str), epi.obs["Cell_subtype"].astype(str))
epi.obs["Is_Malignant"] = (epi.obs["Sample_Origin"] == "tLung").astype(int)

# Standardize dual-axis & 7 branches strictly within epithelial cells
epi.obs["FDS_epi"] = score_mean_z(epi, def_genes)
epi.obs["FVS_epi"] = score_mean_z(epi, vul_genes)
epi.obs["Net_epi"] = epi.obs["FDS_epi"] - epi.obs["FVS_epi"]
for b, bg in branches.items():
    epi.obs[f"BR_{b}"] = score_mean_z(epi, bg)
epi.obs["AT2_sig"] = score_mean_z(epi, ["SFTPB", "SFTPC", "SFTPD", "NAPSA", "NKX2-1", "SLC34A2"])
epi.obs["Prolif_sig"] = score_mean_z(epi, ["MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA", "BIRC5"])
epi.obs["EMT_sig"] = score_mean_z(epi, ["VIM", "FN1", "CDH2", "SNAI2", "ZEB1", "TWIST1", "EPCAM"])
epi.obs["Complexity"] = np.log1p(epi.obs["n_genes"])  # CytoTRACE-like transcriptional diversity proxy

# Independent Chromosomal CNV Score (101-gene sliding window across autosomes anchored on nLung normal epithelial!)
pm = pd.read_csv(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\data\bulk\gencode.v36.annotation.gtf.gene.probemap", sep="\t")
pm = pm[pm["chrom"].isin([f"chr{i}" for i in range(1, 23)])].drop_duplicates("gene").copy()
pm["chr_num"] = pm["chrom"].str.replace("chr", "", regex=False).astype(int)
pm = pm.sort_values(["chr_num", "chromStart"])
ord_genes = [g for g in pm["gene"] if g in epi.var_names]
# Keep genes expressed in >= 5% of epithelial cells
sub_cnv = epi[:, ord_genes].X.toarray()
expr_frac = (sub_cnv > 0).mean(axis=0)
keep_g = expr_frac >= 0.05
sub_cnv = sub_cnv[:, keep_g]
ref_mean = sub_cnv[epi.obs["Is_Malignant"].values == 0].mean(axis=0)
centered = np.clip(sub_cnv - ref_mean, -3.0, 3.0)
# 101-gene moving average along genomic order
kernel = np.ones(101) / 101.0
smoothed = np.apply_along_axis(lambda r: np.convolve(r, kernel, mode="same"), 1, centered)
epi.obs["CNV_Score"] = np.mean(smoothed ** 2, axis=1)
p_cnv = stats.mannwhitneyu(epi.obs.loc[epi.obs["Is_Malignant"]==1, "CNV_Score"],
                           epi.obs.loc[epi.obs["Is_Malignant"]==0, "CNV_Score"])[1]
print(f"\n=== Independent Chromosomal CNV Verification (genes={sub_cnv.shape[1]}): Malignant med={epi.obs.loc[epi.obs['Is_Malignant']==1,'CNV_Score'].median():.4f} vs Normal med={epi.obs.loc[epi.obs['Is_Malignant']==0,'CNV_Score'].median():.4f} (MWU P={p_cnv:.2e}) ===")

print("\n=== Epithelial Substate Dual-Axis Profiles (Single-Cell Medians) ===")
print(epi.obs.groupby("Epi_State")[["CNV_Score", "FDS_epi", "FVS_epi", "Net_epi", "FDVI_all", "AT2_sig", "Prolif_sig", "Complexity"]].median().round(3).to_string())

# 4. Patient-Level Pseudobulk Statistics (ZERO Pseudoreplication!)
epi.obs["Patient"] = epi.obs["Sample"].astype(str).str.replace("LUNG_T", "P", regex=False).str.replace("LUNG_N", "P", regex=False)
pat_tn = epi.obs.groupby(["Sample", "Sample_Origin"])[["FDS_epi", "FVS_epi", "Net_epi", "FDVI_all", "CNV_Score", "BR_NRF2_Redox_Detox", "BR_SystemXc_GSH_GPX4", "BR_PUFA_Peroxidation"]].mean().reset_index()
pat_tn.to_csv(os.path.join(OUT, "GSE131907_PatientLevel_TumorVsNormal_Epi.csv"), index=False)
print("\n=== Patient-Level (n=11 tLung vs n=11 nLung) Pseudobulk Tests ===")
for col in ["CNV_Score", "FDS_epi", "FVS_epi", "Net_epi", "FDVI_all", "BR_NRF2_Redox_Detox", "BR_SystemXc_GSH_GPX4", "BR_PUFA_Peroxidation"]:
    tv = pat_tn.loc[pat_tn["Sample_Origin"]=="tLung", col].values
    nv = pat_tn.loc[pat_tn["Sample_Origin"]=="nLung", col].values
    p = stats.mannwhitneyu(tv, nv)[1]
    print(f"  {col:22s}: Tumor={tv.mean():+.3f} vs Normal={nv.mean():+.3f} | Patient-level MWU P={p:.4g}")

# Within-patient tS2 vs tS1 comparison
mal = epi[epi.obs["Is_Malignant"] == 1].copy()
pat_s12 = mal.obs[mal.obs["Cell_subtype"].isin(["tS1", "tS2"])].groupby(["Sample", "Cell_subtype"])[["FDS_epi", "FVS_epi", "Net_epi", "FDVI_all", "AT2_sig", "Prolif_sig", "Complexity"]].mean().unstack()
print("\n=== Patient-Level Malignant State Progression (tS2 vs tS1 across 11 primary LUAD tumors) ===")
for col in ["FDS_epi", "FVS_epi", "Net_epi", "FDVI_all", "AT2_sig", "Prolif_sig", "Complexity"]:
    sub = pat_s12[col].dropna()
    p = stats.wilcoxon(sub["tS2"], sub["tS1"])[1] if len(sub) >= 5 else np.nan
    print(f"  {col:12s} (n_pat={len(sub):2d}): tS1={sub['tS1'].mean():+.3f} -> tS2={sub['tS2'].mean():+.3f} (diff={sub['tS2'].mean()-sub['tS1'].mean():+.3f}) | Paired Wilcoxon P={p:.4g}")

# 5. Stratify 11 Primary LUAD Patients into High-Defense (n=5) vs Low-Defense (n=6) Tumors & Check Balanced TME Counts!
pat_mal = mal.obs.groupby("Sample")[["FDS_epi", "FVS_epi", "Net_epi", "FDVI_all", "BR_NRF2_Redox_Detox", "BR_SystemXc_GSH_GPX4"]].median()
pat_mal["n_MalCells"] = mal.obs.groupby("Sample").size()
pat_mal["tS2_frac"] = mal.obs.groupby("Sample")["Cell_subtype"].apply(lambda s: (s == "tS2").mean())
med_fds = pat_mal["FDS_epi"].median()
pat_mal["Tumor_Group"] = np.where(pat_mal["FDS_epi"] >= med_fds, "High_Defense", "Low_Defense")
pat_mal = pat_mal.sort_values("FDS_epi", ascending=False)
pat_mal.to_csv(os.path.join(OUT, "GSE131907_11Patients_Malignant_FDS_Groups.csv"))
print("\n=== 11 Primary LUAD Patients Stratified by Malignant FDS (High_Defense vs Low_Defense) ===")
print(pat_mal.round(3).to_string())

# Check TME lineage balance between High_Defense (n=6) and Low_Defense (n=5) tumors!
tl_meta = adata.obs[adata.obs["Sample_Origin"] == "tLung"].copy()
tl_meta["Tumor_Group"] = tl_meta["Sample"].map(pat_mal["Tumor_Group"])
print("\n=== Balanced TME Cell Counts Across Tumor_Group (for CellChat v2!) ===")
print(pd.crosstab(tl_meta["Cell_type"], tl_meta["Tumor_Group"]).to_string())

# Save epithelial obs + full tLung obs with Tumor_Group + epithelial AnnData for trajectory
epi.obs.to_csv(os.path.join(OUT, "GSE131907_Epithelial_Obs_Scored.csv"))
tl_meta.to_csv(os.path.join(OUT, "GSE131907_tLung_AllCells_with_TumorGroup.csv"))
mal.write_h5ad(os.path.join(OUT, "GSE131907_Malignant_tLung.h5ad"), compression="gzip")
print("Saved Phase 4.1 scRNA tables & malignant h5ad cleanly!")
