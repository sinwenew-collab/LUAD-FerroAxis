"""Phase A.2c: Build SU2C-MARK pure LUAD table with locked TCGA FDS/FE1/k2 scores + WES."""
import os, numpy as np, pandas as pd

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
SDIR = os.path.join(ROOT, "data", "ici", "su2c_mark")
OUT = os.path.join(ROOT, "results", "v3_rebuild")
os.makedirs(OUT, exist_ok=True)

core = pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))
def_g = core[core["Axis"] == "Defense"]["Gene"].tolist()
vul_g = core[core["Axis"] == "Vulnerability"]["Gene"].tolist()
branches = {b: grp["Gene"].tolist() for b, grp in core.groupby("Branch", sort=False)}
br_cols = [f"BR_{b}" for b in branches]

def zrows(df):
    return df.sub(df.mean(axis=1), axis=0).div(df.std(axis=1, ddof=1).replace(0, np.nan), axis=0).fillna(0.0)

# Locked centroids from TCGA (k=3 and k=2)
tcga = pd.read_csv(os.path.join(ROOT, "results", "phase2_ecotypes", "TCGA_DualAxis_Scores_and_Clusters.csv"), index_col=0)
cent3 = pd.read_csv(os.path.join(ROOT, "results", "phase2_ecotypes", "LOCKED_TCGA_Ecotype_Centroids_7Branch.csv"), index_col=0)
tcga_z = zrows(tcga[br_cols].T).T
k2_col = [c for c in tcga.columns if "Branch7_KMeans_k2" in c][0]
k2_means = tcga.groupby(k2_col)["FDS_z"].mean()
hi_k2 = k2_means.idxmax()
tcga["K2_Label"] = np.where(tcga[k2_col] == hi_k2, "FDS_High_k2", "FDS_Low_k2")
cent2 = tcga_z.groupby(tcga["K2_Label"]).mean().loc[["FDS_High_k2", "FDS_Low_k2"]]

# Load SU2C-MARK clinical + RNA GCT
clin = pd.read_excel(os.path.join(SDIR, "Table_S1_Clinical_Annotations.xlsx"), skiprows=2)
gct = pd.read_csv(os.path.join(SDIR, "SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct"), sep="\t", skiprows=2)
gct["Description"] = gct["Description"].astype(str)
sample_cols = [c for c in gct.columns if c not in ("Name", "Description")]
sub_gct = gct[gct["Description"].isin(set(core["Gene"]) | {"CD274", "HLA-DRA", "HLA-DRB1", "SQSTM1", "NFE2L2", "KEAP1", "STT3B", "SLC7A11"})].copy()
sub_gct["mean_tpm"] = sub_gct[sample_cols].mean(axis=1)
sub_gct = sub_gct.sort_values("mean_tpm", ascending=False).drop_duplicates("Description").set_index("Description")[sample_cols]
expr = np.log2(sub_gct.astype(float) + 1.0)
print(f"Matched Core60 genes: {sum(g in expr.index for g in core['Gene'])}/60 | GCT samples: {expr.shape[1]}")

# Filter strictly to Adeno (pure LUAD) with RNA
clin_rna = clin[clin["Harmonized_SU2C_RNA_Tumor_Sample_ID_v2"].isin(expr.columns)].copy()
print("Histology counts (all RNA):", clin_rna["Histology_Harmonized"].value_counts(dropna=False).to_dict())
adeno = clin_rna[clin_rna["Histology_Harmonized"] == "Adeno"].copy()
print("Adeno RNA QC counts:", adeno["Pre-treatment_RNA_Sample_QC"].value_counts(dropna=False).to_dict())
print("Adeno RNA_All counts:", adeno["RNA_All"].value_counts(dropna=False).to_dict())

# Score strictly within pure Adeno RNA cohort (zero cross-histology scaling bias)
ad_ids = adeno["Harmonized_SU2C_RNA_Tumor_Sample_ID_v2"].tolist()
z = zrows(expr[ad_ids])
sc = pd.DataFrame(index=ad_ids)
sc["FDS"] = z.loc[[g for g in def_g if g in z.index]].mean(axis=0)
sc["FVS"] = z.loc[[g for g in vul_g if g in z.index]].mean(axis=0)
sc["Net_Axis"] = sc["FDS"] - sc["FVS"]
for b, bg in branches.items():
    sc[f"BR_{b}"] = z.loc[[g for g in bg if g in z.index]].mean(axis=0)
X = zrows(sc[br_cols].T).T
d3 = pd.DataFrame({e: np.sqrt(((X[br_cols] - cent3.loc[e, br_cols])**2).sum(axis=1)) for e in cent3.index}, index=X.index)
d2 = pd.DataFrame({e: np.sqrt(((X[br_cols] - cent2.loc[e, br_cols])**2).sum(axis=1)) for e in cent2.index}, index=X.index)
sc["Ecotype_k3"] = d3.idxmin(axis=1)
sc["Ecotype_k2"] = d2.idxmin(axis=1)
for g in ["CD274", "SQSTM1", "STT3B", "SLC7A11", "HLA-DRA", "HLA-DRB1"]:
    if g in expr.index:
        sc[f"EXPR_{g}"] = expr.loc[g, ad_ids].values

# Merge Exome mutations (KEAP1, STK11, SMARCA4, NFE2L2, KRAS, TP53, EGFR) + Purity + TMB
mut = pd.read_csv(os.path.join(SDIR, "SU2C-MARK_Harmonized_Validated_Damaging_Pivot_Bin_v1.txt"), sep="\t")
keep_m = ["Tumor_Sample_Barcode"] + [g for g in ["KEAP1", "STK11", "SMARCA4", "NFE2L2", "KRAS", "TP53", "EGFR"] if g in mut.columns]
mut_s = mut[keep_m].rename(columns={"Tumor_Sample_Barcode": "Harmonized_SU2C_WES_Tumor_Sample_ID_v2", **{g: f"MUT_{g}" for g in keep_m[1:]}})
pur = pd.read_csv(os.path.join(SDIR, "SU2C-MARK_Harmonized_Absolute_Purity_Ploidy_v1.txt"), sep="\t")
tmb = pd.read_csv(os.path.join(SDIR, "SU2C-MARK_Harmonized_Exome_TMB_Signatures_v1.txt"), sep="\t")[["Harmonized_SU2C_WES_Tumor_Sample_ID_v2", "TMB", "Neoantigens"]]

out_df = adeno.merge(sc.reset_index().rename(columns={"index": "Harmonized_SU2C_RNA_Tumor_Sample_ID_v2"}), on="Harmonized_SU2C_RNA_Tumor_Sample_ID_v2", how="left")
out_df = out_df.merge(mut_s, on="Harmonized_SU2C_WES_Tumor_Sample_ID_v2", how="left")
out_df = out_df.merge(pur, on="Harmonized_SU2C_WES_Tumor_Sample_ID_v2", how="left")
out_df = out_df.merge(tmb, on="Harmonized_SU2C_WES_Tumor_Sample_ID_v2", how="left")
out_path = os.path.join(OUT, "SU2C_MARK_LUAD_probe_table.csv")
out_df.to_csv(out_path, index=False)
print(f"Saved {out_path} | shape={out_df.shape} | WES overlap={out_df['MUT_KEAP1'].notna().sum()}")
print("k2 counts:", out_df["Ecotype_k2"].value_counts().to_dict(), "| k3 counts:", out_df["Ecotype_k3"].value_counts().to_dict())
