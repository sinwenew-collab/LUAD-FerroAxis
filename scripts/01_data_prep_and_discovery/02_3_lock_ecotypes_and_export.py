"""Phase 2.3: Lock FE1-Fortified / FE2-Vulnerable / FE3-Quiescent centroids on TCGA and project zero-leakage."""
import os
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
OUT = os.path.join(ROOT, "results", "phase2_ecotypes")
os.makedirs(os.path.join(OUT, "locked_assignments"), exist_ok=True)

core = pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))
def_genes = core[core["Axis"] == "Defense"]["Gene"].tolist()
vul_genes = core[core["Axis"] == "Vulnerability"]["Gene"].tolist()
branches = {b: grp["Gene"].tolist() for b, grp in core.groupby("Branch", sort=False)}
br_cols = [f"BR_{b}" for b in branches.keys()]

ECO_MAP = {1: "FE1_Fortified", 2: "FE2_Vulnerable", 3: "FE3_Quiescent"}
tcga = pd.read_csv(os.path.join(OUT, "TCGA_DualAxis_Scores_and_Clusters.csv"), index_col=0)
tcga["Ecotype"] = tcga["Branch7_KMeans_k3"].map(ECO_MAP)

def zscore_rows(df):
    return df.sub(df.mean(axis=1), axis=0).div(df.std(axis=1, ddof=1).replace(0, np.nan), axis=0).fillna(0.0)

def compute_scores(expr_df):
    present = [g for g in core["Gene"] if g in expr_df.index]
    z = zscore_rows(expr_df.loc[present])
    sc = pd.DataFrame(index=expr_df.columns)
    sc["FDS"] = z.loc[[g for g in def_genes if g in z.index]].mean(axis=0)
    sc["FVS"] = z.loc[[g for g in vul_genes if g in z.index]].mean(axis=0)
    sc["Net_Axis"] = sc["FDS"] - sc["FVS"]
    for b, bg in branches.items():
        bg_in = [g for g in bg if g in z.index]
        sc[f"BR_{b}"] = z.loc[bg_in].mean(axis=0) if bg_in else np.nan
    return sc

# Lock TCGA 7-branch centroids strictly on TCGA-LUAD (n=503)
tcga_br_z = zscore_rows(tcga[br_cols].T).T
centroids = tcga_br_z.groupby(tcga["Ecotype"]).mean().loc[["FE1_Fortified", "FE2_Vulnerable", "FE3_Quiescent"]]
centroids.to_csv(os.path.join(OUT, "LOCKED_TCGA_Ecotype_Centroids_7Branch.csv"))

def assign_ecotype(sc_df):
    X = zscore_rows(sc_df[br_cols].T).T
    avail = [c for c in br_cols if X[c].notna().all()]
    dists = pd.DataFrame({e: np.sqrt(((X[avail] - centroids.loc[e, avail]) ** 2).sum(axis=1)) for e in centroids.index}, index=X.index)
    sc_out = sc_df.copy()
    sc_out["Ecotype"] = dists.idxmin(axis=1)
    return sc_out

# Save TCGA locked table + driver mutation BH-FDR table + GISTIC2 CNV test for Core 60
tcga.to_csv(os.path.join(OUT, "locked_assignments", "TCGA_LUAD_locked_ecotypes.csv"))
mut_rows = []
for g in ["KEAP1", "NFE2L2", "STK11", "KRAS", "TP53", "EGFR", "SMARCA4", "RBM10", "BRAF", "NF1", "PIK3CA", "SETD2", "ARID1A"]:
    sub = tcga.dropna(subset=[f"MUT_{g}"])
    ct = pd.crosstab(sub["Ecotype"], sub[f"MUT_{g}"])
    p = stats.chi2_contingency(ct)[1] if ct.shape[1] == 2 else 1.0
    rates = {e: 100.0 * sub.loc[sub["Ecotype"] == e, f"MUT_{g}"].mean() for e in centroids.index}
    mut_rows.append({"Gene": g, **rates, "P": p})
mut_df = pd.DataFrame(mut_rows)
mut_df["FDR"] = multipletests(mut_df["P"], method="fdr_bh")[1]
mut_df.to_csv(os.path.join(OUT, "TCGA_DriverMutation_Enrichment_FE.csv"), index=False)

# Project onto 5 GEO Bulk cohorts
geo_dir = os.path.join(ROOT, "results", "cleaned", "bulk_geo")
pooled_rows = []
for gn in ["GSE72094", "GSE68465", "GSE31210", "GSE50081", "GSE30219"]:
    expr = pd.read_csv(os.path.join(geo_dir, f"{gn}_expr_log2.csv.gz"), index_col=0)
    clin = pd.read_csv(os.path.join(geo_dir, f"{gn}_clinical_OS.csv"))
    sc = assign_ecotype(compute_scores(expr))
    m = clin.merge(sc.reset_index().rename(columns={"index": "patient_id"}), on="patient_id", how="inner")
    m.to_csv(os.path.join(OUT, "locked_assignments", f"{gn}_locked_ecotypes.csv"), index=False)
    m["Cohort"] = gn
    pooled_rows.append(m[["Cohort", "patient_id", "OS", "OS.time", "Ecotype", "FDS", "FVS", "Net_Axis"]])
pd.concat(pooled_rows, ignore_index=True).to_csv(os.path.join(OUT, "locked_assignments", "POOLED_5GEO_locked_ecotypes.csv"), index=False)

# Project onto CPTAC (mRNA + Protein) and DepMap (80 LUAD lines)
cp_dir = os.path.join(ROOT, "results", "cleaned", "cptac")
cp_clin = pd.read_csv(os.path.join(cp_dir, "CPTAC_LUAD_clinical.csv")).set_index("sampleId")
sc_cpm = assign_ecotype(compute_scores(pd.read_csv(os.path.join(cp_dir, "CPTAC_LUAD_mrna_log2rpkm.csv.gz"), index_col=0)))
sc_cpp = assign_ecotype(compute_scores(pd.read_csv(os.path.join(cp_dir, "CPTAC_LUAD_protein_log2ratio.csv.gz"), index_col=0)))
cp_out = cp_clin.loc[sc_cpm.index].join(sc_cpm.add_prefix("mRNA_")).join(sc_cpp.add_prefix("Prot_"))
cp_out.to_csv(os.path.join(OUT, "locked_assignments", "CPTAC_LUAD_locked_ecotypes.csv"))

dm_dir = os.path.join(ROOT, "results", "cleaned", "depmap")
dm_meta = pd.read_csv(os.path.join(dm_dir, "DepMap_LUAD_meta_mut.csv"))
dm_expr = pd.read_csv(os.path.join(dm_dir, "DepMap_LUAD_expr_genesXcells.csv.gz"), index_col=0)
dm_sc = assign_ecotype(compute_scores(dm_expr))
dm_out = dm_meta.merge(dm_sc.reset_index().rename(columns={"index": "ModelID"}), on="ModelID", how="inner")
dm_out.to_csv(os.path.join(OUT, "locked_assignments", "DepMap_LUAD_locked_ecotypes.csv"), index=False)

print("Locked FE1/FE2/FE3 exported for TCGA, 5 GEO, CPTAC (mRNA+Prot), and DepMap!")
print("DepMap LUAD ecotype counts:", dm_out["Ecotype"].value_counts().to_dict())
print("Top enriched TCGA driver mutations (FDR < 0.05):")
print(mut_df[mut_df["FDR"] < 0.05].sort_values("P").to_string(index=False))
