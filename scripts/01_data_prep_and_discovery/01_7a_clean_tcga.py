"""Phase 1.7a: Clean TCGA-LUAD protein-coding raw counts, TPM, clinical OS, mutations, CNV."""
import os, re
import numpy as np
import pandas as pd

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
OLD_BULK = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\data\bulk"
NEW_BULK = os.path.join(ROOT, "data", "bulk")
OUT = os.path.join(ROOT, "results", "cleaned", "tcga")
os.makedirs(OUT, exist_ok=True)

pcg = set(pd.read_csv(os.path.join(ROOT, "data", "cptac", "cbioportal_protein_coding_genes.csv"))["hugoGeneSymbol"])
core60 = set(pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))["Gene"])
pm = pd.read_csv(os.path.join(OLD_BULK, "gencode.v36.annotation.gtf.gene.probemap"), sep="\t")
id2sym = pm.set_index("id")["gene"].to_dict()

def simplify_stage(v):
    if pd.isna(v): return np.nan
    s = str(v).strip().upper().replace("STAGE ", "")
    for pat, lbl in [("IV", "Stage IV"), ("4", "Stage IV"), ("III", "Stage III"), ("3", "Stage III"),
                     ("II", "Stage II"), ("2", "Stage II"), ("I", "Stage I"), ("1", "Stage I")]:
        if s.startswith(pat): return lbl
    return np.nan

def map_pcg_matrix(path, is_log2_counts=False):
    df = pd.read_csv(path, sep="\t", index_col=0)
    syms = df.index.map(id2sym)
    mask = pd.Series(syms, index=df.index).isin(pcg)
    df = df.loc[mask].copy()
    if is_log2_counts:
        df = np.round(np.power(2.0, df) - 1.0).clip(lower=0.0)
    df["gene"] = pd.Series(syms[mask], index=df.index).values
    agg = df.groupby("gene", sort=True).sum() if is_log2_counts else df.groupby("gene", sort=True).mean()
    tum_cols = [c for c in agg.columns if len(c.split("-")) >= 4 and c.split("-")[3].startswith("01")]
    norm_cols = [c for c in agg.columns if len(c.split("-")) >= 4 and c.split("-")[3].startswith("11")]
    tum_pat = agg[tum_cols].T.groupby([c[:12] for c in tum_cols]).mean().T
    if is_log2_counts: tum_pat = np.round(tum_pat).astype(np.int64)
    norm_df = agg[norm_cols].copy()
    norm_df.columns = [f"{c[:12]}_Normal" for c in norm_cols]
    if is_log2_counts: norm_df = np.round(norm_df).astype(np.int64)
    return tum_pat, norm_df, tum_cols

# 1. Raw counts & log2TPM (strictly protein-coding)
cnt_tum, cnt_norm, tum_cols = map_pcg_matrix(os.path.join(NEW_BULK, "TCGA-LUAD.star_counts.tsv.gz"), is_log2_counts=True)
tpm_tum, tpm_norm, _ = map_pcg_matrix(os.path.join(OLD_BULK, "TCGA-LUAD.star_tpm.tsv.gz"), is_log2_counts=False)

# 2. Clinical OS + Stage
surv = pd.read_csv(os.path.join(OLD_BULK, "TCGA-LUAD.survival.tsv.gz"), sep="\t").rename(columns={"_PATIENT": "patient_id"})
surv = surv.dropna(subset=["OS", "OS.time"]).drop_duplicates("patient_id")
surv["OS"] = pd.to_numeric(surv["OS"], errors="coerce"); surv["OS.time"] = pd.to_numeric(surv["OS.time"], errors="coerce")
surv = surv[(surv["OS"].isin([0, 1])) & (surv["OS.time"] > 0)]
clin = pd.read_csv(os.path.join(OLD_BULK, "TCGA-LUAD.clinical.tsv.gz"), sep="\t", low_memory=False)
clin["patient_id"] = clin["sample"].astype(str).str.slice(0, 12)
clin = clin[clin["sample"].isin(tum_cols)].drop_duplicates("patient_id")
meta = surv[["patient_id", "sample", "OS", "OS.time"]].merge(
    clin[["patient_id", "age_at_index.demographic", "gender.demographic", "ajcc_pathologic_stage.diagnoses",
          "ajcc_pathologic_t.diagnoses", "ajcc_pathologic_n.diagnoses", "ajcc_pathologic_m.diagnoses"]],
    on="patient_id", how="left")
common_pats = sorted(set(meta["patient_id"]) & set(cnt_tum.columns) & set(tpm_tum.columns))
meta = meta[meta["patient_id"].isin(common_pats)].sort_values("patient_id").reset_index(drop=True)
meta["Age"] = pd.to_numeric(meta["age_at_index.demographic"], errors="coerce")
meta["Gender"] = meta["gender.demographic"].astype(str).str.strip().str.title().replace({"Nan": np.nan, "'--": np.nan})
meta["Stage"] = meta["ajcc_pathologic_stage.diagnoses"].apply(simplify_stage)
meta = meta[["patient_id", "sample", "OS", "OS.time", "Age", "Gender", "Stage",
             "ajcc_pathologic_t.diagnoses", "ajcc_pathologic_n.diagnoses", "ajcc_pathologic_m.diagnoses"]]

# 3. Somatic mutations (WXS primary + MC3 fallback) & TMB + GISTIC2 CNV
wxs = pd.read_csv(os.path.join(NEW_BULK, "TCGA-LUAD.somaticmutation_wxs.tsv.gz"), sep="\t", low_memory=False)
wxs["pid"] = wxs["sample"].astype(str).str.slice(0, 12)
wxs_ns = wxs[~wxs["effect"].astype(str).str.contains("synonymous|intron|UTR|intergenic|non_coding", case=False, na=False)]
tmb = wxs_ns.groupby("pid").size().rename("NonSyn_MutCount")
wxs_pats = set(wxs["pid"])
drivers = ["TP53", "KRAS", "EGFR", "KEAP1", "STK11", "NFE2L2", "SMARCA4", "RBM10", "BRAF", "NF1", "PIK3CA", "SETD2", "ARID1A"]
mut_mat = pd.DataFrame(index=common_pats)
mut_mat["has_WXS"] = [1 if p in wxs_pats else 0 for p in common_pats]
mut_mat["NonSyn_MutCount"] = [int(tmb.get(p, 0)) if p in wxs_pats else np.nan for p in common_pats]
for g in drivers:
    gp = set(wxs_ns.loc[wxs_ns["gene"] == g, "pid"])
    mut_mat[f"MUT_{g}"] = [1 if p in gp else (0 if p in wxs_pats else np.nan) for p in common_pats]
meta = meta.merge(mut_mat.reset_index().rename(columns={"index": "patient_id"}), on="patient_id", how="left")

gistic = pd.read_csv(os.path.join(NEW_BULK, "TCGA-LUAD_Gistic2_thresholded.tsv.gz"), sep="\t", index_col=0)
gistic.columns = [c[:12] for c in gistic.columns]
gistic = gistic.T.groupby(level=0).first().T
gistic_os = gistic.reindex(columns=[p for p in common_pats if p in gistic.columns])

# Save outputs
meta.to_csv(os.path.join(OUT, "TCGA_LUAD_clinical_OS_mut.csv"), index=False)
cnt_tum[common_pats].to_csv(os.path.join(OUT, "TCGA_LUAD_PCG_rawcounts_OS.csv.gz"), compression="gzip")
pd.concat([cnt_tum[common_pats], cnt_norm], axis=1).to_csv(os.path.join(OUT, "TCGA_LUAD_PCG_rawcounts_TN.csv.gz"), compression="gzip")
tpm_tum[common_pats].to_csv(os.path.join(OUT, "TCGA_LUAD_PCG_log2TPM_OS.csv.gz"), compression="gzip")
pd.concat([tpm_tum[common_pats], tpm_norm], axis=1).to_csv(os.path.join(OUT, "TCGA_LUAD_PCG_log2TPM_TN.csv.gz"), compression="gzip")
gistic_os.to_csv(os.path.join(OUT, "TCGA_LUAD_GISTIC2_CNV_OS.csv.gz"), compression="gzip")
print(f"TCGA clean done: OS n={len(common_pats)} (deaths={(meta['OS']==1).sum()}), Normal n={cnt_norm.shape[1]}, PCGs={cnt_tum.shape[0]}, Core60={len(core60 & set(cnt_tum.index))}/60, WXS={int(meta['has_WXS'].sum())}, CNV={gistic_os.shape[1]}")
