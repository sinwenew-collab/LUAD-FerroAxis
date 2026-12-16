import os
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import roc_auc_score, cohen_kappa_score

BASE = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
OUT = os.path.join(BASE, "results", "v8_singlesample_audit")
os.makedirs(OUT, exist_ok=True)

spec = pd.read_csv(os.path.join(BASE, "V8_JTM_Submission_Package", "supplementary", "Supplementary_Tables.xlsx") if False
                   else os.path.join(BASE, "results", "V4_Editorial_Review", "Additional_file_3_score_specification.csv"))
def_genes = spec.loc[spec["Axis"] == "Defense", "Gene"].tolist()
vul_genes = spec.loc[spec["Axis"] == "Vulnerability", "Gene"].tolist()

def compute_ss_rank(expr_gxs):
    """Within-sample percentile rank (0..1) of 30 defense genes across ALL expressed genes in each sample (cohort-free)."""
    # expr_gxs: rows=genes, cols=samples
    ranks = expr_gxs.rank(axis=0, pct=True, na_option="keep")
    dg = [g for g in def_genes if g in ranks.index]
    vg = [g for g in vul_genes if g in ranks.index]
    ss_fds = ranks.loc[dg].mean(axis=0)
    ss_fvs = ranks.loc[vg].mean(axis=0)
    return ss_fds, ss_fvs, len(dg)

def load_gxs(path):
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str)
    return df

rows = []

# 1. TCGA-LUAD (VST and log2TPM — monotonic rank invariance check!)
tcga_vst = load_gxs(os.path.join(BASE, "results", "cleaned", "tcga", "TCGA_LUAD_PCG_VST_OS.csv.gz"))
tcga_tpm = load_gxs(os.path.join(BASE, "results", "cleaned", "tcga", "TCGA_LUAD_PCG_log2TPM_OS.csv.gz"))
tcga_meta = pd.read_csv(os.path.join(BASE, "results", "v3_rebuild", "tables", "V3_TCGA_LUAD_master.csv"))
id_pick = "sample" if len(set(tcga_meta["sample"]) & set(tcga_vst.columns)) > 10 else "patient_id"
tcga_meta = tcga_meta.set_index(id_pick)
ss_vst, _, nd = compute_ss_rank(tcga_vst)
ss_tpm, _, _ = compute_ss_rank(tcga_tpm)
common = tcga_meta.index.intersection(ss_vst.index)
r_vst, p_vst = pearsonr(ss_vst.loc[common], tcga_meta.loc[common, "FDS_z"])
rho_vst, _ = spearmanr(ss_vst.loc[common], tcga_meta.loc[common, "FDS_z"])
r_cross, _ = pearsonr(ss_vst.loc[common], ss_tpm.loc[common])
k_col = "MUT_KEAP1"
wxs = tcga_meta.loc[common].dropna(subset=[k_col])
auc_k_fds = roc_auc_score(wxs[k_col], wxs["FDS_z"])
auc_k_ss  = roc_auc_score(wxs[k_col], ss_vst.loc[wxs.index])
# Lock TCGA threshold matching FDS-high prevalence (71st percentile / Youden)
y_hi = (tcga_meta.loc[common, "K2_Ecotype"] == "FDS_High_k2").astype(int)
auc_cls = roc_auc_score(y_hi, ss_vst.loc[common])
thr_tcga = float(np.quantile(ss_vst.loc[common], 1.0 - y_hi.mean()))
kap_tcga = cohen_kappa_score(y_hi, (ss_vst.loc[common] >= thr_tcga).astype(int))
rows.append({"Cohort": "TCGA-LUAD (VST)", "n": len(common), "Genes_Total": len(tcga_vst), "Def_Cov": f"{nd}/30",
             "r_vs_FDS": round(r_vst, 3), "rho_vs_FDS": round(rho_vst, 3), "ssFDS_median": round(float(ss_vst.loc[common].median()), 4),
             "Extra": f"VST-vs-TPM r={r_cross:.3f}; KEAP1 AUC FDS={auc_k_fds:.3f} vs ss={auc_k_ss:.3f}; k2 AUC={auc_cls:.3f} kappa={kap_tcga:.3f} thr={thr_tcga:.4f}"})

# 2. CPTAC-LUAD RNA & Protein
cp_rna = load_gxs(os.path.join(BASE, "results", "cleaned", "cptac", "CPTAC_LUAD_mrna_log2rpkm.csv.gz"))
cp_prt = load_gxs(os.path.join(BASE, "results", "cleaned", "cptac", "CPTAC_LUAD_protein_log2ratio.csv.gz"))
cp_meta = pd.read_csv(os.path.join(BASE, "results", "v3_rebuild", "tables", "V3_CPTAC_LUAD_master.csv"))
cp_id = "patientId" if "patientId" in cp_meta.columns else cp_meta.columns[0]
cp_meta = cp_meta.set_index(cp_id)
ss_cr, _, nd_r = compute_ss_rank(cp_rna)
ss_cp, _, nd_p = compute_ss_rank(cp_prt)
c_cp = cp_meta.index.intersection(ss_cr.index).intersection(ss_cp.index)
r_cr, _ = pearsonr(ss_cr.loc[c_cp], cp_meta.loc[c_cp, "mRNA_FDS"])
r_cp, _ = pearsonr(ss_cp.loc[c_cp], cp_meta.loc[c_cp, "Prot_FDS"])
r_rp, p_rp = pearsonr(ss_cr.loc[c_cp], ss_cp.loc[c_cp])
rho_rp, _ = spearmanr(ss_cr.loc[c_cp], ss_cp.loc[c_cp])
# Check KEAP1 AUC in CPTAC
cp_k = cp_meta.loc[c_cp, "MUT_KEAP1"] if "MUT_KEAP1" in cp_meta.columns else cp_meta.loc[c_cp, "KEAP1_MUTATION_STATUS"].astype(str).str.contains("1|mut|yes", case=False).astype(int)
auc_cp_k = roc_auc_score(cp_k, ss_cr.loc[c_cp])
# Fixed TCGA cutoff transfer to CPTAC RNA (different platform: RPKM vs VST!)
hi_cp_fixed = (ss_cr.loc[c_cp] >= thr_tcga).mean() * 100
rows.append({"Cohort": "CPTAC-LUAD (RNA)", "n": len(c_cp), "Genes_Total": len(cp_rna), "Def_Cov": f"{nd_r}/30",
             "r_vs_FDS": round(r_cr, 3), "rho_vs_FDS": round(spearmanr(ss_cr.loc[c_cp], cp_meta.loc[c_cp, "mRNA_FDS"]).statistic, 3),
             "ssFDS_median": round(float(ss_cr.loc[c_cp].median()), 4),
             "Extra": f"RNA-Prot ssFDS r={r_rp:.3f} (rho={rho_rp:.3f}, P={p_rp:.2e}); KEAP1 AUC={auc_cp_k:.3f}; TCGA-thr called {hi_cp_fixed:.1f}% High"})
rows.append({"Cohort": "CPTAC-LUAD (Prot)", "n": len(c_cp), "Genes_Total": len(cp_prt), "Def_Cov": f"{nd_p}/30",
             "r_vs_FDS": round(r_cp, 3), "rho_vs_FDS": round(spearmanr(ss_cp.loc[c_cp], cp_meta.loc[c_cp, "Prot_FDS"]).statistic, 3),
             "ssFDS_median": round(float(ss_cp.loc[c_cp].median()), 4), "Extra": "TMT log2 ratio within-sample rank"})

# 3. 5 GEO microarray cohorts (save sample-level ssFDS for R survival audit!)
geo_master = pd.read_csv(os.path.join(BASE, "results", "v3_rebuild", "tables", "V3_POOLED_5GEO_master.csv"))
geo_ss_list = []
for gnm in ["GSE68465", "GSE72094", "GSE31210", "GSE50081", "GSE30219"]:
    ge = load_gxs(os.path.join(BASE, "results", "cleaned", "bulk_geo", f"{gnm}_expr_log2.csv.gz"))
    ss_g, _, nd_g = compute_ss_rank(ge)
    sub = geo_master[geo_master["Cohort"] == gnm].copy()
    sub["ssFDS_rank"] = sub["patient_id"].map(ss_g)
    ok = sub.dropna(subset=["ssFDS_rank", "FDS"])
    rg, _ = pearsonr(ok["ssFDS_rank"], ok["FDS"])
    rhog, _ = spearmanr(ok["ssFDS_rank"], ok["FDS"])
    hi_fix = (ok["ssFDS_rank"] >= thr_tcga).mean() * 100
    rows.append({"Cohort": gnm, "n": len(ok), "Genes_Total": len(ge), "Def_Cov": f"{nd_g}/30",
                 "r_vs_FDS": round(rg, 3), "rho_vs_FDS": round(rhog, 3),
                 "ssFDS_median": round(float(ok["ssFDS_rank"].median()), 4),
                 "Extra": f"TCGA-thr ({thr_tcga:.3f}) called {hi_fix:.1f}% High"})
    geo_ss_list.append(ok)
pd.concat(geo_ss_list, ignore_index=True).to_csv(os.path.join(OUT, "GEO_5cohorts_with_ssFDS.csv"), index=False)

# 4. DepMap 24Q4 LUAD cell lines -> test ssFDS vs STT3B Chronos & 4-FIN AUC!
dm_exp = load_gxs(os.path.join(BASE, "results", "cleaned", "depmap", "DepMap_LUAD_expr_genesXcells.csv.gz"))
ss_dm, _, nd_dm = compute_ss_rank(dm_exp)
dm_cl = pd.read_csv(os.path.join(BASE, "results", "v4_final", "tables", "V4_DepMap_CellLine_Clean.csv"))
dm_cl["ssFDS_rank"] = dm_cl["ModelID"].map(ss_dm)
ok_dm = dm_cl.dropna(subset=["ssFDS_rank", "FDS"])
rdm, _ = pearsonr(ok_dm["ssFDS_rank"], ok_dm["FDS"])
ok_stt = ok_dm.dropna(subset=["CRISPR_STT3B"])
r_stt_fds, p_stt_fds = pearsonr(ok_stt["FDS"], ok_stt["CRISPR_STT3B"])
r_stt_ss,  p_stt_ss  = pearsonr(ok_stt["ssFDS_rank"], ok_stt["CRISPR_STT3B"])
rows.append({"Cohort": "DepMap 24Q4 LUAD", "n": len(ok_dm), "Genes_Total": len(dm_exp), "Def_Cov": f"{nd_dm}/30",
             "r_vs_FDS": round(rdm, 3), "rho_vs_FDS": round(spearmanr(ok_dm["ssFDS_rank"], ok_dm["FDS"]).statistic, 3),
             "ssFDS_median": round(float(ok_dm["ssFDS_rank"].median()), 4),
             "Extra": f"STT3B Chronos (n={len(ok_stt)}): FDS r={r_stt_fds:.3f} (P={p_stt_fds:.2e}) vs ssFDS r={r_stt_ss:.3f} (P={p_stt_ss:.2e})"})

res_df = pd.DataFrame(rows)
res_df.to_csv(os.path.join(OUT, "V8_SingleSample_Rank_Audit.csv"), index=False)
for _, r in res_df.iterrows():
    print(f"{r['Cohort']:18s} n={r['n']:4d} | r={r['r_vs_FDS']:.3f} rho={r['rho_vs_FDS']:.3f} | med={r['ssFDS_median']:.4f} | {r['Extra']}")
