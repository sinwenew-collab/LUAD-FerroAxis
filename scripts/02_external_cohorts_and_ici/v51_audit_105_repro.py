import os
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, mannwhitneyu

BASE = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
OUT = os.path.join(BASE, "results", "v5_ext_genotyped")

c20 = pd.read_csv(os.path.join(BASE, "results", "v3_rebuild", "tables", "V3_CPTAC_LUAD_master.csv"))
gdc = pd.read_csv(os.path.join(OUT, "V51_Ext3_Primary_LUAD_Master.csv"))
gdc = gdc[(gdc["Cohort"] == "luad_cptac_gdc") & (gdc["Sequenced"] == 1)].copy()

id_col = "patientId"
m = c20.merge(gdc, on="patientId", suffixes=("_c20", "_gdc"))
print(f"Matched CPTAC-2020 vs CPTAC-3 GDC primary patients: {len(m)}")
fc_m = "mRNA_FDS"
kc_m = "mRNA_K2_Ecotype"
mc_m = "MUT_KEAP1_c20" if "MUT_KEAP1_c20" in m.columns else "KEAP1_MUTATION_STATUS"
print("  KEAP1_20 values:", m[mc_m].value_counts(dropna=False).to_dict())

r_val, p_val = pearsonr(m[fc_m], m["FDS"])
ct = pd.crosstab(m[kc_m], m["K2_Ecotype"])
agree = int((m[kc_m] == m["K2_Ecotype"]).sum())
n = len(m)
p0 = agree / n
pe = sum((ct.loc[k].sum() / n) * (ct[k].sum() / n) for k in ct.index if k in ct.columns)
kappa = (p0 - pe) / (1 - pe)
m["K2_Agree"] = (m[kc_m] == m["K2_Ecotype"]).astype(int)
med_ag = m.loc[m["K2_Agree"] == 1, "K2_Margin"].median()
med_dis = m.loc[m["K2_Agree"] == 0, "K2_Margin"].median()
p_mar = mannwhitneyu(m.loc[m["K2_Agree"] == 0, "K2_Margin"], m.loc[m["K2_Agree"] == 1, "K2_Margin"]).pvalue

# Check KEAP1 call discordance
m["KEAP1_20"] = pd.to_numeric(m[mc_m], errors="coerce").fillna(0).astype(int) if m[mc_m].dtype != object else m[mc_m].astype(str).str.contains("1|mut|yes|true", case=False, na=False).astype(int)
m["KEAP1_GDC"] = pd.to_numeric(m["MUT_KEAP1_gdc"] if "MUT_KEAP1_gdc" in m.columns else m["MUT_KEAP1"], errors="coerce").fillna(0).astype(int)
disc_k = m[m["KEAP1_20"] != m["KEAP1_GDC"]][["patientId", "sampleId", "KEAP1_20", "KEAP1_GDC", kc_m, "K2_Ecotype"]]

print(f"FDS r = {r_val:.3f} (P={p_val:.2e}) | K2 agreement = {agree}/{n} ({100*p0:.1f}%), kappa = {kappa:.3f}")
print("Confusion matrix (rows=CPTAC-2020 RPKM, cols=CPTAC-3 GDC TPM):")
print(ct)
print(f"Boundary margin |d_Low - d_High|: discordant med={med_dis:.3f} vs concordant med={med_ag:.3f} (MW P={p_mar:.2e})")
print(f"KEAP1 call discordances: {len(disc_k)}")
if len(disc_k): print(disc_k.to_string(index=False))

summary_rows = [
    {"Metric": "Overlapping primary patients (CPTAC-2020 RPKM vs CPTAC-3 GDC TPM)", "Value": f"{n}"},
    {"Metric": "Continuous FDS Pearson r (P value)", "Value": f"{r_val:.3f} (P={p_val:.2e})"},
    {"Metric": "k=2 class concordance (Cohen's kappa)", "Value": f"{agree}/{n} ({100*p0:.1f}%; kappa={kappa:.3f})"},
    {"Metric": "Confusion matrix (2020_Hi->GDC_Hi / 2020_Hi->GDC_Lo / 2020_Lo->GDC_Hi / 2020_Lo->GDC_Lo)",
     "Value": f"{ct.loc['FDS_High_k2','FDS_High_k2']} / {ct.loc['FDS_High_k2','FDS_Low_k2']} / {ct.loc['FDS_Low_k2','FDS_High_k2']} / {ct.loc['FDS_Low_k2','FDS_Low_k2']}"},
    {"Metric": "Centroid boundary margin |d_Low - d_High| (Discordant vs Concordant)", "Value": f"{med_dis:.3f} vs {med_ag:.3f} (Mann-Whitney P={p_mar:.2e})"},
    {"Metric": "KEAP1 nonsynonymous mutation concordance across pipelines", "Value": f"{n - len(disc_k)}/{n} ({100*(n-len(disc_k))/n:.1f}%; {len(disc_k)} discordant cases: {', '.join(disc_k['patientId'].tolist())})"},
]
pd.DataFrame(summary_rows).to_csv(os.path.join(OUT, "V51_TableS15D_CPTAC_Reproducibility.csv"), index=False)
