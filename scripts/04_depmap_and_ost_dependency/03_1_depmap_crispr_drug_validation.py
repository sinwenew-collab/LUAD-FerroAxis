"""Phase 3.1: DepMap 24Q4 CRISPR Chronos + CTRPv2/GDSC2/PRISM real functional validation in LUAD cell lines."""
import os
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
DM = os.path.join(ROOT, "results", "cleaned", "depmap")
OUT = os.path.join(ROOT, "results", "phase3_functional")
os.makedirs(OUT, exist_ok=True)

core = pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))
dm_meta = pd.read_csv(os.path.join(ROOT, "results", "phase2_ecotypes", "locked_assignments", "DepMap_LUAD_locked_ecotypes.csv")).set_index("ModelID")
crispr = pd.read_csv(os.path.join(DM, "DepMap_LUAD_CRISPR_genesXcells.csv.gz"), index_col=0)
ctrp = pd.read_csv(os.path.join(DM, "CTRPv2_LUAD_AUC.csv.gz"), index_col=0)
gdsc2 = pd.read_csv(os.path.join(DM, "GDSC2_LUAD_lnIC50.csv.gz"), index_col=0)
prism1 = pd.read_csv(os.path.join(DM, "PRISM19Q4_Primary_LUAD_LFC.csv.gz"), index_col=0)
prism2 = pd.read_csv(os.path.join(DM, "PRISM19Q4_Secondary_LUAD_AUC.csv.gz"), index_col=0)

# 1. Verify driver mutations in DepMap LUAD cell lines across FE1 / FE2 / FE3
print("=== 1. DepMap LUAD Cell Lines (n=80): Driver Mutation & Axis Profile ===")
for e in ["FE1_Fortified", "FE2_Vulnerable", "FE3_Quiescent"]:
    sub = dm_meta[dm_meta["Ecotype"] == e]
    print(f"  {e:15s} (n={len(sub):2d}): FDS={sub['FDS'].mean():+.2f} FVS={sub['FVS'].mean():+.2f} | "
          f"KEAP1={100*sub['MUT_KEAP1'].mean():4.1f}% STK11={100*sub['MUT_STK11'].mean():4.1f}% "
          f"SMARCA4={100*sub['MUT_SMARCA4'].mean():4.1f}% EGFR={100*sub['MUT_EGFR'].mean():4.1f}% KRAS={100*sub['MUT_KRAS'].mean():4.1f}%")
for g in ["KEAP1", "STK11", "SMARCA4", "EGFR", "KRAS", "TP53"]:
    ct = pd.crosstab(dm_meta["Ecotype"], dm_meta[f"MUT_{g}"])
    p = stats.chi2_contingency(ct)[1] if ct.shape[1] == 2 else 1.0
    r_fds, p_fds = stats.mannwhitneyu(dm_meta.loc[dm_meta[f"MUT_{g}"]==1, "FDS"], dm_meta.loc[dm_meta[f"MUT_{g}"]==0, "FDS"])
    print(f"  DepMap MUT_{g:7s}: Ecotype Chi2 P={p:.2e} | FDS Mut vs WT MWU P={p_fds:.2e} (diff={dm_meta.loc[dm_meta[f'MUT_{g}']==1,'FDS'].mean()-dm_meta.loc[dm_meta[f'MUT_{g}']==0,'FDS'].mean():+.2f})")

# 2. CTRPv2 Experimental Ferroptosis Inducer AUC Validation (n=58 LUAD lines)
print("\n=== 2. CTRPv2 Experimental Ferroptosis & Redox Drug Sensitivity (AUC: lower = more sensitive) ===")
ferro_drugs = ["1S,3R-RSL-3", "ML162", "ML210", "erastin", "CIL56", "CIL70", "CIL55A", "PRIMA-1", "PRIMA-1-Met",
               "piperlongumine", "sorafenib", "lovastatin", "fluvastatin", "simvastatin", "erlotinib", "gefitinib", "afatinib", "selumetinib"]
ctrp_rows = []
for dr in ctrp.columns:
    if ":" in dr: continue
    s = ctrp[dr].dropna()
    idx = s.index.intersection(dm_meta.index)
    if len(idx) < 20: continue
    y = s.loc[idx]; m = dm_meta.loc[idx]
    r_fds, p_fds = stats.spearmanr(m["FDS"], y)
    r_fvs, p_fvs = stats.spearmanr(m["FVS"], y)
    r_net, p_net = stats.spearmanr(m["Net_Axis"], y)
    g1 = y[m["Ecotype"] == "FE1_Fortified"]; g2 = y[m["Ecotype"] == "FE2_Vulnerable"]; g3 = y[m["Ecotype"] == "FE3_Quiescent"]
    kw_p = stats.kruskal(g1, g2, g3)[1] if (len(g1)>=3 and len(g2)>=3 and len(g3)>=3) else np.nan
    p12 = stats.mannwhitneyu(g1, g2)[1] if (len(g1)>=3 and len(g2)>=3) else np.nan
    ctrp_rows.append({"Drug": dr, "n": len(idx), "r_FDS": r_fds, "P_FDS": p_fds, "r_FVS": r_fvs, "P_FVS": p_fvs,
                      "r_Net": r_net, "P_Net": p_net, "KW_P": kw_p, "FE1_vs_FE2_P": p12,
                      "Med_FE1": g1.median(), "Med_FE2": g2.median(), "Med_FE3": g3.median()})
ctrp_df = pd.DataFrame(ctrp_rows)
ctrp_df["FDR_FDS"] = multipletests(ctrp_df["P_FDS"], method="fdr_bh")[1]
ctrp_df["FDR_Net"] = multipletests(ctrp_df["P_Net"], method="fdr_bh")[1]
ctrp_df.to_csv(os.path.join(OUT, "DepMap_CTRPv2_AllSingleAgents_Stats.csv"), index=False)
for dr in ferro_drugs:
    sub = ctrp_df[ctrp_df["Drug"] == dr]
    if len(sub) > 0:
        r = sub.iloc[0]
        print(f"  {dr:16s} (n={int(r['n']):2d}): r_FDS={r['r_FDS']:+.3f} (P={r['P_FDS']:.2e}) | r_FVS={r['r_FVS']:+.3f} (P={r['P_FVS']:.2e}) | r_Net={r['r_Net']:+.3f} (P={r['P_Net']:.2e}) | Med FE1={r['Med_FE1']:.2f} FE2={r['Med_FE2']:.2f} FE3={r['Med_FE3']:.2f} (1v2 P={r['FE1_vs_FE2_P']:.2e})")

# 3. DepMap 24Q4 CRISPR Chronos Genetic Dependencies (n=51 LUAD lines)
print("\n=== 3. DepMap 24Q4 CRISPR Chronos Dependencies (Core Ferroptosis Genes & Unbiased Screen) ===")
c_ids = crispr.columns.intersection(dm_meta.index)
cm = dm_meta.loc[c_ids]
c_mat = crispr[c_ids]

crispr_rows = []
for g in c_mat.index:
    vals = c_mat.loc[g].dropna()
    if len(vals) < 30: continue
    m_sub = cm.loc[vals.index]
    r_fds, p_fds = stats.spearmanr(m_sub["FDS"], vals)
    r_fvs, p_fvs = stats.spearmanr(m_sub["FVS"], vals)
    r_net, p_net = stats.spearmanr(m_sub["Net_Axis"], vals)
    g1 = vals[m_sub["Ecotype"] == "FE1_Fortified"]
    g2 = vals[m_sub["Ecotype"] == "FE2_Vulnerable"]
    g3 = vals[m_sub["Ecotype"] == "FE3_Quiescent"]
    p12 = stats.mannwhitneyu(g1, g2)[1] if (len(g1) >= 3 and len(g2) >= 3) else np.nan
    p1_oth = stats.mannwhitneyu(g1, vals[m_sub["Ecotype"] != "FE1_Fortified"])[1] if len(g1) >= 3 else np.nan
    crispr_rows.append({"Gene": g, "Mean_Chronos": vals.mean(), "FE1_Med": g1.median(), "FE2_Med": g2.median(),
                        "FE3_Med": g3.median(), "Diff_FE1_vs_Oth": g1.median() - vals[m_sub["Ecotype"] != "FE1_Fortified"].median(),
                        "r_FDS": r_fds, "P_FDS": p_fds, "r_FVS": r_fvs, "P_FVS": p_fvs, "r_Net": r_net, "P_Net": p_net,
                        "P_FE1_vs_FE2": p12, "P_FE1_vs_Oth": p1_oth})
cr_df = pd.DataFrame(crispr_rows)
cr_df["FDR_FDS"] = multipletests(cr_df["P_FDS"], method="fdr_bh")[1]
cr_df["FDR_FE1_vs_Oth"] = multipletests(cr_df["P_FE1_vs_Oth"].fillna(1.0), method="fdr_bh")[1]
cr_df.to_csv(os.path.join(OUT, "DepMap_CRISPR_GenomeWide_Stats.csv"), index=False)

core_cr = cr_df[cr_df["Gene"].isin(core["Gene"])].merge(core[["Gene", "Axis", "Branch"]], on="Gene")
core_cr["FDR_Core_FDS"] = multipletests(core_cr["P_FDS"], method="fdr_bh")[1]
core_cr.sort_values("P_FDS").to_csv(os.path.join(OUT, "DepMap_CRISPR_Core60_Stats.csv"), index=False)
print("Top Core Ferroptosis Genes by CRISPR Dependency Correlation with FDS (n=51):")
for _, r in core_cr.sort_values("P_FDS").head(15).iterrows():
    print(f"  {r['Gene']:8s} ({r['Axis'][:3]:3s}/{r['Branch'][:10]:10s}): Mean={r['Mean_Chronos']:+.2f} | FE1={r['FE1_Med']:+.2f} FE2={r['FE2_Med']:+.2f} FE3={r['FE3_Med']:+.2f} | r_FDS={r['r_FDS']:+.3f} (P={r['P_FDS']:.2e}, FDR={r['FDR_Core_FDS']:.2e}) | r_FVS={r['r_FVS']:+.3f}")

print("\nTop Genome-Wide FE1-Selective Synthetic Lethal CRISPR Targets (r_FDS < 0 & FE1_Med < -0.3):")
sl = cr_df[(cr_df["r_FDS"] < -0.30) & (cr_df["FE1_Med"] < -0.30)].sort_values("P_FDS").head(15)
for _, r in sl.iterrows():
    print(f"  {r['Gene']:10s}: FE1={r['FE1_Med']:+.2f} FE2={r['FE2_Med']:+.2f} FE3={r['FE3_Med']:+.2f} | r_FDS={r['r_FDS']:+.3f} (P={r['P_FDS']:.2e}, GW-FDR={r['FDR_FDS']:.2e})")

# 4. PRISM Secondary (n=45, 1,448 drugs) & GDSC2 (n=47, 198 drugs) Selective Drug Scans
def scan_drugs(mat, label):
    rows = []
    for dr in mat.columns:
        s = mat[dr].dropna()
        idx = s.index.intersection(dm_meta.index)
        if len(idx) < 20: continue
        y = s.loc[idx]; m = dm_meta.loc[idx]
        r_fds, p_fds = stats.spearmanr(m["FDS"], y)
        r_net, p_net = stats.spearmanr(m["Net_Axis"], y)
        g1 = y[m["Ecotype"] == "FE1_Fortified"]; g2 = y[m["Ecotype"] == "FE2_Vulnerable"]
        p12 = stats.mannwhitneyu(g1, g2)[1] if (len(g1) >= 3 and len(g2) >= 3) else np.nan
        rows.append({"Drug": dr, "n": len(idx), "r_FDS": r_fds, "P_FDS": p_fds, "r_Net": r_net, "P_Net": p_net,
                     "FE1_vs_FE2_P": p12, "Med_FE1": g1.median(), "Med_FE2": g2.median()})
    df = pd.DataFrame(rows)
    df["FDR_FDS"] = multipletests(df["P_FDS"], method="fdr_bh")[1]
    df.to_csv(os.path.join(OUT, f"DepMap_{label}_Stats.csv"), index=False)
    print(f"\n=== Top {label} Compounds by FDS Correlation (Neg r = FE1-Sensitive; Pos r = FE2-Sensitive/FE1-Resistant) ===")
    print("  [FE1-Sensitive (r_FDS < 0)]:")
    for _, r in df[df["r_FDS"] < 0].sort_values("P_FDS").head(8).iterrows():
        print(f"    {r['Drug']:32s} (n={int(r['n']):2d}): r_FDS={r['r_FDS']:+.3f} (P={r['P_FDS']:.2e}) | FE1={r['Med_FE1']:.2f} vs FE2={r['Med_FE2']:.2f}")
    print("  [FE2-Sensitive / FE1-Resistant (r_FDS > 0)]:")
    for _, r in df[df["r_FDS"] > 0].sort_values("P_FDS").head(8).iterrows():
        print(f"    {r['Drug']:32s} (n={int(r['n']):2d}): r_FDS={r['r_FDS']:+.3f} (P={r['P_FDS']:.2e}) | FE1={r['Med_FE1']:.2f} vs FE2={r['Med_FE2']:.2f}")

scan_drugs(gdsc2, "GDSC2")
scan_drugs(prism2, "PRISM2")
