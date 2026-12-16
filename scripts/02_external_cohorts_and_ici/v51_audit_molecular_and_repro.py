import os
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact, beta, pearsonr

BASE = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
DATA = os.path.join(BASE, "data", "ext_genotyped")
OUT = os.path.join(BASE, "results", "v5_ext_genotyped")

df = pd.read_csv(os.path.join(OUT, "V51_Ext3_Primary_LUAD_Master.csv"))
seq = df[df["Sequenced"] == 1].copy()
nonov = seq[seq["CPTAC2020_Overlap"] == 0].copy()

def clopper_pearson(k, n):
    lo = 0.0 if k == 0 else beta.ppf(0.025, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(0.975, k + 1, n - k)
    return 100.0 * lo, 100.0 * hi

# 1. Molecular replication: per cohort + Pooled Primary (447) + Strictly Non-Overlapping Primary (342)
mol_rows = []
sets = [(c, g) for c, g in seq.groupby("Cohort")] + [("Pooled_Primary_447", seq), ("NonOverlapping_Primary_342", nonov)]
for lbl, sub in sets:
    hi = sub[sub["K2_Ecotype"] == "FDS_High_k2"]; lo = sub[sub["K2_Ecotype"] == "FDS_Low_k2"]
    hm, lm = int((hi["MUT_KEAP1"] == 1).sum()), int((lo["MUT_KEAP1"] == 1).sum())
    tot_m = hm + lm
    ci_l, ci_h = clopper_pearson(hm, tot_m) if tot_m > 0 else (np.nan, np.nan)
    p_k = fisher_exact([[hm, len(hi)-hm], [lm, len(lo)-lm]]).pvalue
    wt = sub[sub["MUT_KEAP1"] == 0]
    fe1 = wt[wt["K3_Ecotype"] == "FE1_Fortified"]
    k2ex = wt[(wt["K2_Ecotype"] == "FDS_High_k2") & (wt["K3_Ecotype"] != "FE1_Fortified")]
    k2lo = wt[wt["K2_Ecotype"] == "FDS_Low_k2"]
    p_nrf = mannwhitneyu(fe1["NRF2_5"], k2ex["NRF2_5"]).pvalue
    p_mhc = mannwhitneyu(fe1["MHC2"], k2ex["MHC2"]).pvalue
    p_mhc_lo = mannwhitneyu(fe1["MHC2"], k2lo["MHC2"]).pvalue
    mol_rows.append({
        "Subset": lbl, "Primary_RNA_WXS_n": len(sub),
        "KEAP1_Capture": f"{hm}/{tot_m} ({100*hm/tot_m:.1f}%; 95% CI {ci_l:.1f}-{ci_h:.1f}%)",
        "KEAP1_High_vs_Low": f"{hm}/{len(hi)} vs {lm}/{len(lo)}", "KEAP1_Fisher_P": p_k,
        "FE1_WT_n": len(fe1), "k2Ex_WT_n": len(k2ex), "k2Lo_WT_n": len(k2lo),
        "NRF2_FE1_vs_k2Ex": f"{fe1['NRF2_5'].median():.3f} vs {k2ex['NRF2_5'].median():.3f}", "NRF2_MW_P": p_nrf,
        "MHC2_FE1_vs_k2Ex": f"{fe1['MHC2'].median():.3f} vs {k2ex['MHC2'].median():.3f}", "MHC2_MW_P": p_mhc,
        "MHC2_FE1_vs_k2Lo_P": p_mhc_lo,
    })
mol_df = pd.DataFrame(mol_rows)
mol_df.to_csv(os.path.join(OUT, "V51_TableS15A_Molecular_Replication.csv"), index=False)
print("=== PART A: MOLECULAR REPLICATION ===")
for _, r in mol_df.iterrows():
    print(f"{r['Subset']:26s} n={r['Primary_RNA_WXS_n']:3d} | KEAP1={r['KEAP1_Capture']:34s} P={r['KEAP1_Fisher_P']:.2e} | NRF2 P={r['NRF2_MW_P']:.4g} | MHC2(FE1/Ex) P={r['MHC2_MW_P']:.4g} | MHC2(FE1/Lo) P={r['MHC2_FE1_vs_k2Lo_P']:.4g}")

# 2. 4-Group Genotype x Defense comparison (WT/Low, WT/High, Mut/High, Mut/Low descriptive)
g4_rows = []
for lbl, sub in [("Pooled_Primary_447", seq), ("NonOverlapping_Primary_342", nonov)]:
    sub = sub.copy()
    sub["Grp4"] = np.where((sub["MUT_KEAP1"]==0)&(sub["K2_Ecotype"]=="FDS_Low_k2"), "KEAP1-WT / Low-defense",
                  np.where((sub["MUT_KEAP1"]==0)&(sub["K2_Ecotype"]=="FDS_High_k2"), "KEAP1-WT / High-defense",
                  np.where((sub["MUT_KEAP1"]==1)&(sub["K2_Ecotype"]=="FDS_High_k2"), "KEAP1-Mut / High-defense", "KEAP1-Mut / Low-defense")))
    wt_lo = sub[sub["Grp4"]=="KEAP1-WT / Low-defense"]; wt_hi = sub[sub["Grp4"]=="KEAP1-WT / High-defense"]; mu_hi = sub[sub["Grp4"]=="KEAP1-Mut / High-defense"]
    p_n_wl_wh = mannwhitneyu(wt_hi["NRF2_5"], wt_lo["NRF2_5"]).pvalue
    p_n_wh_mh = mannwhitneyu(mu_hi["NRF2_5"], wt_hi["NRF2_5"]).pvalue
    p_m_wl_wh = mannwhitneyu(wt_hi["MHC2"], wt_lo["MHC2"]).pvalue
    for gnm in ["KEAP1-WT / Low-defense", "KEAP1-WT / High-defense", "KEAP1-Mut / High-defense", "KEAP1-Mut / Low-defense"]:
        s = sub[sub["Grp4"] == gnm]
        g4_rows.append({"Subset": lbl, "Group4": gnm, "n": len(s),
                        "FDS_med": round(float(s["FDS"].median()), 3) if len(s) else np.nan,
                        "NRF2_med": round(float(s["NRF2_5"].median()), 3) if len(s) else np.nan,
                        "MHC2_med": round(float(s["MHC2"].median()), 3) if len(s) else np.nan,
                        "Note": f"WT-Hi vs WT-Lo NRF2 P={p_n_wl_wh:.2e}; Mut-Hi vs WT-Hi NRF2 P={p_n_wh_mh:.3g}; WT-Hi vs WT-Lo MHC2 P={p_m_wl_wh:.3g}" if gnm=="KEAP1-WT / High-defense" else ("Descriptive only (n=1)" if "Mut / Low" in gnm else "")})
pd.DataFrame(g4_rows).to_csv(os.path.join(OUT, "V51_TableS15B_FourGroup_GenotypeDefense.csv"), index=False)
print("\n=== PART B: 4-GROUP GENOTYPE x DEFENSE ===")
for r in g4_rows:
    print(f"  {r['Subset']:26s} | {r['Group4']:24s} n={r['n']:3d} | NRF2={r['NRF2_med']} | MHC2={r['MHC2_med']} | {r['Note']}")

# 3. Circularity sensitivity (exclude NFE2L2/KEAP1) + 43-common-gene sensitivity
spec = pd.read_csv(os.path.join(BASE, "results", "V4_Editorial_Review", "Additional_file_3_score_specification.csv"))
branches = spec[["Branch", "FDS_High_k2", "FDS_Low_k2", "FE1_Fortified", "FE2_Vulnerable", "FE3_Quiescent"]].drop_duplicates().set_index("Branch")
br_order = list(branches.index)
# Find common core-60 genes across all 3 cohorts
core60 = set(spec["Gene"])
common60 = set(core60)
for sid in ["luad_cptac_gdc", "luad_oncosg_2020", "luad_cas_2020"]:
    cols = set(pd.read_csv(os.path.join(DATA, f"{sid}_mrna.csv"), nrows=1).columns)
    common60 &= cols
sens_rows = []
for mode, drop_set in [("Exclude_NFE2L2_KEAP1", {"NFE2L2", "KEAP1"}), (f"Common_{len(common60)}_CoreGenes", core60 - common60)]:
    out_k2, out_k3 = {}, {}
    for sid in ["luad_cptac_gdc", "luad_oncosg_2020", "luad_cas_2020"]:
        sub_ids = seq[seq["Cohort"] == sid]["sampleId"].tolist()
        rna = pd.read_csv(os.path.join(DATA, f"{sid}_mrna.csv"))
        rna = rna[rna["sampleId"].isin(sub_ids)].drop_duplicates("patientId").set_index("sampleId")
        gcols = [c for c in rna.columns if c != "patientId"]
        X = rna[gcols].apply(pd.to_numeric, errors="coerce")
        if np.nanmin(X.values) >= 0 and np.nanmax(X.values) > 50: X = np.log2(X.clip(lower=0) + 1.0)
        Z = ((X - X.mean()) / X.std(ddof=1)).fillna(0.0)
        B = pd.DataFrame({br: Z[[g for g in spec.loc[spec["Branch"]==br, "Gene"] if g in Z.columns and g not in drop_set]].mean(axis=1) for br in br_order})
        Bz = ((B - B.mean()) / B.std(ddof=1)).fillna(0.0)
        d2 = pd.DataFrame({c: np.sqrt(((Bz[br_order] - branches[c]) ** 2).sum(axis=1)) for c in ["FDS_High_k2", "FDS_Low_k2"]})
        d3 = pd.DataFrame({c: np.sqrt(((Bz[br_order] - branches[c]) ** 2).sum(axis=1)) for c in ["FE1_Fortified", "FE2_Vulnerable", "FE3_Quiescent"]})
        out_k2.update(d2.idxmin(axis=1).to_dict()); out_k3.update(d3.idxmin(axis=1).to_dict())
    tmp = seq.copy(); tmp["K2_s"] = tmp["sampleId"].map(out_k2); tmp["K3_s"] = tmp["sampleId"].map(out_k3)
    for lbl, ss in [("Primary_447", tmp), ("NonOv_342", tmp[tmp["CPTAC2020_Overlap"]==0])]:
        hm = int(((ss["K2_s"]=="FDS_High_k2") & (ss["MUT_KEAP1"]==1)).sum()); tm = int((ss["MUT_KEAP1"]==1).sum())
        wt = ss[ss["MUT_KEAP1"]==0]
        p_nrf = mannwhitneyu(wt.loc[wt["K3_s"]=="FE1_Fortified","NRF2_5"], wt.loc[(wt["K2_s"]=="FDS_High_k2")&(wt["K3_s"]!="FE1_Fortified"),"NRF2_5"]).pvalue
        flips = int((ss["K2_s"] != ss["K2_Ecotype"]).sum())
        sens_rows.append({"Sensitivity": mode, "Subset": lbl, "K2_Flips": flips, "KEAP1_Capture": f"{hm}/{tm} ({100*hm/tm:.1f}%)", "NRF2_FE1_vs_k2Ex_P": p_nrf})
pd.DataFrame(sens_rows).to_csv(os.path.join(OUT, "V51_TableS15C_GeneSensitivity.csv"), index=False)
print("\n=== PART C: CIRCULARITY & COMMON-GENE SENSITIVITY ===")
for r in sens_rows:
    print(f"  {r['Sensitivity']:22s} | {r['Subset']:12s} | flips={r['K2_Flips']:2d} | KEAP1={r['KEAP1_Capture']} | NRF2 P={r['NRF2_FE1_vs_k2Ex_P']:.4g}")
