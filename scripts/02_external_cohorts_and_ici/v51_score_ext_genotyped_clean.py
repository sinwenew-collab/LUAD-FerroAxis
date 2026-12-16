import os, re
import numpy as np
import pandas as pd

BASE = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
DATA = os.path.join(BASE, "data", "ext_genotyped")
OUT = os.path.join(BASE, "results", "v5_ext_genotyped")

spec = pd.read_csv(os.path.join(BASE, "results", "V4_Editorial_Review", "Additional_file_3_score_specification.csv"))
branches = spec[["Branch", "FDS_High_k2", "FDS_Low_k2", "FE1_Fortified", "FE2_Vulnerable", "FE3_Quiescent"]].drop_duplicates().set_index("Branch")
br_order = list(branches.index)
def_genes = spec.loc[spec["Axis"] == "Defense", "Gene"].tolist()
vul_genes = spec.loc[spec["Axis"] == "Vulnerability", "Gene"].tolist()
nrf2_genes = ["ABCC2", "HMOX1", "ME1", "PIR", "SRXN1"]
mhc2_genes = ["HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1", "CIITA", "CD74"]
gdc_cptac = pd.read_csv(os.path.join(DATA, "gdc_cptac3_lung_clinical.csv")).drop_duplicates("patientId")
cptac20_pts = set(pd.read_csv(os.path.join(BASE, "data", "cptac", "cptac_luad_2020_clinical_patient.csv"))["patientId"])

def clean_stage_strict(s):
    if pd.isna(s): return np.nan
    t = str(s).upper().strip()
    m = re.match(r"^(?:STAGE\s*)?(IV|III|II|I)(?:[ABC][0-9]?)?(?:\b|$)", t)
    if m: return f"Stage {m.group(1)}"
    m2 = re.match(r"^(?:STAGE\s*)?([1-4])(?:[ABC][0-9]?)?(?:\b|$)", t)
    if m2: return {"1": "Stage I", "2": "Stage II", "3": "Stage III", "4": "Stage IV"}[m2.group(1)]
    return np.nan

def zscore_df(df):
    return (df - df.mean(axis=0)) / df.std(axis=0, ddof=1)

all_rows, cov_rows = [], []
for sid in ["luad_cptac_gdc", "luad_oncosg_2020", "luad_cas_2020"]:
    rna = pd.read_csv(os.path.join(DATA, f"{sid}_mrna.csv"))
    clin_s = pd.read_csv(os.path.join(DATA, f"{sid}_clin_sample.csv"))
    seq_s = set(pd.read_csv(os.path.join(DATA, f"{sid}_seq_samples.csv"))["sampleId"])
    # Strict primary lung filter (removes C243909, C266664 telencephalon metastases in CPTAC-3)
    if "PRIMARY_SITE" in clin_s.columns:
        prim_s = set(clin_s.loc[clin_s["PRIMARY_SITE"].astype(str).str.lower() == "lung", "sampleId"])
        rna = rna[rna["sampleId"].isin(prim_s)].copy()
    rna = rna.drop_duplicates("patientId").reset_index(drop=True)
    gcols = [c for c in rna.columns if c not in ["sampleId", "patientId"]]
    X = rna[gcols].apply(pd.to_numeric, errors="coerce")
    vmin, vmax = np.nanmin(X.values), np.nanmax(X.values)
    is_linear = (vmin >= 0) and (vmax > 50)
    if is_linear: X = np.log2(X.clip(lower=0) + 1.0)
    Z = zscore_df(X).fillna(0.0)

    c60 = [g for g in (def_genes + vul_genes) if g in Z.columns]
    cn5 = [g for g in nrf2_genes if g in Z.columns]
    cm8 = [g for g in mhc2_genes if g in Z.columns]
    cov_rows.append({"Cohort": sid, "Primary_RNA_n": len(rna), "Core60_Cov": f"{len(c60)}/60",
                     "NRF2_Cov": f"{len(cn5)}/5", "MHC2_Cov": f"{len(cm8)}/8",
                     "Scale": "log2(TPM+1)" if sid=="luad_cptac_gdc" else ("log-RSEM Z" if sid=="luad_oncosg_2020" else "log2(FPKM+1)")})

    df = rna[["sampleId", "patientId"]].copy()
    df["Cohort"] = sid
    df["CPTAC2020_Overlap"] = df["patientId"].isin(cptac20_pts).astype(int)
    df["FDS"] = Z[[g for g in def_genes if g in Z.columns]].mean(axis=1)
    df["FVS"] = Z[[g for g in vul_genes if g in Z.columns]].mean(axis=1)
    df["NRF2_5"] = Z[cn5].mean(axis=1)
    df["MHC2"] = Z[cm8].mean(axis=1)

    B = pd.DataFrame({br: Z[[g for g in spec.loc[spec["Branch"]==br, "Gene"] if g in Z.columns]].mean(axis=1) for br in br_order})
    Bz = zscore_df(B).fillna(0.0)
    d2 = pd.DataFrame({c: np.sqrt(((Bz[br_order] - branches[c]) ** 2).sum(axis=1)) for c in ["FDS_High_k2", "FDS_Low_k2"]})
    df["K2_Ecotype"] = d2.idxmin(axis=1)
    df["K2_Margin"] = (d2["FDS_Low_k2"] - d2["FDS_High_k2"]).abs()
    d3 = pd.DataFrame({c: np.sqrt(((Bz[br_order] - branches[c]) ** 2).sum(axis=1)) for c in ["FE1_Fortified", "FE2_Vulnerable", "FE3_Quiescent"]})
    df["K3_Ecotype"] = d3.idxmin(axis=1)

    # Strict same-sample mutation matching
    df["Sequenced"] = df["sampleId"].isin(seq_s).astype(int)
    mdf = pd.read_csv(os.path.join(DATA, f"{sid}_mutations.csv"))
    if not mdf.empty:
        mdf = mdf[~mdf["mutType"].astype(str).str.contains("Silent|Intron|UTR|Flank|IGR|RNA", case=False, na=False)]
    for g in ["KEAP1", "NFE2L2", "SMARCA4", "STK11", "CUL3", "KRAS", "EGFR", "TP53"]:
        msamp = set(mdf.loc[mdf["Gene"] == g, "sampleId"]) if not mdf.empty else set()
        df[f"MUT_{g}"] = np.where(df["Sequenced"] == 1, df["sampleId"].isin(msamp).astype(float), np.nan)

    cp = pd.read_csv(os.path.join(DATA, f"{sid}_clin_patient.csv"))
    df = df.merge(cp, on="patientId", how="left")
    if sid == "luad_cas_2020" and "TUMOR_STAGE" in clin_s.columns:
        df = df.merge(clin_s[["sampleId", "TUMOR_STAGE"]].drop_duplicates("sampleId"), on="sampleId", how="left")
    if sid == "luad_cptac_gdc":
        df = df.merge(gdc_cptac, on="patientId", how="left")
        t_days = df["GDC_DaysDeath"].fillna(df["GDC_DaysFollowUp"])
        df["OS_Time_Months"] = pd.to_numeric(t_days, errors="coerce") / 30.4375
        df["OS_Event"] = np.where(df["GDC_Vital"] == "Dead", 1.0, np.where(df["GDC_Vital"] == "Alive", 0.0, np.nan))
        df.loc[df["OS_Time_Months"].isna() | (df["OS_Time_Months"] <= 0) | df["OS_Event"].isna(), ["OS_Time_Months", "OS_Event"]] = np.nan
        df["Stage_Raw"] = df["GDC_Stage"]
        df["Stage4"] = df["GDC_Stage"].apply(clean_stage_strict)
        df["Age"] = pd.to_numeric(df.get("AGE"), errors="coerce").fillna(pd.to_numeric(df["GDC_Age"], errors="coerce"))
        df["Sex"] = df.get("SEX", df["GDC_Sex"]).astype(str).str.upper().str.strip()
    else:
        df["OS_Time_Months"] = pd.to_numeric(df.get("OS_MONTHS"), errors="coerce")
        df["OS_Event"] = df.get("OS_STATUS", pd.Series(index=df.index, dtype=object)).astype(str).str.startswith("1").astype(float)
        df.loc[df["OS_Time_Months"].isna() | (df["OS_Time_Months"] <= 0), ["OS_Time_Months", "OS_Event"]] = np.nan
        st_col = "STAGE" if "STAGE" in df.columns else "TUMOR_STAGE"
        df["Stage_Raw"] = df[st_col]
        df["Stage4"] = df[st_col].apply(clean_stage_strict)
        df["Age"] = pd.to_numeric(df.get("AGE"), errors="coerce")
        df["Sex"] = df.get("SEX", pd.Series(index=df.index, dtype=object)).astype(str).str.upper().str.strip()
    df.loc[~df["Sex"].isin(["MALE", "FEMALE"]), "Sex"] = np.nan
    keep = ["Cohort", "patientId", "sampleId", "Sequenced", "CPTAC2020_Overlap", "FDS", "FVS", "NRF2_5", "MHC2",
            "K2_Ecotype", "K2_Margin", "K3_Ecotype", "OS_Time_Months", "OS_Event", "Stage_Raw", "Stage4", "Age", "Sex",
            "MUT_KEAP1", "MUT_NFE2L2", "MUT_SMARCA4", "MUT_STK11", "MUT_CUL3", "MUT_KRAS", "MUT_EGFR", "MUT_TP53"]
    all_rows.append(df[keep])

master = pd.concat(all_rows, ignore_index=True)
master.to_csv(os.path.join(OUT, "V51_Ext3_Primary_LUAD_Master.csv"), index=False)
pd.DataFrame(cov_rows).to_csv(os.path.join(OUT, "V51_Ext3_Coverage.csv"), index=False)

# Verify Stage IA2/IA3 all map to Stage I!
ia_chk = master[master["Stage_Raw"].astype(str).str.contains("IA2|IA3", case=False, na=False)]
print(f"IA2/IA3 stage check: n={len(ia_chk)}, mapped_to={ia_chk['Stage4'].value_counts().to_dict()}")
seq_m = master[master["Sequenced"] == 1]
print(f"Total same-sample primary RNA+WXS: {len(seq_m)} | Non-overlapping: {(seq_m['CPTAC2020_Overlap']==0).sum()}")
for coh, sub in seq_m.groupby("Cohort"):
    os_ok = sub[sub["OS_Time_Months"].notna()]
    wt = os_ok[os_ok["MUT_KEAP1"] == 0]
    print(f"  {coh:17s} | Prim RNA+WXS={len(sub):3d} (nonOv={(sub['CPTAC2020_Overlap']==0).sum():3d}) | OS={len(os_ok):3d} (ev={int(os_ok['OS_Event'].sum()):2d}) | WT_OS={len(wt):3d} (ev={int(wt['OS_Event'].sum()):2d})")
