"""Phase 1.7c: Clean all 5 external GEO bulk LUAD cohorts (GSE72094, GSE68465, GSE31210, GSE50081, GSE30219)."""
import gzip, os, re
import numpy as np
import pandas as pd

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
OLD_BULK = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\data\bulk"
NEW_BULK = os.path.join(ROOT, "data", "bulk")
OUT = os.path.join(ROOT, "results", "cleaned", "bulk_geo")
os.makedirs(OUT, exist_ok=True)

core60 = set(pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))["Gene"])
ALIAS = {"PTRF": "CAVIN1", "AMID": "AIFM2", "MBOAT5": "LPCAT3", "FPN1": "SLC40A1",
         "TRXR1": "TXNRD1", "NRF2": "NFE2L2", "RKIP": "PEBP1", "TFR1": "TFRC", "C10orf65": "AIFM2"}

def simplify_stage(v):
    if pd.isna(v): return np.nan
    s = str(v).strip().upper().replace("STAGE ", "")
    for pat, lbl in [("IV", "Stage IV"), ("4", "Stage IV"), ("III", "Stage III"), ("3", "Stage III"),
                     ("II", "Stage II"), ("2", "Stage II"), ("I", "Stage I"), ("1", "Stage I")]:
        if s.startswith(pat): return lbl
    return np.nan

def parse_geo_matrix(gz_path):
    sids, meta_lists, kv, cols, rows, in_tbl = [], {}, {}, None, [], False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            ln = ln.rstrip("\r\n")
            if ln.startswith("!series_matrix_table_begin"): in_tbl = True; continue
            if ln.startswith("!series_matrix_table_end"): in_tbl = False; continue
            if not in_tbl:
                if ln.startswith("!Sample_geo_accession"):
                    sids = [x.strip('"') for x in ln.split("\t")[1:]]
                    kv = {s: {} for s in sids}
                elif ln.startswith("!Sample_title"):
                    meta_lists["title"] = [x.strip('"') for x in ln.split("\t")[1:]]
                elif ln.startswith("!Sample_source_name_ch1"):
                    meta_lists["source"] = [x.strip('"') for x in ln.split("\t")[1:]]
                elif ln.startswith("!Sample_characteristics_ch1"):
                    for sid, val in zip(sids, [x.strip('"') for x in ln.split("\t")[1:]]):
                        if ":" in val:
                            k, v = [p.strip() for p in val.split(":", 1)]
                            kv[sid][k] = f"{kv[sid][k]}; {v}" if k in kv[sid] else v
            else:
                parts = [x.strip('"') for x in ln.split("\t")]
                if cols is None: cols = parts
                else: rows.append(parts)
    pheno = pd.DataFrame.from_dict(kv, orient="index").reindex(sids)
    for k, v in meta_lists.items():
        if len(v) == len(sids): pheno.insert(0, k, v)
    expr = pd.DataFrame(rows, columns=cols).set_index(cols[0]).apply(pd.to_numeric, errors="coerce")
    return pheno, expr

def load_gpl_map(path, sym_col, is_gz=True):
    rows, cols, in_tbl = [], None, False
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if is_gz else (lambda p: open(p, "r", encoding="utf-8", errors="replace"))
    with opener(path) as f:
        for ln in f:
            ln = ln.rstrip("\r\n")
            if ln == "!platform_table_begin": in_tbl = True; continue
            if ln == "!platform_table_end": break
            if in_tbl:
                parts = ln.split("\t")
                if cols is None: cols = parts
                else: rows.append(parts)
    df = pd.DataFrame(rows, columns=cols)[["ID", sym_col]].copy()
    df[sym_col] = df[sym_col].astype(str).str.strip()
    clean = df[(df[sym_col] != "") & (~df[sym_col].str.contains("///", regex=False))].copy()
    clean[sym_col] = clean[sym_col].replace(ALIAS)
    return clean.set_index("ID")[sym_col].to_dict(), df

def collapse_probes(expr, p2s, gpl_df, sym_col):
    out = expr.copy()
    out["gene"] = out.index.map(p2s)
    gmat = out.dropna(subset=["gene"]).groupby("gene", sort=True).mean()
    # Recover any missing Core 60 gene from /// probes only if strictly unambiguous alias match
    for g in sorted(core60 - set(gmat.index)):
        hits = gpl_df[gpl_df[sym_col].apply(lambda s: g in [ALIAS.get(t.strip(), t.strip()) for t in str(s).split("///")])]
        mids = pd.Index(hits["ID"]).intersection(expr.index)
        if len(mids) > 0:
            gmat.loc[g] = expr.loc[mids].mean(axis=0)
    return gmat

p2s570, gpl570 = load_gpl_map(os.path.join(OLD_BULK, "GPL570.annot.gz"), "Gene symbol", is_gz=True)
p2s150, gpl150 = load_gpl_map(os.path.join(OLD_BULK, "GPL15048_table.txt"), "GeneSymbol", is_gz=False)
p2s96, gpl96 = load_gpl_map(os.path.join(NEW_BULK, "GPL96.annot.gz"), "Gene symbol", is_gz=True)

def save_cohort(name, expr_df, meta_df, extra_norm_df=None):
    keep = list(meta_df["patient_id"])
    e_sub = expr_df[keep]
    c60 = len(core60 & set(e_sub.index))
    miss = sorted(core60 - set(e_sub.index))
    meta_df.to_csv(os.path.join(OUT, f"{name}_clinical_OS.csv"), index=False)
    e_sub.round(5).to_csv(os.path.join(OUT, f"{name}_expr_log2.csv.gz"), compression="gzip")
    if extra_norm_df is not None and extra_norm_df.shape[1] > 0:
        extra_norm_df.round(5).to_csv(os.path.join(OUT, f"{name}_normal_log2.csv.gz"), compression="gzip")
    print(f"  {name:8s}: n={len(keep):3d} (deaths={int((meta_df['OS']==1).sum()):3d}), genes={e_sub.shape[0]:5d}, Core60={c60}/60 (miss={miss}), NAs={int(e_sub.isna().sum().sum())}")

# 1. GSE72094 (GPL15048, already log2)
p72, e72 = parse_geo_matrix(os.path.join(OLD_BULK, "GSE72094_series_matrix.txt.gz"))
g72 = collapse_probes(e72, p2s150, gpl150, "GeneSymbol")
m72 = pd.DataFrame({
    "patient_id": p72.index, "OS": p72["vital_status"].map({"Dead": 1, "Alive": 0}),
    "OS.time": pd.to_numeric(p72["survival_time_in_days"], errors="coerce"),
    "Age": pd.to_numeric(p72["age_at_diagnosis"], errors="coerce"),
    "Gender": p72["gender"].replace({"F": "Female", "M": "Male"}),
    "Stage": p72["Stage"].apply(simplify_stage), "Smoking": p72.get("smoking_status"),
    "MUT_KRAS": p72.get("kras_status"), "MUT_EGFR": p72.get("egfr_status"),
    "MUT_STK11": p72.get("stk11_status"), "MUT_TP53": p72.get("tp53_status"),
})
m72 = m72[(m72["OS"].isin([0, 1])) & (m72["OS.time"] > 0)].reset_index(drop=True)
save_cohort("GSE72094", g72, m72)

# 2. GSE68465 (GPL96, linear -> log2(x+1), exclude Stratagene)
p68, e68 = parse_geo_matrix(os.path.join(NEW_BULK, "GSE68465_series_matrix.txt.gz"))
g68 = collapse_probes(np.log2(e68.clip(lower=0.0) + 1.0), p2s96, gpl96, "Gene symbol")
def tn_to_stage(s):
    if pd.isna(s): return np.nan
    s = str(s).upper()
    if "N2" in s or "T4" in s or ("T3" in s and "N1" in s): return "Stage III"
    if "N1" in s or "T3" in s: return "Stage II"
    if "N0" in s and ("T1" in s or "T2" in s): return "Stage I"
    return np.nan
p68_tum = p68[p68["source"] != "Stratagene"].copy()
m68 = pd.DataFrame({
    "patient_id": p68_tum.index, "OS": p68_tum["vital_status"].map({"Dead": 1, "Alive": 0}),
    "OS.time": pd.to_numeric(p68_tum["months_to_last_contact_or_death"], errors="coerce") * 30.4375,
    "Age": pd.to_numeric(p68_tum["age"], errors="coerce"),
    "Gender": p68_tum["Sex"].astype(str).str.title(),
    "Stage": p68_tum["disease_stage"].apply(tn_to_stage),
    "Center": p68_tum["source"], "Grade": p68_tum["histologic_grade"],
    "Smoking": p68_tum["smoking_history"], "Adj_Chemo": p68_tum["clinical_treatment_adjuvant_chemo"],
})
m68 = m68[(m68["OS"].isin([0, 1])) & (m68["OS.time"] > 0)].reset_index(drop=True)
save_cohort("GSE68465", g68, m68)

# 3. GSE31210 (GPL570, linear MAS5 -> log2(x+1))
p31, e31 = parse_geo_matrix(os.path.join(OLD_BULK, "GSE31210_series_matrix.txt.gz"))
g31 = collapse_probes(np.log2(e31.clip(lower=0.0) + 1.0), p2s570, gpl570, "Gene symbol")
p31_t = p31[p31["tissue"] == "primary lung tumor"]
p31_n = p31[p31["tissue"] == "normal lung"]
m31 = pd.DataFrame({
    "patient_id": p31_t.index, "OS": p31_t["death"].map({"dead": 1, "alive": 0}),
    "OS.time": pd.to_numeric(p31_t["days before death/censor"], errors="coerce"),
    "Age": pd.to_numeric(p31_t["age (years)"], errors="coerce"),
    "Gender": p31_t["gender"].astype(str).str.title(),
    "Stage": p31_t["pathological stage"].apply(simplify_stage),
    "Smoking": p31_t["smoking status"], "Driver_status": p31_t.get("gene alteration status"),
    "exclude_flag": p31_t["exclude for prognosis analysis due to incomplete resection or adjuvant therapy"],
})
m31 = m31[(m31["OS"].isin([0, 1])) & (m31["OS.time"] > 0)].reset_index(drop=True)
save_cohort("GSE31210", g31, m31, g31[list(p31_n.index)])

# 4. GSE50081 (GPL570, already log2, pure adenocarcinoma only)
p50, e50 = parse_geo_matrix(os.path.join(NEW_BULK, "GSE50081_series_matrix.txt.gz"))
g50 = collapse_probes(e50, p2s570, gpl570, "Gene symbol")
p50_ad = p50[p50["histology"].str.lower() == "adenocarcinoma"]
m50 = pd.DataFrame({
    "patient_id": p50_ad.index, "OS": p50_ad["status"].str.lower().map({"dead": 1, "alive": 0}),
    "OS.time": pd.to_numeric(p50_ad["survival time"], errors="coerce") * 365.25,
    "DFS.time": pd.to_numeric(p50_ad["disease-free survival time"], errors="coerce") * 365.25,
    "Age": pd.to_numeric(p50_ad["age"], errors="coerce"),
    "Gender": p50_ad["Sex"].replace({"F": "Female", "M": "Male"}),
    "Stage": p50_ad["Stage"].apply(simplify_stage), "Smoking": p50_ad["smoking"],
})
m50 = m50[(m50["OS"].isin([0, 1])) & (m50["OS.time"] > 0)].reset_index(drop=True)
save_cohort("GSE50081", g50, m50)

# 5. GSE30219 (GPL570, already log2, pure ADC + 14 NTL)
p30, e30 = parse_geo_matrix(os.path.join(NEW_BULK, "GSE30219_series_matrix.txt.gz"))
g30 = collapse_probes(e30, p2s570, gpl570, "Gene symbol")
p30_ad = p30[p30["histology"] == "ADC"]
p30_n = p30[p30["histology"] == "NTL"]
m30 = pd.DataFrame({
    "patient_id": p30_ad.index, "OS": p30_ad["status"].str.upper().map({"DEAD": 1, "ALIVE": 0}),
    "OS.time": pd.to_numeric(p30_ad["follow-up time (months)"], errors="coerce") * 30.4375,
    "DFS.time": pd.to_numeric(p30_ad["disease free survival in months"], errors="coerce") * 30.4375,
    "DFS": pd.to_numeric(p30_ad["relapse (event=1; no event=0)"], errors="coerce"),
    "Age": pd.to_numeric(p30_ad["age at surgery"], errors="coerce"),
    "Gender": p30_ad["gender"].replace({"F": "Female", "M": "Male"}),
    "pT": p30_ad["pt stage"], "pN": p30_ad["pn stage"], "pM": p30_ad["pm stage"],
})
m30 = m30[(m30["OS"].isin([0, 1])) & (m30["OS.time"] > 0)].reset_index(drop=True)
save_cohort("GSE30219", g30, m30, g30[list(p30_n.index)])
print("All 5 external GEO bulk cohorts cleaned!")
