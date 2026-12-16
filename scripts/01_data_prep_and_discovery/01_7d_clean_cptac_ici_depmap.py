"""Phase 1.7d: Clean CPTAC-LUAD, 5 NSCLC ICI cohorts, and DepMap/CTRPv2/GDSC2/PRISM LUAD tables."""
import gzip, os, re
import numpy as np
import pandas as pd

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
OLD_BULK = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\data\bulk"
OUT = os.path.join(ROOT, "results", "cleaned")
for sub in ["cptac", "ici", "depmap"]:
    os.makedirs(os.path.join(OUT, sub), exist_ok=True)

core60 = set(pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))["Gene"])
pm = pd.read_csv(os.path.join(OLD_BULK, "gencode.v36.annotation.gtf.gene.probemap"), sep="\t")
ens_novers = {k.split(".")[0]: v for k, v in zip(pm["id"], pm["gene"])}

def parse_geo_meta_only(gz_path):
    sids, titles, kv = [], [], {}
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            ln = ln.rstrip("\r\n")
            if ln.startswith("!series_matrix_table_begin"): break
            if ln.startswith("!Sample_geo_accession"):
                sids = [x.strip('"') for x in ln.split("\t")[1:]]; kv = {s: {} for s in sids}
            elif ln.startswith("!Sample_title"):
                titles = [x.strip('"') for x in ln.split("\t")[1:]]
            elif ln.startswith("!Sample_characteristics_ch1"):
                for sid, val in zip(sids, [x.strip('"') for x in ln.split("\t")[1:]]):
                    if ":" in val:
                        k, v = [p.strip() for p in val.split(":", 1)]
                        kv[sid][k] = f"{kv[sid][k]}; {v}" if k in kv[sid] else v
    df = pd.DataFrame.from_dict(kv, orient="index").reindex(sids)
    if len(titles) == len(sids): df.insert(0, "title", titles)
    return df

# 1. CPTAC-LUAD (Cell 2020)
print("=== 1. Cleaning CPTAC-LUAD ===")
cp_dir = os.path.join(ROOT, "data", "cptac")
cp_prot = pd.read_csv(os.path.join(cp_dir, "cptac_luad_2020_protein_log2ratio.csv.gz"), index_col=0)
cp_mrna = pd.read_csv(os.path.join(cp_dir, "cptac_luad_2020_mrna_log2rpkm.csv.gz"), index_col=0)
cp_p = pd.read_csv(os.path.join(cp_dir, "cptac_luad_2020_clinical_patient.csv"))
cp_s = pd.read_csv(os.path.join(cp_dir, "cptac_luad_2020_clinical_sample.csv"))
cp_clin = cp_s.merge(cp_p, on="patientId", how="left")
common_cp = [c for c in cp_clin["sampleId"] if c in cp_prot.columns and c in cp_mrna.columns]
cp_clin = cp_clin[cp_clin["sampleId"].isin(common_cp)].reset_index(drop=True)
cp_clin.to_csv(os.path.join(OUT, "cptac", "CPTAC_LUAD_clinical.csv"), index=False)
cp_prot[common_cp].round(5).to_csv(os.path.join(OUT, "cptac", "CPTAC_LUAD_protein_log2ratio.csv.gz"), compression="gzip")
cp_mrna[common_cp].round(5).to_csv(os.path.join(OUT, "cptac", "CPTAC_LUAD_mrna_log2rpkm.csv.gz"), compression="gzip")
print(f"  CPTAC-LUAD: n={len(common_cp)} | Prot={cp_prot.shape[0]} (Core60={len(core60 & set(cp_prot.index))}/60) | mRNA={cp_mrna.shape[0]} (Core60={len(core60 & set(cp_mrna.index))}/60)")

# 2. Five Real NSCLC Anti-PD-1/PD-L1 ICI Cohorts
print("=== 2. Cleaning 5 NSCLC ICI Cohorts ===")
ici_dir = os.path.join(ROOT, "data", "ici")
ici_out = os.path.join(OUT, "ici")

# 2a. GSE161537 (NivoBio, n=82, 55 pure LUAD)
m161 = parse_geo_meta_only(os.path.join(ici_dir, "GSE161537_series_matrix.txt.gz"))
e161 = pd.read_csv(os.path.join(ici_dir, "GSE161537_nivobio_log2cpm.csv.gz"), sep=";", decimal=",", index_col=0)
e161.columns = [str(c).strip() for c in e161.columns]
m161["sample_id"] = m161["patient id"].astype(str).str.strip()
keep161 = [s for s in m161["sample_id"] if s in e161.columns]
m161 = m161[m161["sample_id"].isin(keep161)].copy()
rec161 = m161["best response on immunotherapy (recist)"].astype(str).str.upper().str.strip()
m161["Responder"] = rec161.map({"CR": 1, "PR": 1, "SD": 0, "PD": 0})
m161["DCB"] = rec161.map({"CR": 1, "PR": 1, "SD": 1, "PD": 0})
m161["OS"] = pd.to_numeric(m161["os (event)"], errors="coerce")
m161["OS.time"] = pd.to_numeric(m161["os (month)"], errors="coerce") * 30.4375
m161["PFS.time"] = pd.to_numeric(m161["pfs (month)"], errors="coerce") * 30.4375
m161["is_LUAD"] = (m161["histology"].astype(str).str.upper() == "AD").astype(int)
m161.to_csv(os.path.join(ici_out, "GSE161537_meta.csv"), index=False)
e161[keep161].round(5).to_csv(os.path.join(ici_out, "GSE161537_log2cpm.csv.gz"), compression="gzip")
print(f"  GSE161537: n={len(keep161)} (LUAD={int(m161['is_LUAD'].sum())}, R={int((m161['Responder']==1).sum())}), genes={e161.shape[0]}, Core60={len(core60 & set(e161.index))}/60")

# 2b. GSE190265 (France3, n=43, PFS)
m190 = pd.read_csv(os.path.join(ici_dir, "GSE190265_samples_info_France3.csv.gz"), sep=";", decimal=",")
m190["sample_id"] = m190["sample"].astype(str).str.strip()
m190["PFS"] = pd.to_numeric(m190["evtPFS"], errors="coerce")
m190["PFS.time"] = pd.to_numeric(m190["time_PFS"], errors="coerce") * 30.4375
e190 = pd.read_csv(os.path.join(ici_dir, "GSE190265_TPM_France3.csv.gz"), sep=";", decimal=",", index_col=0).T
e190.columns = [str(c).strip() for c in e190.columns]
e190 = np.log2(e190.apply(pd.to_numeric, errors="coerce").clip(lower=0.0) + 1.0)
keep190 = [s for s in m190["sample_id"] if s in e190.columns]
m190[m190["sample_id"].isin(keep190)].to_csv(os.path.join(ici_out, "GSE190265_meta.csv"), index=False)
e190[keep190].round(5).to_csv(os.path.join(ici_out, "GSE190265_log2TPM.csv.gz"), compression="gzip")
print(f"  GSE190265: n={len(keep190)} (PFS_ev={int((m190['PFS']==1).sum())}), genes={e190.shape[0]}, Core60={len(core60 & set(e190.index))}/60")

# 2c. GSE135222 (n=27, PFS)
m135 = parse_geo_meta_only(os.path.join(ici_dir, "GSE135222_series_matrix.txt.gz"))
m135["sample_id"] = m135["title"].astype(str).str.replace(" ", "", regex=False).str.strip()
m135["PFS"] = pd.to_numeric(m135["progression-free survival (pfs)"], errors="coerce")
m135["PFS.time"] = pd.to_numeric(m135["pfs.time"], errors="coerce")
e135 = pd.read_csv(os.path.join(ici_dir, "GSE135222_exp.tsv.gz"), sep="\t", index_col=0)
e135["gene"] = [ens_novers.get(str(i).split(".")[0], np.nan) for i in e135.index]
e135 = e135.dropna(subset=["gene"]).groupby("gene", sort=True).mean()
e135 = np.log2(e135.clip(lower=0.0) + 1.0)
keep135 = [s for s in m135["sample_id"] if s in e135.columns]
m135[m135["sample_id"].isin(keep135)].to_csv(os.path.join(ici_out, "GSE135222_meta.csv"), index=False)
e135[keep135].round(5).to_csv(os.path.join(ici_out, "GSE135222_log2TPM.csv.gz"), compression="gzip")
print(f"  GSE135222: n={len(keep135)} (PFS_ev={int((m135['PFS']==1).sum())}), genes={e135.shape[0]}, Core60={len(core60 & set(e135.index))}/60")

# 2d. GSE207422 (n=24 pre-treatment bulk RNA-seq, MPR/RECIST)
m207 = pd.read_excel(os.path.join(ici_dir, "GSE207422_bulk_metadata.xlsx"))
m207["sample_id"] = m207["Sample"].astype(str).str.strip()
e207 = pd.read_csv(os.path.join(ici_dir, "GSE207422_bulk_log2TPM.txt.gz"), sep="\t", index_col=0)
e207 = e207.groupby(level=0, sort=True).mean()
keep207 = [s for s in m207["sample_id"] if s in e207.columns]
m207 = m207[m207["sample_id"].isin(keep207)].copy()
m207["Responder_MPR"] = m207["Pathologic Response"].astype(str).str.upper().str.strip().str.startswith("MPR").astype(int)
m207["Responder_RECIST"] = m207["RECIST"].astype(str).str.upper().str.strip().isin(["CR", "PR"]).astype(int)
m207.to_csv(os.path.join(ici_out, "GSE207422_meta.csv"), index=False)
e207[keep207].round(5).to_csv(os.path.join(ici_out, "GSE207422_log2TPM.csv.gz"), compression="gzip")
print(f"  GSE207422: n={len(keep207)} (MPR={int(m207['Responder_MPR'].sum())}, PR/CR={int(m207['Responder_RECIST'].sum())}), genes={e207.shape[0]}, Core60={len(core60 & set(e207.index))}/60")

# 2e. GSE126044 (n=16, R vs NR, raw counts -> log2(CPM+1))
m126 = parse_geo_meta_only(os.path.join(ici_dir, "GSE126044_series_matrix.txt.gz"))
m126["sample_id"] = m126["title"].astype(str).str.replace("RNA-seq_", "", regex=False).str.strip()
m126["Responder"] = m126["patient response"].astype(str).str.lower().map({"responder": 1, "non-responder": 0})
e126 = pd.read_csv(os.path.join(ici_dir, "GSE126044_counts.txt.gz"), sep="\t", index_col=0)
e126 = e126.groupby(level=0, sort=True).sum()
cpm126 = e126.div(e126.sum(axis=0), axis=1) * 1e6
e126_log2 = np.log2(cpm126 + 1.0)
keep126 = [s for s in m126["sample_id"] if s in e126_log2.columns]
m126[m126["sample_id"].isin(keep126)].to_csv(os.path.join(ici_out, "GSE126044_meta.csv"), index=False)
e126_log2[keep126].round(5).to_csv(os.path.join(ici_out, "GSE126044_log2CPM.csv.gz"), compression="gzip")
print(f"  GSE126044: n={len(keep126)} (R={int((m126['Responder']==1).sum())}), genes={e126_log2.shape[0]}, Core60={len(core60 & set(e126_log2.index))}/60")

# 3. DepMap 24Q4 + CTRPv2 + GDSC2 + PRISM 19Q4 LUAD Aligned Tables
print("=== 3. Cleaning DepMap + CTRPv2 + GDSC2 + PRISM (LUAD) ===")
dm_dir = os.path.join(ROOT, "data", "depmap")
dm_out = os.path.join(OUT, "depmap")
models = pd.read_csv(os.path.join(dm_dir, "DepMap_24Q4_LUAD_models.csv"))
expr = pd.read_csv(os.path.join(dm_dir, "DepMap_24Q4_LUAD_Expression_TPMLogp1.csv"), index_col=0)
crispr = pd.read_csv(os.path.join(dm_dir, "DepMap_24Q4_LUAD_CRISPRGeneEffect.csv"), index_col=0)
mhot = pd.read_csv(os.path.join(dm_dir, "DepMap_24Q4_LUAD_MutHotspot.csv"), index_col=0)
mdam = pd.read_csv(os.path.join(dm_dir, "DepMap_24Q4_LUAD_MutDamaging.csv"), index_col=0)
for df in (expr, crispr, mhot, mdam):
    df.columns = [c.split(" (")[0].strip() for c in df.columns]

# Build clean ModelID lookup maps
rrid2ach = {str(r["RRID"]).strip().upper(): r["ModelID"] for _, r in models.iterrows() if pd.notna(r.get("RRID"))}
cosmic2ach = {str(int(float(r["COSMICID"]))): r["ModelID"] for _, r in models.iterrows() if pd.notna(r.get("COSMICID"))}
expr_ids = set(expr.index)

# Driver mutation summary per LUAD cell line
mut_df = pd.DataFrame(index=expr.index)
for g in ["KEAP1", "NFE2L2", "STK11", "KRAS", "TP53", "EGFR", "SMARCA4", "RBM10"]:
    h = mhot[g].reindex(expr.index).fillna(0) if g in mhot.columns else 0
    d = mdam[g].reindex(expr.index).fillna(0) if g in mdam.columns else 0
    mut_df[f"MUT_{g}"] = ((h > 0) | (d > 0)).astype(int)
meta_dm = models[models["ModelID"].isin(expr_ids)][["ModelID", "CellLineName", "StrippedCellLineName", "RRID", "COSMICID", "Sex", "Age", "PrimaryOrMetastasis"]].merge(
    mut_df.reset_index().rename(columns={"index": "ModelID"}), on="ModelID", how="left")

# CTRPv2 (RRID -> ModelID)
ctrp = pd.read_csv(os.path.join(dm_dir, "extracted_res", "CTRP2_Res.csv"), index_col=0)
ctrp["ModelID"] = [rrid2ach.get(str(i).strip().upper()) for i in ctrp.index]
ctrp_luad = ctrp.dropna(subset=["ModelID"]).set_index("ModelID")
ctrp_luad = ctrp_luad[~ctrp_luad.index.duplicated(keep="first")].loc[lambda d: d.index.isin(expr_ids)]

# GDSC2 (COSMIC_xxx -> ModelID)
gdsc2 = pd.read_csv(os.path.join(dm_dir, "extracted_res", "GDSC2_Res.csv"), index_col=0)
gdsc2["ModelID"] = [cosmic2ach.get(re.sub(r"^COSMIC_", "", str(i).strip())) for i in gdsc2.index]
gdsc2_luad = gdsc2.dropna(subset=["ModelID"]).set_index("ModelID")
gdsc2_luad = gdsc2_luad[~gdsc2_luad.index.duplicated(keep="first")].loc[lambda d: d.index.isin(expr_ids)]

# PRISM Primary & Secondary (ModelID direct)
pp = pd.read_csv(os.path.join(dm_dir, "PRISM_19Q4_primary_lfc.csv"), index_col=0)
pp_luad = pp.loc[pp.index.isin(expr_ids)]
ps = pd.read_csv(os.path.join(dm_dir, "PRISM_19Q4_secondary_dose_response.csv"),
                 usecols=["depmap_id", "broad_id", "name", "auc", "ic50", "moa", "target", "phase"])
ps_luad = ps[ps["depmap_id"].isin(expr_ids)].copy()
ps_auc = ps_luad.pivot_table(index="depmap_id", columns="name", values="auc", aggfunc="median")

meta_dm.to_csv(os.path.join(dm_out, "DepMap_LUAD_meta_mut.csv"), index=False)
expr.T.round(5).to_csv(os.path.join(dm_out, "DepMap_LUAD_expr_genesXcells.csv.gz"), compression="gzip")
crispr.loc[crispr.index.isin(expr_ids)].T.round(5).to_csv(os.path.join(dm_out, "DepMap_LUAD_CRISPR_genesXcells.csv.gz"), compression="gzip")
ctrp_luad.round(5).to_csv(os.path.join(dm_out, "CTRPv2_LUAD_AUC.csv.gz"), compression="gzip")
gdsc2_luad.round(5).to_csv(os.path.join(dm_out, "GDSC2_LUAD_lnIC50.csv.gz"), compression="gzip")
pp_luad.round(5).to_csv(os.path.join(dm_out, "PRISM19Q4_Primary_LUAD_LFC.csv.gz"), compression="gzip")
ps_auc.round(5).to_csv(os.path.join(dm_out, "PRISM19Q4_Secondary_LUAD_AUC.csv.gz"), compression="gzip")
print(f"  DepMap LUAD cleaned: Expr={expr.shape[0]}, CRISPR={len(set(crispr.index)&expr_ids)}, CTRPv2={ctrp_luad.shape}, GDSC2={gdsc2_luad.shape}, PRISM1={pp_luad.shape}, PRISM2={ps_auc.shape}")
