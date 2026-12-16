"""
Phase 1.4: Curate authoritative, LUAD-ready Dual-Axis Ferroptosis Gene Modules
directly from KEGG hsa04216, MSigDB WP_FERROPTOSIS, and FerrDb V2 + 2024 Update
(strictly human-validated protein-coding genes; zero copied gene lists from other papers).
"""

from pathlib import Path
import pandas as pd

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
GS_DIR = ROOT / "data" / "gene_sets"
CPTAC_DIR = ROOT / "data" / "cptac"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

# 1. Load protein-coding gene catalog (from cBioPortal HGNC catalog)
pcg_df = pd.read_csv(CPTAC_DIR / "cbioportal_protein_coding_genes.csv")
pcg_set = set(pcg_df["hugoGeneSymbol"].astype(str).str.strip())
print(f"Loaded official protein-coding gene set: {len(pcg_set)} symbols")

# 2. Load KEGG hsa04216 and WP_FERROPTOSIS
kegg_set = set(pd.read_csv(GS_DIR / "kegg_hsa04216_genes.csv")["symbol"].astype(str).str.strip())
wp_set = set(pd.read_csv(GS_DIR / "wp_ferroptosis_genes.csv")["symbol"].astype(str).str.strip())

# 3. Load FerrDb V2 (upto 2023-12-31) + 2024 update (ext_20240730.xlsx)
ferr_dir = GS_DIR / "ferrdb_extracted" / "ferroptosis_early_preview_upto20231231"
ext_xlsx = GS_DIR / "ferrdb_ext_20240730.xlsx"


def load_ferrdb_role(csv_name: str, sheet_name: str, role_label: str) -> pd.DataFrame:
    df1 = pd.read_csv(ferr_dir / csv_name, encoding="latin1")
    df2 = pd.read_excel(ext_xlsx, sheet_name=sheet_name)
    sym_col1 = "Symbol" if "Symbol" in df1.columns else "Symbol_or_reported_abbr"
    sym_col2 = "Symbol" if "Symbol" in df2.columns else "Symbol_or_reported_abbr"
    df1 = df1.rename(columns={sym_col1: "Symbol"})
    df2 = df2.rename(columns={sym_col2: "Symbol"})
    df = pd.concat([df1, df2], ignore_index=True)
    df["Symbol"] = df["Symbol"].astype(str).str.strip()
    df["Confidence_clean"] = df["Confidence"].astype(str).str.strip().str.lower()
    df["Org_clean"] = df["Exp_organism"].astype(str).str.strip().str.lower()
    # Filter to Human-validated protein-coding entries
    df_val = df[
        df["Confidence_clean"].isin(["validated", "validate"])
        & df["Org_clean"].str.contains("human", na=False)
        & df["Symbol"].isin(pcg_set)
    ].copy()
    df_val["Role"] = role_label
    return df_val[["Symbol", "Role", "Pathway", "Confidence", "Exp_organism", "PMID"]].drop_duplicates(subset=["Symbol", "Role"])


drivers = load_ferrdb_role("driver.csv", "driver", "Driver")
suppressors = load_ferrdb_role("suppressor.csv", "suppressor", "Suppressor")
markers = load_ferrdb_role("marker.csv", "marker", "Marker")

print(f"FerrDb Human-Validated PCGs -> Drivers: {drivers['Symbol'].nunique()}, Suppressors: {suppressors['Symbol'].nunique()}, Markers: {markers['Symbol'].nunique()}")

drv_set = set(drivers["Symbol"])
sup_set = set(suppressors["Symbol"])
mrk_set = set(markers["Symbol"])

# Build unified Tier-2 Validated Human Ferroptosis Protein-Coding Universe
all_syms = sorted((drv_set | sup_set | mrk_set | (kegg_set & pcg_set) | (wp_set & pcg_set)))
univ_rows = []
for s in all_syms:
    in_d = s in drv_set
    in_s = s in sup_set
    in_m = s in mrk_set
    in_k = s in kegg_set
    in_w = s in wp_set
    if in_d and in_s:
        role = "Dual"
    elif in_s:
        role = "Suppressor"
    elif in_d:
        role = "Driver"
    elif in_m:
        role = "Marker"
    else:
        role = "Pathway_Core"
    univ_rows.append({
        "Gene": s,
        "FerrDb_Role": role,
        "In_FerrDb_Driver": in_d,
        "In_FerrDb_Suppressor": in_s,
        "In_FerrDb_Marker": in_m,
        "In_KEGG_hsa04216": in_k,
        "In_WP_FERROPTOSIS": in_w,
    })
univ_df = pd.DataFrame(univ_rows)
univ_df.to_csv(GS_DIR / "Ferroptosis_HumanValidated_Universe.csv", index=False)
print(f"Saved Tier-2 Validated Human Ferroptosis Universe: {len(univ_df)} protein-coding genes")
print("  Role breakdown:", univ_df["FerrDb_Role"].value_counts().to_dict())

# 4. Define Tier-1 Core Canonical Dual-Axis Modules (strictly non-overlapping, biochemically grounded)
# Every gene verified in pcg_set and cross-referenced against KEGG/WP/FerrDb
CORE_DEFENSE = [
    # Branch 1: System Xc- / Cysteine / GSH / GPX4
    ("SLC7A11", "Defense", "SystemXc_GSH_GPX4", "Cystine/glutamate antiporter catalytic subunit (xCT)"),
    ("SLC3A2",  "Defense", "SystemXc_GSH_GPX4", "System Xc- heavy chain chaperone (4F2hc)"),
    ("GCLC",    "Defense", "SystemXc_GSH_GPX4", "Glutamate-cysteine ligase catalytic subunit (rate-limiting GSH synthesis)"),
    ("GCLM",    "Defense", "SystemXc_GSH_GPX4", "Glutamate-cysteine ligase modifier subunit"),
    ("GSS",     "Defense", "SystemXc_GSH_GPX4", "Glutathione synthetase"),
    ("GPX4",    "Defense", "SystemXc_GSH_GPX4", "Phospholipid hydroperoxide glutathione peroxidase"),
    ("GSR",     "Defense", "SystemXc_GSH_GPX4", "Glutathione-disulfide reductase (NADPH-dependent GSH recycling)"),
    ("CBS",     "Defense", "SystemXc_GSH_GPX4", "Cystathionine beta-synthase (transsulfuration cysteine supply)"),
    ("CTH",     "Defense", "SystemXc_GSH_GPX4", "Cystathionine gamma-lyase (transsulfuration cysteine supply)"),
    # Branch 2: FSP1-CoQ10 / Mevalonate & GCH1-BH4 / DHODH
    ("AIFM2",   "Defense", "FSP1_CoQ10_BH4",    "Ferroptosis suppressor protein 1 (FSP1; NAD(P)H-CoQ10 oxidoreductase)"),
    ("COQ2",    "Defense", "FSP1_CoQ10_BH4",    "Coenzyme Q2 polyprenyltransferase (CoQ10 biosynthesis)"),
    ("GCH1",    "Defense", "FSP1_CoQ10_BH4",    "GTP cyclohydrolase 1 (rate-limiting BH4 radical-trapping antioxidant)"),
    ("DHFR",    "Defense", "FSP1_CoQ10_BH4",    "Dihydrofolate reductase (BH4 regeneration)"),
    ("DHODH",   "Defense", "FSP1_CoQ10_BH4",    "Mitochondrial dihydroorotate dehydrogenase (CoQH2 defense)"),
    ("HMGCR",   "Defense", "FSP1_CoQ10_BH4",    "HMG-CoA reductase (mevalonate supply for CoQ10 & Sec-tRNA)"),
    # Branch 3: NRF2 Redox / Aldehyde Detoxification & NADPH Supply
    ("NFE2L2",  "Defense", "NRF2_Redox_Detox",  "Master antioxidant transcription factor (NRF2)"),
    ("TXNRD1",  "Defense", "NRF2_Redox_Detox",  "Thioredoxin reductase 1 (NRF2-driven cystine/redox backup)"),
    ("NQO1",    "Defense", "NRF2_Redox_Detox",  "NAD(P)H quinone dehydrogenase 1 (NRF2 canonical effector)"),
    ("AKR1C1",  "Defense", "NRF2_Redox_Detox",  "Aldo-keto reductase 1C1 (detoxifies lipid peroxidation aldehydes)"),
    ("AKR1C2",  "Defense", "NRF2_Redox_Detox",  "Aldo-keto reductase 1C2 (lipid aldehyde detoxification)"),
    ("AKR1C3",  "Defense", "NRF2_Redox_Detox",  "Aldo-keto reductase 1C3 (lipid aldehyde detoxification)"),
    ("G6PD",    "Defense", "NRF2_Redox_Detox",  "Glucose-6-phosphate dehydrogenase (PPP NADPH donor for GSH/FSP1)"),
    ("PGD",     "Defense", "NRF2_Redox_Detox",  "6-phosphogluconate dehydrogenase (PPP NADPH donor)"),
    # Branch 4: Iron Sequestration & MUFA Membrane Shielding
    ("FTH1",    "Defense", "IronSeq_MUFA_Shield", "Ferritin heavy chain (sequesters redox-active Fe2+)"),
    ("FTL",     "Defense", "IronSeq_MUFA_Shield", "Ferritin light chain (iron storage)"),
    ("SLC40A1", "Defense", "IronSeq_MUFA_Shield", "Ferroportin (cellular iron exporter)"),
    ("CISD1",   "Defense", "IronSeq_MUFA_Shield", "MitoNEET (limits mitochondrial iron overload)"),
    ("ACSL3",   "Defense", "IronSeq_MUFA_Shield", "MUFA-CoA incorporation into phospholipids (anti-ferroptotic)"),
    ("SCD",     "Defense", "IronSeq_MUFA_Shield", "Stearoyl-CoA desaturase (synthesizes protective MUFAs)"),
    ("HSPB1",   "Defense", "IronSeq_MUFA_Shield", "Heat shock protein beta-1 (reduces iron-mediated ROS)"),
]

CORE_VULNERABILITY = [
    # Branch 1: PUFA-Phospholipid Remodeling & Lipid Peroxidation
    ("ACSL4",   "Vulnerability", "PUFA_Peroxidation", "Incorporates AA/AdA PUFAs into membrane phospholipids (key sensitizer)"),
    ("LPCAT3",  "Vulnerability", "PUFA_Peroxidation", "Esterifies PUFA-CoA into phosphatidylethanolamine (PE-PUFA)"),
    ("ALOX15",  "Vulnerability", "PUFA_Peroxidation", "15-lipoxygenase (catalyzes PE-PUFA peroxidation)"),
    ("ALOX12",  "Vulnerability", "PUFA_Peroxidation", "12-lipoxygenase (p53-axis lipid peroxidation)"),
    ("ALOX5",   "Vulnerability", "PUFA_Peroxidation", "5-lipoxygenase (pro-ferroptotic lipid peroxidation)"),
    ("POR",     "Vulnerability", "PUFA_Peroxidation", "Cytochrome P450 oxidoreductase (enzymatic lipid peroxidation)"),
    ("CYB5R1",  "Vulnerability", "PUFA_Peroxidation", "NADH-cytochrome b5 reductase 1 (H2O2-driven lipid peroxidation)"),
    ("PEBP1",   "Vulnerability", "PUFA_Peroxidation", "RKIP (complexes with ALOX15 to generate hydroperoxy-PE)"),
    ("SAT1",    "Vulnerability", "PUFA_Peroxidation", "Spermidine/spermine N1-acetyltransferase 1 (induces ALOX15)"),
    ("NOX1",    "Vulnerability", "PUFA_Peroxidation", "NADPH oxidase 1 (ROS generator driving lipid peroxidation)"),
    ("NOX4",    "Vulnerability", "PUFA_Peroxidation", "NADPH oxidase 4 (ROS generator sensitizing to ferroptosis)"),
    ("CYBB",    "Vulnerability", "PUFA_Peroxidation", "NOX2 catalytic subunit (superoxide generation)"),
    # Branch 2: Labile Iron Import & Ferritinophagy
    ("TFRC",    "Vulnerability", "Iron_Ferritinophagy", "Transferrin receptor (primary Fe3+ importer)"),
    ("NCOA4",   "Vulnerability", "Iron_Ferritinophagy", "Selective cargo receptor for ferritinophagy (releases Fe2+)"),
    ("STEAP3",  "Vulnerability", "Iron_Ferritinophagy", "Endosomal ferrireductase (Fe3+ -> Fe2+)"),
    ("SLC11A2", "Vulnerability", "Iron_Ferritinophagy", "DMT1 (transports Fe2+ into cytosolic labile iron pool)"),
    ("SLC39A14","Vulnerability", "Iron_Ferritinophagy", "ZIP14 non-transferrin-bound iron importer"),
    ("IREB2",   "Vulnerability", "Iron_Ferritinophagy", "IRP2 master regulator increasing iron uptake"),
    ("ATG5",    "Vulnerability", "Iron_Ferritinophagy", "Autophagy core effector required for ferritinophagy"),
    ("ATG7",    "Vulnerability", "Iron_Ferritinophagy", "Autophagy E1-like enzyme required for ferritinophagy"),
    # Branch 3: Glutaminolysis / Pro-Ferroptotic Metabolic & Transcriptional Sensitizers
    ("SLC1A5",  "Vulnerability", "Glutaminolysis_Sensitizer", "ASCT2 glutamine importer fueling TCA-ROS ferroptosis"),
    ("SLC38A1", "Vulnerability", "Glutaminolysis_Sensitizer", "SNAT1 glutamine transporter"),
    ("GLS2",    "Vulnerability", "Glutaminolysis_Sensitizer", "Mitochondrial glutaminase 2 (p53-induced pro-ferroptotic)"),
    ("GOT1",    "Vulnerability", "Glutaminolysis_Sensitizer", "Glutamic-oxaloacetic transaminase 1 (alpha-KG supply)"),
    ("VDAC2",   "Vulnerability", "Glutaminolysis_Sensitizer", "Mitochondrial channel target of erastin"),
    ("VDAC3",   "Vulnerability", "Glutaminolysis_Sensitizer", "Mitochondrial channel target of erastin"),
    ("DPP4",    "Vulnerability", "Glutaminolysis_Sensitizer", "Binds NOX1 to amplify plasma membrane lipid peroxidation"),
    ("KEAP1",   "Vulnerability", "Glutaminolysis_Sensitizer", "Cul3-E3 adaptor degrading NRF2 (loss confers ferroptosis resistance)"),
    ("BACH1",   "Vulnerability", "Glutaminolysis_Sensitizer", "Transcriptional repressor of GSH synthesis & iron storage"),
    ("TP53",    "Vulnerability", "Glutaminolysis_Sensitizer", "Represses SLC7A11 and induces SAT1/GLS2"),
]

core_rows = []
for sym, axis, branch, desc in CORE_DEFENSE + CORE_VULNERABILITY:
    assert sym in pcg_set, f"{sym} not in protein-coding set!"
    core_rows.append({
        "Gene": sym,
        "Axis": axis,
        "Branch": branch,
        "Function": desc,
        "In_KEGG_hsa04216": sym in kegg_set,
        "In_WP_FERROPTOSIS": sym in wp_set,
        "In_FerrDb_Driver": sym in drv_set,
        "In_FerrDb_Suppressor": sym in sup_set,
    })

core_df = pd.DataFrame(core_rows)
assert core_df["Gene"].nunique() == len(core_df), "Duplicate gene in core dual-axis list!"
core_df.to_csv(GS_DIR / "Ferroptosis_Core_DualAxis_60genes.csv", index=False)

print(f"\nSaved Tier-1 Core Dual-Axis Module: {len(core_df)} genes "
      f"(Defense={sum(core_df['Axis']=='Defense')}, Vulnerability={sum(core_df['Axis']=='Vulnerability')})")
print("  Database backing of the 60 core genes:")
backed = core_df["In_KEGG_hsa04216"] | core_df["In_WP_FERROPTOSIS"] | core_df["In_FerrDb_Driver"] | core_df["In_FerrDb_Suppressor"]
print(f"    Backed by >=1 authoritative DB (KEGG/WP/FerrDb): {backed.sum()} / {len(core_df)}")
if (~backed).any():
    print("    Not yet in KEGG/WP/FerrDb-HumanValidated:", core_df.loc[~backed, "Gene"].tolist())
print(core_df.groupby(["Axis", "Branch"]).size())
