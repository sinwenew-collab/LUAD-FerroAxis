"""Phase 5.1: Full 10-Slice 10x Visium Spatial Deconvolution (scRNA-Anchored NNLS, Zero Overlap), Niche Mapping & Primary vs LN Met."""
import os, json, glob
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
from scipy.optimize import nnls
from scipy.spatial import cKDTree
from scipy import stats
import h5py

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
SC_DIR = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\results\step4_cache\GSE131907_tLung_nLung_10x"
VIS_DIR = os.path.join(ROOT, "data", "spatial", "visium_10slices")
OUT = os.path.join(ROOT, "results", "phase5_spatial")
os.makedirs(OUT, exist_ok=True)

core = pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))
def_genes = core[core["Axis"] == "Defense"]["Gene"].tolist()
vul_genes = core[core["Axis"] == "Vulnerability"]["Gene"].tolist()
branches = {b: grp["Gene"].tolist() for b, grp in core.groupby("Branch", sort=False)}
fdvi_sig = pd.read_csv(os.path.join(ROOT, "results", "phase3_fdvi", "LOCKED_FDVI_Signature_Genes.csv"))
exclude_set = set(core["Gene"]) | set(fdvi_sig["Gene"])

# 1. Build Authoritative scRNA Reference Profile (8 Lineages from GSE131907 tLung, STRICT ZERO overlap with Core60 & FDVI!)
print("Building zero-overlap 8-lineage scRNA reference signature matrix from GSE131907 tLung...")
tl_meta = pd.read_csv(os.path.join(ROOT, "results", "phase4_scrna", "GSE131907_tLung_AllCells_with_TumorGroup.csv"), index_col=0)
keep_c = (tl_meta["Cell_type"] != "Epithelial cells") | (tl_meta["Cell_subtype"].isin(["tS1", "tS2", "tS3"]))
tl_meta = tl_meta[keep_c].copy()
lmap = {"Epithelial cells": "Malignant", "T lymphocytes": "T_Cells", "B lymphocytes": "B_Cells",
        "Myeloid cells": "Myeloid", "Fibroblasts": "CAF_Fibro", "Endothelial cells": "Endothelial",
        "NK cells": "NK_Cells", "MAST cells": "Mast"}
tl_meta["Lineage"] = tl_meta["Cell_type"].map(lmap)

# Curated orthogonal canonical markers (ZERO overlap with Core 60 or FDVI!)
ref_markers_dict = {
    "Malignant":   ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CEACAM6", "MUC1", "TACSTD2", "CLDN4", "CDH1", "NAPSA", "SFTPB", "WFDC2", "ELF3"],
    "T_Cells":     ["CD3D", "CD3E", "CD3G", "CD2", "TRAC", "CD8A", "CD8B", "IL7R", "CCL5", "LCK", "CD247", "GZMA"],
    "B_Cells":     ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "BLK", "MZB1", "JCHAIN", "IGKC", "IGHG1", "IGHM", "TNFRSF17"],
    "Myeloid":     ["LYZ", "CD68", "CD14", "C1QA", "C1QB", "C1QC", "AIF1", "TYROBP", "FCER1G", "CSF1R", "MARCO", "APOE", "SPP1", "HLA-DRA"],
    "CAF_Fibro":   ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP", "ACTA2", "TAGLN", "POSTN", "PDGFRA", "PDGFRB", "FN1", "THY1"],
    "Endothelial": ["PECAM1", "VWF", "CLDN5", "CDH5", "RAMP2", "ENG", "ACKR1", "PLVAP", "FLT1", "KDR"],
    "NK_Cells":    ["GNLY", "NKG7", "KLRD1", "KLRF1", "PRF1", "GZMB", "NCAM1", "XCL1", "XCL2", "FGFBP2"],
    "Mast":        ["TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2", "HPGDS", "GATA2"],
}
marker_genes = sorted({g for gl in ref_markers_dict.values() for g in gl if g not in exclude_set})
print(f"Deconvolution orthogonal marker genes: {len(marker_genes)} (overlap with Core60/FDVI = {len(set(marker_genes) & exclude_set)})")

X_sc = sio.mmread(os.path.join(SC_DIR, "matrix.mtx.gz")).T.tocsr()
sc_genes = pd.read_csv(os.path.join(SC_DIR, "features.tsv.gz"), sep="\t", header=None)[0].astype(str).values
sc_bcs = pd.read_csv(os.path.join(SC_DIR, "barcodes.tsv.gz"), sep="\t", header=None)[0].astype(str).values
bc2i = {b: i for i, b in enumerate(sc_bcs)}; g2i = {g: i for i, g in enumerate(sc_genes)}
mg_in = [g for g in marker_genes if g in g2i]
c_idx = [bc2i[b] for b in tl_meta.index]; g_idx = [g2i[g] for g in mg_in]
lib_sc = np.asarray(X_sc[c_idx, :].sum(axis=1)).ravel()
sub_sc = X_sc[c_idx, :][:, g_idx].toarray().astype(np.float64)
cp10k_sc = sub_sc / np.maximum(lib_sc[:, None], 1.0) * 1e4
lineages = sorted(lmap.values())
ref_sig = pd.DataFrame(index=mg_in, columns=lineages, dtype=float)
for lin in lineages:
    mask = (tl_meta["Lineage"].values == lin)
    ref_sig[lin] = cp10k_sc[mask].mean(axis=0)
ref_sig.to_csv(os.path.join(OUT, "GSE131907_8Lineage_SpatialDeconv_RefMatrix.csv"))

# 2. Helper to load 10x Visium .h5 + spatial tissue positions cleanly across v1/v2 formats
def load_visium_slice(sdir):
    h5p = os.path.join(sdir, "filtered_feature_bc_matrix.h5")
    with h5py.File(h5p, "r") as f:
        m = f["matrix"]
        data = m["data"][:]; indices = m["indices"][:]; indptr = m["indptr"][:]; shape = m["shape"][:]
        genes = np.array([g.decode() if isinstance(g, bytes) else str(g) for g in m["features"]["name"][:]])
        bcs = np.array([b.decode() if isinstance(b, bytes) else str(b) for b in m["barcodes"][:]])
    # shape is (n_genes, n_spots) in 10x CSC -> transpose to (n_spots, n_genes) CSR
    X = sp.csc_matrix((data, indices, indptr), shape=shape).T.tocsr()
    spdir = os.path.join(sdir, "spatial")
    pos_p = os.path.join(spdir, "tissue_positions.csv")
    if os.path.exists(pos_p):
        pos = pd.read_csv(pos_p).set_index("barcode")
    else:
        pos = pd.read_csv(os.path.join(spdir, "tissue_positions_list.csv"), header=None,
                          names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]).set_index("barcode")
    common_b = [b for b in bcs if b in pos.index]
    b_idx = [i for i, b in enumerate(bcs) if b in pos.index]
    X = X[b_idx, :]
    pos = pos.loc[common_b].copy()
    # QC: in_tissue==1 and >= 300 UMI
    umi = np.asarray(X.sum(axis=1)).ravel()
    keep = (pos["in_tissue"].values == 1) & (umi >= 300)
    X = X[keep, :]; pos = pos.loc[keep].copy(); pos["n_counts"] = umi[keep]
    return X, genes, pos

def score_slice_z(X_log, g2i_s, gl):
    gs = [g for g in gl if g in g2i_s]
    sub = X_log[:, [g2i_s[g] for g in gs]]
    mu = sub.mean(axis=0); sd = sub.std(axis=0); sd[sd == 0] = 1.0
    return ((sub - mu) / sd).mean(axis=1)

# Process ALL 10 Visium slices
slice_dirs = sorted(glob.glob(os.path.join(VIS_DIR, "GSM*")))
all_spots_list = []
slice_summary = []

# Pre-collect raw log1p(CP10K) of Core 60 + FDVI across ALL 10 slices so Primary vs LN Met can be compared on ONE unified cross-slice scale!
target_u = sorted(set(core["Gene"]) | set(fdvi_sig["Gene"]) | {"CD8A","CD8B","IFNG","CXCL9","MS4A1","CD79A","HLA-DRA","SPP1","FAP","COL1A1","EPCAM","MKI67"})
panel_chunks = []

for sdir in slice_dirs:
    sid = os.path.basename(sdir)
    is_ln = 1 if ("-LN" in sid or "_LN" in sid) else 0
    tissue_tp = "LN_Metastasis" if is_ln else "Primary_LUAD"
    X, g_arr, pos = load_visium_slice(sdir)
    # Deduplicate gene symbols cleanly (keep first occurrence)
    g2i_s = {}
    for i, g in enumerate(g_arr):
        if g not in g2i_s: g2i_s[g] = i
    lib = np.maximum(np.asarray(X.sum(axis=1)).ravel(), 1.0)
    # 1. scRNA-anchored NNLS deconvolution on linear CP10K of orthogonal markers
    ov_m = [g for g in ref_sig.index if g in g2i_s]
    A = ref_sig.loc[ov_m].values  # n_markers x 8 lineages
    # Normalize each marker row by its max across lineages (DWLS-style equal-weight scaling across markers!)
    w_row = np.maximum(A.max(axis=1, keepdims=True), 1e-3)
    A_sc = A / w_row
    Y_cp10k = X[:, [g2i_s[g] for g in ov_m]].toarray() / lib[:, None] * 1e4
    Y_sc = Y_cp10k / w_row.T
    props = np.zeros((X.shape[0], A.shape[1]), dtype=np.float32)
    for i in range(X.shape[0]):
        coef, _ = nnls(A_sc, Y_sc[i])
        tot = coef.sum()
        props[i] = coef / tot if tot > 0 else 0.0
    prop_df = pd.DataFrame(props, index=pos.index, columns=[f"Prop_{c}" for c in ref_sig.columns])

    # 2. Extract log1p(CP10K) target panel for both within-slice and cross-slice unified scoring
    t_in = [g for g in target_u if g in g2i_s]
    sub_log = np.log1p(X[:, [g2i_s[g] for g in t_in]].toarray().astype(np.float32) / lib[:, None] * 1e4)
    panel_df = pd.DataFrame(sub_log, index=[f"{sid}__{b}" for b in pos.index], columns=t_in)
    panel_chunks.append(panel_df)

    # Within-slice dual-axis & FDVI scores
    g_p = {g: i for i, g in enumerate(t_in)}
    pos["Slice"] = sid; pos["Tissue_Type"] = tissue_tp
    pos["FDS_slice"] = score_slice_z(sub_log, g_p, def_genes)
    pos["FVS_slice"] = score_slice_z(sub_log, g_p, vul_genes)
    pos["Net_slice"] = pos["FDS_slice"] - pos["FVS_slice"]
    fg = fdvi_sig[fdvi_sig["Gene"].isin(g_p)]
    zf = sub_log[:, [g_p[g] for g in fg["Gene"]]]
    sd_f = zf.std(axis=0); sd_f[sd_f == 0] = 1.0
    pos["FDVI_slice"] = ((zf - zf.mean(axis=0)) / sd_f) @ fg["Beta"].values
    pos["B_TLS_sig"] = score_slice_z(sub_log, g_p, ["MS4A1", "CD79A"])
    pos["CD8_IFNG_sig"] = score_slice_z(sub_log, g_p, ["CD8A", "CD8B", "IFNG", "CXCL9"])
    pos["MHC_II_sig"] = score_slice_z(sub_log, g_p, ["HLA-DRA"])
    pos["CAF_ECM_sig"] = score_slice_z(sub_log, g_p, ["FAP", "COL1A1"])

    # 3. Spatial Niche Segmentation via k=6 hexagonal neighbors
    df_s = pd.concat([pos, prop_df], axis=1)
    coords = df_s[["array_row", "array_col"]].values
    tree = cKDTree(coords)
    _, nbrs = tree.query(coords, k=min(7, len(df_s)))
    mal_p = df_s["Prop_Malignant"].values
    mal_q = max(np.quantile(mal_p, 0.55), 0.20)
    is_mal = mal_p >= mal_q
    nbr_mal_frac = np.array([is_mal[nb[1:]].mean() for nb in nbrs])
    imm_p = df_s["Prop_B_Cells"].values + df_s["Prop_T_Cells"].values
    caf_p = df_s["Prop_CAF_Fibro"].values
    niche = np.where(is_mal & (nbr_mal_frac >= 0.75), "Tumor_Core",
            np.where(is_mal, "Invasive_Boundary",
            np.where(imm_p >= np.quantile(imm_p[~is_mal], 0.65) if (~is_mal).sum() > 10 else 0.3, "Immune_TLS_Niche",
            np.where(caf_p >= np.median(caf_p[~is_mal]) if (~is_mal).sum() > 10 else 0.2, "CAF_Stroma", "Mixed_TME"))))
    df_s["Spatial_Niche"] = niche
    df_s.index = [f"{sid}__{b}" for b in pos.index]
    all_spots_list.append(df_s)

    r_mal, _ = stats.spearmanr(df_s["FDS_slice"], df_s["Prop_Malignant"])
    r_b, _ = stats.spearmanr(df_s["FDS_slice"], df_s["Prop_B_Cells"])
    r_t, _ = stats.spearmanr(df_s["FDS_slice"], df_s["Prop_T_Cells"])
    r_caf, _ = stats.spearmanr(df_s["FDS_slice"], df_s["Prop_CAF_Fibro"])
    slice_summary.append({"Slice": sid, "Tissue_Type": tissue_tp, "n_Spots": len(df_s),
                          "r_FDS_Malignant": round(r_mal, 3), "r_FDS_BCells": round(r_b, 3),
                          "r_FDS_TCells": round(r_t, 3), "r_FDS_CAF": round(r_caf, 3),
                          "Core_FDS": round(df_s.loc[df_s["Spatial_Niche"]=="Tumor_Core", "FDS_slice"].mean(), 3),
                          "Bnd_FDS": round(df_s.loc[df_s["Spatial_Niche"]=="Invasive_Boundary", "FDS_slice"].mean(), 3),
                          "Imm_FDS": round(df_s.loc[df_s["Spatial_Niche"]=="Immune_TLS_Niche", "FDS_slice"].mean(), 3)})

# 4. Unified Cross-Slice Scoring (for rigorous Primary 8 slices vs LN Met 2 slices comparison!)
full_panel = pd.concat(panel_chunks, axis=0).fillna(0.0)
Z_all = (full_panel - full_panel.mean(axis=0)) / full_panel.std(axis=0).replace(0, 1.0)
spots_df = pd.concat(all_spots_list, axis=0)
spots_df["FDS_global"] = Z_all[[g for g in def_genes if g in Z_all.columns]].mean(axis=1)
spots_df["FVS_global"] = Z_all[[g for g in vul_genes if g in Z_all.columns]].mean(axis=1)
spots_df["Net_global"] = spots_df["FDS_global"] - spots_df["FVS_global"]
fg_g = fdvi_sig[fdvi_sig["Gene"].isin(Z_all.columns)]
spots_df["FDVI_global"] = Z_all[fg_g["Gene"].values].values @ fg_g["Beta"].values
for b, bg in branches.items():
    spots_df[f"BR_{b}_global"] = Z_all[[g for g in bg if g in Z_all.columns]].mean(axis=1)

spots_df.to_csv(os.path.join(OUT, "GSE343118_All10Slices_Spots_Deconv_Scored.csv.gz"), compression="gzip")
sum_df = pd.DataFrame(slice_summary)
# Add slice-level Malignant-spot global FDS & FDVI to summary!
mal_spots = spots_df[spots_df["Spatial_Niche"].isin(["Tumor_Core", "Invasive_Boundary"])]
sm = mal_spots.groupby("Slice")[["FDS_global", "FVS_global", "Net_global", "FDVI_global", "BR_SystemXc_GSH_GPX4_global", "BR_NRF2_Redox_Detox_global"]].mean().round(3)
sum_df = sum_df.merge(sm.reset_index(), on="Slice", how="left")
sum_df.to_csv(os.path.join(OUT, "GSE343118_10Slices_Summary.csv"), index=False)
print(f"=== Full 10-Slice Visium Analysis Complete (Total QC spots = {len(spots_df)}) ===")
print(sum_df.to_string(index=False))
p_ln_fds = stats.mannwhitneyu(mal_spots.loc[mal_spots["Tissue_Type"]=="LN_Metastasis", "FDS_global"],
                              mal_spots.loc[mal_spots["Tissue_Type"]=="Primary_LUAD", "FDS_global"])[1]
p_ln_fdv = stats.mannwhitneyu(mal_spots.loc[mal_spots["Tissue_Type"]=="LN_Metastasis", "FDVI_global"],
                              mal_spots.loc[mal_spots["Tissue_Type"]=="Primary_LUAD", "FDVI_global"])[1]
print(f"\nMalignant Spots Global Primary (n={(mal_spots['Tissue_Type']=='Primary_LUAD').sum()}) vs LN Met (n={(mal_spots['Tissue_Type']=='LN_Metastasis').sum()}):")
print(f"  FDS_global:  Primary={mal_spots.loc[mal_spots['Tissue_Type']=='Primary_LUAD','FDS_global'].mean():+.3f} vs LN_Met={mal_spots.loc[mal_spots['Tissue_Type']=='LN_Metastasis','FDS_global'].mean():+.3f} (MWU P={p_ln_fds:.2e})")
print(f"  FDVI_global: Primary={mal_spots.loc[mal_spots['Tissue_Type']=='Primary_LUAD','FDVI_global'].mean():+.3f} vs LN_Met={mal_spots.loc[mal_spots['Tissue_Type']=='LN_Metastasis','FDVI_global'].mean():+.3f} (MWU P={p_ln_fdv:.2e})")
