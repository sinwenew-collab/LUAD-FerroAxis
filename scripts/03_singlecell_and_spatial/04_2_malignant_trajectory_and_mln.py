"""Phase 4.2: High-dimensional Diffusion Pseudotime (30-PC space) on pure malignant cells + mLN metastasis comparison."""
import os, gzip
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
import scanpy as sc

ROOT = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis"
OUT = os.path.join(ROOT, "results", "phase4_scrna")

# 1. High-dimensional Diffusion Pseudotime (30-PC Harmony/PCA space) on pure malignant epithelial cells (n = 6,352)
mal = sc.read_h5ad(os.path.join(OUT, "GSE131907_Malignant_tLung.h5ad"))
sc.pp.highly_variable_genes(mal, n_top_genes=2500, subset=False)
mal_hvg = mal[:, mal.var["highly_variable"]].copy()
sc.pp.scale(mal_hvg, max_value=10)
sc.tl.pca(mal_hvg, n_comps=30, random_state=42)
mal.obsm["X_pca"] = mal_hvg.obsm["X_pca"]
sc.pp.neighbors(mal, n_neighbors=20, n_pcs=30, random_state=42)
sc.tl.umap(mal, random_state=42)
sc.tl.diffmap(mal, n_comps=15)

# Anchor root strictly at most differentiated AT2-like tS1 malignant cell (highest AT2_sig inside tS1)
ts1_idx = np.where(mal.obs["Cell_subtype"].values == "tS1")[0]
root_i = ts1_idx[np.argmax(mal.obs["AT2_sig"].values[ts1_idx])]
mal.uns["iroot"] = int(root_i)
sc.tl.dpt(mal, n_dcs=10)

# Save trajectory coordinates + scores
traj = mal.obs[["Sample", "Cell_subtype", "CNV_Score", "FDS_epi", "FVS_epi", "Net_epi", "FDVI_all",
                "BR_SystemXc_GSH_GPX4", "BR_FSP1_CoQ10_BH4", "BR_NRF2_Redox_Detox", "BR_IronSeq_MUFA_Shield",
                "BR_PUFA_Peroxidation", "BR_Iron_Ferritinophagy", "BR_Glutaminolysis_Sensitizer",
                "AT2_sig", "Prolif_sig", "EMT_sig", "Complexity", "dpt_pseudotime"]].copy()
traj["UMAP1"] = mal.obsm["X_umap"][:, 0]; traj["UMAP2"] = mal.obsm["X_umap"][:, 1]
traj = traj[np.isfinite(traj["dpt_pseudotime"])].copy()
traj.to_csv(os.path.join(OUT, "GSE131907_Malignant_DPT_Trajectory.csv"))

print(f"=== High-Dimensional Diffusion Pseudotime (30-PC -> 10-DC, n={len(traj)} pure malignant cells) ===")
for col in ["FDS_epi", "FVS_epi", "FDVI_all", "AT2_sig", "Prolif_sig", "Complexity", "CNV_Score",
            "BR_NRF2_Redox_Detox", "BR_SystemXc_GSH_GPX4", "BR_FSP1_CoQ10_BH4", "BR_IronSeq_MUFA_Shield", "BR_PUFA_Peroxidation"]:
    r, p = stats.spearmanr(traj["dpt_pseudotime"], traj[col])
    print(f"  DPT vs {col:22s}: Spearman r={r:+.3f} (P={p:.2e})")
print("  DPT median by subtype:", traj.groupby("Cell_subtype")["dpt_pseudotime"].median().round(3).to_dict())

# 2. Extract 2,961 mLN (Lymph Node Metastasis) malignant cells from Kim2020 raw UMI matrix to test Primary vs LN Met!
annot = pd.read_csv(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\data\scrna\GSE131907_Lung_Cancer_cell_annotation.txt.gz", sep="\t")
mln_sub = annot[(annot["Sample_Origin"] == "mLN") & (annot["Cell_subtype"] == "Malignant cells")].copy()
mln_ids = set(mln_sub["Index"])
core = pd.read_csv(os.path.join(ROOT, "data", "gene_sets", "Ferroptosis_Core_DualAxis_60genes.csv"))
fdvi_sig = pd.read_csv(os.path.join(ROOT, "results", "phase3_fdvi", "LOCKED_FDVI_Signature_Genes.csv"))
target_genes = set(core["Gene"]) | set(fdvi_sig["Gene"]) | {"SFTPB","SFTPC","SFTPD","NAPSA","NKX2-1","MKI67","TOP2A","CDK1","EPCAM","VIM"}

umi_path = r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAging\data\scrna\GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz"
print(f"\nStreaming mLN malignant cells ({len(mln_ids)}) for target gene panel + library size...")
with gzip.open(umi_path, "rt", encoding="utf-8", errors="replace") as f:
    header = f.readline().rstrip("\r\n").split("\t")
    col_ids = header[1:] if header[0] in ("Index", "", "Gene") else header
    offset = 1 if len(header) == len(col_ids) + 1 else 0
    keep_pos = [i for i, cid in enumerate(col_ids) if cid in mln_ids]
    kept_cids = [col_ids[i] for i in keep_pos]
    lib_tot = np.zeros(len(keep_pos), dtype=np.float64)
    n_det = np.zeros(len(keep_pos), dtype=np.int32)
    gene_rows = {}
    for ln in f:
        tab = ln.find("\t")
        g = ln[:tab]
        parts = ln[tab+1:].rstrip("\r\n").split("\t")
        vals = np.fromiter((int(parts[i]) for i in keep_pos), dtype=np.int32, count=len(keep_pos))
        lib_tot += vals
        n_det += (vals > 0)
        if g in target_genes:
            gene_rows[g] = vals.astype(np.float32)

mln_mat = pd.DataFrame(gene_rows, index=kept_cids)  # cells x target_genes
mln_norm = np.log1p(mln_mat.div(np.maximum(lib_tot, 1.0), axis=0) * 1e4)
mln_norm.to_csv(os.path.join(OUT, "GSE131907_mLN_Malignant_TargetPanel_log1pCP10K.csv.gz"), compression="gzip")

# Combine Normal nLung (AT2/AT1/Ciliated/Club) + Primary tS1 + Primary tS2 + mLN Malignant on identical gene-wise Z scale!
epi_obs = pd.read_csv(os.path.join(OUT, "GSE131907_Epithelial_Obs_Scored.csv"), index_col=0)
# Pull target panel from original tLung+nLung raw counts? We already have mal + can compare against epi_obs directly via combined log1pCP10K
print(f"Extracted mLN malignant: {len(kept_cids)} cells across {mln_sub['Sample'].nunique()} LN-met patients, target genes={len(gene_rows)}/{len(target_genes)}")
mln_meta = mln_sub.set_index("Index").loc[kept_cids][["Sample", "Sample_Origin", "Cell_subtype"]].copy()
mln_meta["n_genes"] = n_det; mln_meta["Complexity"] = np.log1p(n_det)
mln_meta.to_csv(os.path.join(OUT, "GSE131907_mLN_Malignant_Meta.csv"))
