# Phase 1.7b: Compute DESeq2 VST on TCGA-LUAD protein-coding raw integer counts
user_lib <- Sys.getenv("R_LIBS_USER")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

out_dir <- "D:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis/results/cleaned/tcga"

# 1. OS Tumors VST (n=503, blind=TRUE for unsupervised clustering/scoring)
dt_os <- fread(file.path(out_dir, "TCGA_LUAD_PCG_rawcounts_OS.csv.gz"))
genes <- dt_os[[1]]
mat_os <- as.matrix(dt_os[, -1])
rownames(mat_os) <- genes
storage.mode(mat_os) <- "integer"

# Filter ultra-low zero genes (keep genes with >=10 counts in >=10 samples, but keep ALL Core 60)
core60 <- fread("D:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis/data/gene_sets/Ferroptosis_Core_DualAxis_60genes.csv")$Gene
keep_os <- (rowSums(mat_os >= 10) >= 10) | (rownames(mat_os) %in% core60)
mat_os_filt <- mat_os[keep_os, ]

col_os <- data.frame(sample = colnames(mat_os_filt), row.names = colnames(mat_os_filt))
dds_os <- DESeqDataSetFromMatrix(countData = mat_os_filt, colData = col_os, design = ~ 1)
vsd_os <- vst(dds_os, blind = TRUE)
vst_mat <- assay(vsd_os)

out_dt <- data.table(gene = rownames(vst_mat), round(vst_mat, 5))
fwrite(out_dt, file.path(out_dir, "TCGA_LUAD_PCG_VST_OS.csv.gz"))

# 2. Tumor + Normal VST (for unbiased Tumor vs Normal comparison)
dt_tn <- fread(file.path(out_dir, "TCGA_LUAD_PCG_rawcounts_TN.csv.gz"))
mat_tn <- as.matrix(dt_tn[, -1])
rownames(mat_tn) <- dt_tn[[1]]
storage.mode(mat_tn) <- "integer"
keep_tn <- (rowSums(mat_tn >= 10) >= 10) | (rownames(mat_tn) %in% core60)
mat_tn_filt <- mat_tn[keep_tn, ]
grp_tn <- ifelse(grepl("_Normal$", colnames(mat_tn_filt)), "Normal", "Tumor")
dds_tn <- DESeqDataSetFromMatrix(countData = mat_tn_filt,
                                 colData = data.frame(group = factor(grp_tn, levels = c("Normal", "Tumor")),
                                                      row.names = colnames(mat_tn_filt)),
                                 design = ~ group)
vsd_tn <- vst(dds_tn, blind = FALSE)
fwrite(data.table(gene = rownames(assay(vsd_tn)), round(assay(vsd_tn), 5)),
       file.path(out_dir, "TCGA_LUAD_PCG_VST_TN.csv.gz"))

cat(sprintf("DESeq2 VST done: OS=%d genes x %d samples (Core60=%d/60) | TN=%d genes x %d samples\n",
            nrow(vst_mat), ncol(vst_mat), sum(core60 %in% rownames(vst_mat)),
            nrow(assay(vsd_tn)), ncol(assay(vsd_tn))))
