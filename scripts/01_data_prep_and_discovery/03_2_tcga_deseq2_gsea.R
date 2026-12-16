# Phase 3.2: True Unbiased DESeq2 on TCGA-LUAD Protein-Coding Raw Counts + Bidirectional Hallmark/KEGG GSEA + CPTAC Protein GSEA
user_lib <- Sys.getenv("R_LIBS_USER")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(fgsea); library(msigdbr); library(limma)
})

ROOT <- "D:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis"
OUT <- file.path(ROOT, "results/phase3_functional")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 1. Load TCGA raw integer counts (18,632 PCGs) and locked Ecotypes
cnt_dt <- fread(file.path(ROOT, "results/cleaned/tcga/TCGA_LUAD_PCG_rawcounts_OS.csv.gz"))
genes <- cnt_dt[[1]]
cnt_mat <- as.matrix(cnt_dt[, -1]); rownames(cnt_mat) <- genes; storage.mode(cnt_mat) <- "integer"
meta <- fread(file.path(ROOT, "results/phase2_ecotypes/locked_assignments/TCGA_LUAD_locked_ecotypes.csv"))
setnames(meta, 1, "patient_id")
meta <- meta[match(colnames(cnt_mat), patient_id)]
meta$Ecotype <- factor(meta$Ecotype, levels = c("FE2_Vulnerable", "FE3_Quiescent", "FE1_Fortified"))

# Keep expressed protein-coding genes (>=10 counts in >=15 samples)
keep <- rowSums(cnt_mat >= 10) >= 15
cnt_mat <- cnt_mat[keep, ]

# Run DESeq2 across Ecotype
dds <- DESeqDataSetFromMatrix(countData = cnt_mat,
                              colData = data.frame(Ecotype = meta$Ecotype, row.names = meta$patient_id),
                              design = ~ Ecotype)
dds <- DESeq(dds, quiet = TRUE)

# Contrast 1: FE1_Fortified vs FE2_Vulnerable
res12 <- as.data.frame(results(dds, contrast = c("Ecotype", "FE1_Fortified", "FE2_Vulnerable")))
res12$Gene <- rownames(res12)
res12 <- res12[!is.na(res12$stat), ]
fwrite(res12[order(res12$padj), ], file.path(OUT, "TCGA_DESeq2_FE1_vs_FE2.csv"))

# Verify ZERO compositional bias!
n_up <- sum(res12$padj < 0.05 & res12$log2FoldChange > 1, na.rm = TRUE)
n_dn <- sum(res12$padj < 0.05 & res12$log2FoldChange < -1, na.rm = TRUE)
cat(sprintf("DESeq2 FE1 vs FE2 (PCGs=%d): median log2FC = %.4f | frac(log2FC>0) = %.1f%% | DEGs(|LFC|>1, FDR<0.05): UP=%d, DOWN=%d\n",
            nrow(res12), median(res12$log2FoldChange), 100 * mean(res12$log2FoldChange > 0), n_up, n_dn))

# Contrast 2: FE1_Fortified vs FE3_Quiescent
res13 <- as.data.frame(results(dds, contrast = c("Ecotype", "FE1_Fortified", "FE3_Quiescent")))
res13$Gene <- rownames(res13)
res13 <- res13[!is.na(res13$stat), ]
fwrite(res13[order(res13$padj), ], file.path(OUT, "TCGA_DESeq2_FE1_vs_FE3.csv"))

# 2. Bidirectional MSigDB Hallmark GSEA (TCGA RNA)
hm_df <- msigdbr(species = "Homo sapiens", category = "H")
hm_list <- split(hm_df$gene_symbol, hm_df$gs_name)
ranks_rna <- setNames(res12$stat, res12$Gene)
ranks_rna <- sort(ranks_rna[!duplicated(names(ranks_rna))], decreasing = TRUE)
set.seed(42)
gsea_rna <- fgseaMultilevel(pathways = hm_list, stats = ranks_rna, minSize = 15, maxSize = 500)
gsea_rna <- gsea_rna[order(padj, -abs(NES))]
gsea_rna$leadingEdge <- sapply(gsea_rna$leadingEdge, paste, collapse = ";")
fwrite(gsea_rna, file.path(OUT, "TCGA_DESeq2_Hallmark_GSEA_FE1_vs_FE2.csv"))
cat(sprintf("TCGA Hallmark GSEA (FDR<0.05): Pos NES = %d | Neg NES = %d\n",
            sum(gsea_rna$padj < 0.05 & gsea_rna$NES > 0), sum(gsea_rna$padj < 0.05 & gsea_rna$NES < 0)))

# 3. Cross-validate on CPTAC-LUAD Mass-Spec Proteomics (limma FE1 vs FE2 + Hallmark GSEA!)
cp_meta <- fread(file.path(ROOT, "results/phase2_ecotypes/locked_assignments/CPTAC_LUAD_locked_ecotypes.csv"))
setnames(cp_meta, 1, "sampleId")
cp_prot <- fread(file.path(ROOT, "results/cleaned/cptac/CPTAC_LUAD_protein_log2ratio.csv.gz"))
pgenes <- cp_prot[[1]]
pmat <- as.matrix(cp_prot[, -1]); rownames(pmat) <- pgenes
sub_cp <- cp_meta[mRNA_Ecotype %in% c("FE1_Fortified", "FE2_Vulnerable")]
pmat_sub <- pmat[, sub_cp$sampleId]
grp_cp <- factor(sub_cp$mRNA_Ecotype, levels = c("FE2_Vulnerable", "FE1_Fortified"))
fit_cp <- eBayes(lmFit(pmat_sub, model.matrix(~ grp_cp)))
tt_cp <- topTable(fit_cp, coef = 2, number = Inf, sort.by = "none")
tt_cp$Gene <- rownames(tt_cp)
fwrite(tt_cp[order(tt_cp$adj.P.Val), ], file.path(OUT, "CPTAC_Protein_DE_FE1_vs_FE2.csv"))

ranks_prot <- sort(setNames(tt_cp$t, tt_cp$Gene)[!is.na(tt_cp$t)], decreasing = TRUE)
set.seed(42)
gsea_prot <- fgseaMultilevel(pathways = hm_list, stats = ranks_prot, minSize = 10, maxSize = 500)
gsea_prot <- gsea_prot[order(padj, -abs(NES))]
gsea_prot$leadingEdge <- sapply(gsea_prot$leadingEdge, paste, collapse = ";")
fwrite(gsea_prot, file.path(OUT, "CPTAC_Protein_Hallmark_GSEA_FE1_vs_FE2.csv"))
cat(sprintf("CPTAC Protein Hallmark GSEA (FDR<0.05): Pos NES = %d | Neg NES = %d\n",
            sum(gsea_prot$padj < 0.05 & gsea_prot$NES > 0), sum(gsea_prot$padj < 0.05 & gsea_prot$NES < 0)))
