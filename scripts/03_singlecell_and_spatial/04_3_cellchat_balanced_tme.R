# Phase 4.3: Balanced Patient-Group CellChat v2 (High_Defense n=6 vs Low_Defense n=5 Primary LUAD, ALL 8 Lineages Preserved!)
user_lib <- Sys.getenv("R_LIBS_USER")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages({
  library(Matrix); library(data.table); library(CellChat); library(Seurat)
})

ROOT <- "D:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis"
SC_DIR <- "D:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAging/results/step4_cache/GSE131907_tLung_nLung_10x"
OUT <- file.path(ROOT, "results/phase4_scrna")

# 1. Load tLung cells + Patient-Level High_Defense vs Low_Defense annotations
tl_meta <- as.data.frame(fread(file.path(OUT, "GSE131907_tLung_AllCells_with_TumorGroup.csv")))
rownames(tl_meta) <- tl_meta[[1]]
# Exclude 918 ambiguous/non-malignant epithelial cells inside tLung so Epithelial = pure malignant (tS1/tS2/tS3)!
keep_cell <- (tl_meta$Cell_type != "Epithelial cells") | (tl_meta$Cell_subtype %in% c("tS1", "tS2", "tS3"))
tl_meta <- tl_meta[keep_cell, ]
tl_meta$Cell_Lineage <- ifelse(tl_meta$Cell_type == "Epithelial cells", "Malignant",
                        ifelse(tl_meta$Cell_type == "T lymphocytes", "T_Cells",
                        ifelse(tl_meta$Cell_type == "B lymphocytes", "B_Cells",
                        ifelse(tl_meta$Cell_type == "Myeloid cells", "Myeloid",
                        ifelse(tl_meta$Cell_type == "Fibroblasts", "CAF_Fibro",
                        ifelse(tl_meta$Cell_type == "Endothelial cells", "Endothelial",
                        ifelse(tl_meta$Cell_type == "NK cells", "NK_Cells", "Mast")))))))

# Also check patient-level TME subtype fractions across the 11 LUAD tumors!
pat_tot <- table(tl_meta$Sample)
sub_tab <- as.data.frame.matrix(table(tl_meta$Sample, tl_meta$Cell_Lineage))
sub_frac <- sub_tab / as.numeric(pat_tot[rownames(sub_tab)])
pat_grp <- unique(tl_meta[, c("Sample", "Tumor_Group")])
rownames(pat_grp) <- pat_grp$Sample
sub_frac$Tumor_Group <- pat_grp[rownames(sub_frac), "Tumor_Group"]
fwrite(data.table(Sample = rownames(sub_frac), sub_frac), file.path(OUT, "GSE131907_PatientLevel_TME_LineageFractions.csv"))

# Read sparse count matrix & slice to tl_meta cells
mat <- readMM(file.path(SC_DIR, "matrix.mtx.gz"))
genes <- fread(file.path(SC_DIR, "features.tsv.gz"), header = FALSE)[[1]]
bcs <- fread(file.path(SC_DIR, "barcodes.tsv.gz"), header = FALSE)[[1]]
rownames(mat) <- make.unique(genes); colnames(mat) <- bcs
mat <- as(mat[, rownames(tl_meta)], "dgCMatrix")
# Normalize log1p(CP10K)
lib <- Matrix::colSums(mat); lib[lib == 0] <- 1
norm_mat <- log1p(t(t(mat) / lib * 1e4))

run_cc <- function(grp_name) {
  idx <- rownames(tl_meta)[tl_meta$Tumor_Group == grp_name]
  meta_g <- data.frame(labels = tl_meta[idx, "Cell_Lineage"], row.names = idx)
  cc <- createCellChat(object = norm_mat[, idx], meta = meta_g, group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", population.size = TRUE, raw.use = TRUE)
  cc <- filterCommunication(cc, min.cells = 15)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc
}

cat("Running balanced CellChat v2 for High_Defense (n=6 tumors)...\n")
cc_hi <- run_cc("High_Defense")
cat("Running balanced CellChat v2 for Low_Defense (n=5 tumors)...\n")
cc_lo <- run_cc("Low_Defense")

cc_merged <- mergeCellChat(list(Low_Defense = cc_lo, High_Defense = cc_hi), add.names = c("Low_Defense", "High_Defense"))
saveRDS(list(Low_Defense = cc_lo, High_Defense = cc_hi, merged = cc_merged),
        file.path(OUT, "GSE131907_Balanced_CellChat_High_vs_Low.rds"))

# Export pathway information flow comparison (High_Defense vs Low_Defense)
df_hi <- subsetCommunication(cc_hi, slot.name = "netP")
df_lo <- subsetCommunication(cc_lo, slot.name = "netP")
p_hi <- aggregate(prob ~ pathway_name, df_hi, sum); names(p_hi)[2] <- "Prob_High"
p_lo <- aggregate(prob ~ pathway_name, df_lo, sum); names(p_lo)[2] <- "Prob_Low"
pm <- merge(p_hi, p_lo, by = "pathway_name", all = TRUE)
pm[is.na(pm)] <- 0
pm$Log2FC_Hi_vs_Lo <- log2((pm$Prob_High + 1e-6) / (pm$Prob_Low + 1e-6))
pm <- pm[order(-abs(pm$Prob_High - pm$Prob_Low)), ]
fwrite(pm, file.path(OUT, "CellChat_Pathway_InfoFlow_High_vs_Low.csv"))
fwrite(subsetCommunication(cc_hi), file.path(OUT, "CellChat_LR_HighDefense.csv"))
fwrite(subsetCommunication(cc_lo), file.path(OUT, "CellChat_LR_LowDefense.csv"))

cat(sprintf("CellChat done! High_Defense total interactions=%d (weight=%.2f) | Low_Defense total interactions=%d (weight=%.2f)\n",
            sum(cc_hi@net$count), sum(cc_hi@net$weight), sum(cc_lo@net$count), sum(cc_lo@net$weight)))
print(head(pm[, c("pathway_name", "Prob_High", "Prob_Low", "Log2FC_Hi_vs_Lo")], 15))
