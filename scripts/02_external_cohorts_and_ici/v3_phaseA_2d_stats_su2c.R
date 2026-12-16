# Phase A.2d: Rigorous ICI statistical probe on SU2C-MARK pure LUAD (n=110 all / n=102 Keep)
suppressPackageStartupMessages({ library(survival) })

root <- "d:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis"
df <- read.csv(file.path(root, "results/v3_rebuild/SU2C_MARK_LUAD_probe_table.csv"), check.names = FALSE)
out_txt <- file.path(root, "results/v3_rebuild/phaseA_su2c_probe_report.txt")

df$FDS_sd <- as.numeric(scale(df$FDS))
df$FE1 <- as.integer(df$Ecotype_k3 == "FE1_Fortified")
df$K2_High <- as.integer(df$Ecotype_k2 == "FDS_High_k2")
df$Resp <- ifelse(df$Harmonized_Confirmed_BOR %in% c("CR", "PR"), 1L,
           ifelse(df$Harmonized_Confirmed_BOR %in% c("SD", "PD"), 0L, NA_integer_))
df$Resp_PD <- ifelse(df$Harmonized_Confirmed_BOR %in% c("CR", "PR"), 1L,
              ifelse(df$Harmonized_Confirmed_BOR == "PD", 0L, NA_integer_))
df$PFS_m <- df$Harmonized_PFS_Days / 30.4375
df$OS_m  <- df$Harmonized_OS_Days / 30.4375

run_block <- function(d, label) {
  lines <- c(sprintf("=== %s (n=%d) ===", label, nrow(d)))
  d$FDS_z <- as.numeric(scale(d$FDS))
  # 1. Response (CR/PR vs SD/PD, and CR/PR vs PD)
  dr <- d[!is.na(d$Resp), ]
  w1 <- wilcox.test(FDS ~ Resp, data = dr)
  auc1 <- as.numeric(w1$statistic) / (sum(dr$Resp == 1) * sum(dr$Resp == 0))
  orr_k2 <- tapply(dr$Resp, dr$K2_High, mean)
  f_k2 <- fisher.test(table(dr$K2_High, dr$Resp))
  orr_fe1 <- tapply(dr$Resp, dr$FE1, mean)
  f_fe1 <- fisher.test(table(dr$FE1, dr$Resp))
  lines <- c(lines,
    sprintf("ORR (CR/PR vs SD/PD, n=%d, nR=%d): FDS Wilcox P=%.4g, AUC_nonresp=%.3f | medFDS R=%.3f vs NR=%.3f",
            nrow(dr), sum(dr$Resp==1), w1$p.value, 1 - auc1, median(dr$FDS[dr$Resp==1]), median(dr$FDS[dr$Resp==0])),
    sprintf("  K2_High ORR=%.1f%% vs K2_Low=%.1f%% (Fisher P=%.4g) | FE1 ORR=%.1f%% vs NonFE1=%.1f%% (Fisher P=%.4g)",
            100*orr_k2["1"], 100*orr_k2["0"], f_k2$p.value, 100*orr_fe1["1"], 100*orr_fe1["0"], f_fe1$p.value))

  # 2. PFS & OS Cox
  for (ep in c("PFS", "OS")) {
    tcol <- paste0(ep, "_m"); ecol <- paste0("Harmonized_", ep, "_Event")
    ds <- d[!is.na(d[[tcol]]) & !is.na(d[[ecol]]) & d[[tcol]] > 0, ]
    c_fds <- summary(coxph(Surv(ds[[tcol]], ds[[ecol]]) ~ FDS_z, data = ds))
    ph_p <- cox.zph(coxph(Surv(ds[[tcol]], ds[[ecol]]) ~ FDS_z, data = ds))$table[1, "p"]
    c_k2  <- summary(coxph(Surv(ds[[tcol]], ds[[ecol]]) ~ K2_High, data = ds))
    c_fe1 <- summary(coxph(Surv(ds[[tcol]], ds[[ecol]]) ~ FE1, data = ds))
    lines <- c(lines,
      sprintf("%s (n=%d, ev=%d): FDS_perSD HR=%.3f (95%%CI %.2f-%.2f) P=%.4g [PH_P=%.3f]",
              ep, nrow(ds), sum(ds[[ecol]]), c_fds$conf.int[1,1], c_fds$conf.int[1,3], c_fds$conf.int[1,4], c_fds$coefficients[1,5], ph_p),
      sprintf("  K2_High HR=%.3f P=%.4g | FE1 HR=%.3f P=%.4g",
              c_k2$conf.int[1,1], c_k2$coefficients[1,5], c_fe1$conf.int[1,1], c_fe1$coefficients[1,5]))
  }

  # 3. WES subgroup (KEAP1 / STK11 / TMB / Purity / KEAP1-WT phenocopy)
  dw <- d[!is.na(d$MUT_KEAP1), ]
  k_rate_k2 <- tapply(dw$MUT_KEAP1, dw$K2_High, mean)
  k_rate_fe1 <- tapply(dw$MUT_KEAP1, dw$FE1, mean)
  lines <- c(lines,
    sprintf("WES overlap (n=%d, KEAP1-mut=%d): KEAP1-mut in K2_High=%.1f%% vs Low=%.1f%% (P=%.4g) | FE1=%.1f%% vs NonFE1=%.1f%% (P=%.4g)",
            nrow(dw), sum(dw$MUT_KEAP1==1), 100*k_rate_k2["1"], 100*k_rate_k2["0"],
            fisher.test(table(dw$K2_High, dw$MUT_KEAP1))$p.value,
            100*k_rate_fe1["1"], 100*k_rate_fe1["0"], fisher.test(table(dw$FE1, dw$MUT_KEAP1))$p.value))
  for (ep in c("PFS", "OS")) {
    tcol <- paste0(ep, "_m"); ecol <- paste0("Harmonized_", ep, "_Event")
    ds <- dw[!is.na(dw[[tcol]]) & !is.na(dw[[ecol]]) & dw[[tcol]] > 0, ]
    ds$FDS_z <- as.numeric(scale(ds$FDS))
    mv <- summary(coxph(Surv(ds[[tcol]], ds[[ecol]]) ~ FDS_z + MUT_KEAP1, data = ds))
    wt <- ds[ds$MUT_KEAP1 == 0, ]
    c_wt <- summary(coxph(Surv(wt[[tcol]], wt[[ecol]]) ~ FDS_z, data = wt))
    c_wt_k2 <- summary(coxph(Surv(wt[[tcol]], wt[[ecol]]) ~ K2_High, data = wt))
    lines <- c(lines,
      sprintf("  MV %s (n=%d): FDS HR=%.3f (P=%.4g) | KEAP1 HR=%.3f (P=%.4g) || KEAP1-WT (n=%d): FDS HR=%.3f (P=%.4g), K2_High HR=%.3f (P=%.4g)",
              ep, nrow(ds), mv$conf.int[1,1], mv$coefficients[1,5], mv$conf.int[2,1], mv$coefficients[2,5],
              nrow(wt), c_wt$conf.int[1,1], c_wt$coefficients[1,5], c_wt_k2$conf.int[1,1], c_wt_k2$coefficients[1,5]))
  }
  # Purity / TMB / PD-L1 / MHC-II correlations
  for (cov in c("Purity", "TMB", "PDL1_TPS", "EXPR_CD274", "EXPR_HLA-DRA", "EXPR_SQSTM1")) {
    ok <- !is.na(d[[cov]])
    if (sum(ok) >= 10) {
      ct <- suppressWarnings(cor.test(d$FDS[ok], d[[cov]][ok], method = "spearman"))
      lines <- c(lines, sprintf("  Spearman FDS vs %s (n=%d): rho=%.3f, P=%.4g", cov, sum(ok), ct$estimate, ct$p.value))
    }
  }
  lines
}

res <- c(run_block(df, "SU2C-MARK Pure LUAD (ALL RNA)"), "",
         run_block(df[df[["Pre-treatment_RNA_Sample_QC"]] == "Keep", ], "SU2C-MARK Pure LUAD (QC-Keep RNA)"))
writeLines(res, out_txt)
cat(paste(res, collapse = "\n"), "\n")
