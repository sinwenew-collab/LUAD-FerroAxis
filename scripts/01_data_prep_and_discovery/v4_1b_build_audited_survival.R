# V4 Step 1b: Audited survival tables (4-level Stage TCGA, 5-GEO per-cohort & 4-GEO Stage+Age+Sex, SU2C-MARK QC/mono)
suppressPackageStartupMessages({ library(survival) })

root <- "d:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis"
t3   <- file.path(root, "results/v3_rebuild/tables")
out  <- file.path(root, "results/v4_final/tables")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

tc <- read.csv(file.path(t3, "V3_TCGA_KEAP1_WT_Phenocopy_PatientTable.csv"), check.names = FALSE)
ge <- read.csv(file.path(t3, "V3_POOLED_5GEO_master.csv"), check.names = FALSE)
su <- read.csv(file.path(root, "results/v3_rebuild/SU2C_MARK_LUAD_probe_table.csv"), check.names = FALSE)

prep <- function(d, is_tcga = FALSE) {
  d$FDS_sd <- as.numeric(scale(if (is_tcga) d$FDS_z else d$FDS))
  d$K2_Hi  <- as.integer(d$K2_Ecotype == "FDS_High_k2")
  d$FE1    <- as.integer((if (is_tcga) d$K3_Ecotype else d$Ecotype) == "FE1_Fortified")
  d$Stage4 <- factor(d$Stage, levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))
  d$T_full <- d$OS.time / 365.25
  d$E_full <- as.integer(d$OS)
  d$T_3yr  <- pmin(d$T_full, 3.0)
  d$E_3yr  <- as.integer(d$T_full <= 3.0 & d$E_full == 1L)
  d
}
tc <- prep(tc, TRUE); ge <- prep(ge, FALSE); tw <- subset(tc, MUT_KEAP1 == 0)

rows <- list()
fit_one <- function(dat, grp, mod, rhs, yr = 3, term = NULL) {
  fo <- as.formula(paste(if (yr == 3) "Surv(T_3yr, E_3yr)" else "Surv(T_full, E_full)", "~", rhs))
  f <- coxph(fo, data = dat)
  s <- summary(f)
  if (is.null(term)) term <- rownames(s$coefficients)[1]
  ci <- s$conf.int[term, ]; cf <- s$coefficients[term, ]
  ph <- tryCatch(cox.zph(f)$table[term, "p"], error = function(e) NA_real_)
  rows[[length(rows) + 1]] <<- data.frame(
    Group = grp, Model = mod, Horizon = ifelse(yr == 3, "3yr", "Full"), Term = term,
    N = f$n, Events = f$nevent, HR = round(ci[1], 4), CI_lo = round(ci[3], 4), CI_hi = round(ci[4], 4),
    P = signif(cf[5], 4), PH_P = round(ph, 4), C_index = round(unname(s$concordance[1]), 4), stringsAsFactors = FALSE
  )
}

# 1. External 5-GEO (pooled + per-cohort + 4-GEO Stage4 + Age + Gender)
for (yr in c(3, 99)) {
  fit_one(ge, "5-GEO-Pooled", "Strat_K2",  "K2_Hi + strata(Cohort)", yr)
  fit_one(ge, "5-GEO-Pooled", "Strat_FDS", "FDS_sd + strata(Cohort)", yr)
  fit_one(ge, "5-GEO-Pooled", "Strat_FE1", "FE1 + strata(Cohort)", yr)
  fit_one(ge, "4-GEO-Adj",    "MV_K2_Stage4_Age_Sex",  "K2_Hi + Stage4 + Age + Gender + strata(Cohort)", yr)
  fit_one(ge, "4-GEO-Adj",    "MV_FDS_Stage4_Age_Sex", "FDS_sd + Stage4 + Age + Gender + strata(Cohort)", yr)
  for (coh in c("GSE68465", "GSE72094", "GSE31210", "GSE50081", "GSE30219")) {
    fit_one(subset(ge, Cohort == coh), coh, "Uni_K2", "K2_Hi", yr)
  }
}

# 2. TCGA-WXS (n=494/486) with 4-level Stage I-IV (Full & 3-yr) + TCGA KEAP1-WT subgroup (n=406/400)
for (yr in c(3, 99)) {
  fit_one(tc, "TCGA-WXS", "Uni_FDS", "FDS_sd", yr)
  fit_one(tc, "TCGA-WXS", "H2H_FDS_KEAP1", "FDS_sd + MUT_KEAP1", yr, "FDS_sd")
  fit_one(tc, "TCGA-WXS", "H2H_FDS_KEAP1", "FDS_sd + MUT_KEAP1", yr, "MUT_KEAP1")
  fit_one(tc, "TCGA-WXS", "MV_Stage4_FDS_KEAP1", "FDS_sd + MUT_KEAP1 + Stage4", yr, "FDS_sd")
  fit_one(tc, "TCGA-WXS", "MV_Stage4_FDS_KEAP1", "FDS_sd + MUT_KEAP1 + Stage4", yr, "MUT_KEAP1")
  fit_one(tc, "TCGA-WXS", "MV_Stage4_Age_Sex",   "FDS_sd + MUT_KEAP1 + Stage4 + Age + Gender", yr, "FDS_sd")
  fit_one(tw, "TCGA-WT",  "Uni_K2",    "K2_Hi", yr)
  fit_one(tw, "TCGA-WT",  "MV_Stage4_K2", "K2_Hi + Stage4", yr)
  fit_one(tw, "TCGA-WT",  "MV_Stage4_FE1","FE1 + Stage4", yr)
}

res <- do.call(rbind, rows)
write.csv(res, file.path(out, "V4_Survival_Master.csv"), row.names = FALSE)
print(res[res$Horizon == "3yr" & res$Group %in% c("5-GEO-Pooled","4-GEO-Adj","GSE68465","GSE72094","GSE31210","GSE50081","GSE30219"), c("Group","Model","N","HR","CI_lo","CI_hi","P","PH_P")], row.names = FALSE)
print(res[res$Group == "TCGA-WXS" & res$Model %in% c("H2H_FDS_KEAP1","MV_Stage4_FDS_KEAP1","MV_Stage4_Age_Sex"), c("Horizon","Model","Term","N","HR","CI_lo","CI_hi","P","PH_P")], row.names = FALSE)
