suppressPackageStartupMessages(library(survival))

base <- "d:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis"
out_dir <- file.path(base, "results", "v5_ext_genotyped")
df <- read.csv(file.path(out_dir, "V51_Ext3_Primary_LUAD_Master.csv"), stringsAsFactors = FALSE)
df <- df[df$Sequenced == 1 & !is.na(df$OS_Time_Months) & !is.na(df$OS_Event), ]
df$High <- as.integer(df$K2_Ecotype == "FDS_High_k2")
df$FE1  <- as.integer(df$K3_Ecotype == "FE1_Fortified")
df$Stage4 <- factor(df$Stage4, levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))
df$Sex <- factor(df$Sex)
df$Cohort <- factor(df$Cohort)

# 1. Reverse Kaplan-Meier median follow-up (Schemper & Smith 1996) + >=36m proportion
fup_rows <- list()
for (coh in levels(df$Cohort)) {
  sub <- df[df$Cohort == coh, ]
  rkm <- survfit(Surv(OS_Time_Months, 1 - OS_Event) ~ 1, data = sub)
  rkm_med <- unname(summary(rkm)$table["median"])
  obs_med <- median(sub$OS_Time_Months)
  n36 <- sum(sub$OS_Time_Months >= 36)
  fup_rows[[length(fup_rows)+1]] <- data.frame(
    Cohort = coh, N_OS = nrow(sub), Events_Full = sum(sub$OS_Event),
    Events_3yr = sum(sub$OS_Event == 1 & sub$OS_Time_Months <= 36),
    Naive_Median_Mo = round(obs_med, 1), ReverseKM_Median_Mo = round(rkm_med, 1),
    N_Reached_36m = n36, Pct_Reached_36m = round(100 * n36 / nrow(sub), 1)
  )
}
fup_df <- do.call(rbind, fup_rows)
write.csv(fup_df, file.path(out_dir, "V51_Ext3_FollowUp_RevKM.csv"), row.names = FALSE)
cat("=== REVERSE-KM FOLLOW-UP ===\n")
print(fup_df, row.names = FALSE)

# 2. Unified Cox models (Primary All, Primary WT, Non-Overlapping Primary All, Non-Overlapping Primary WT)
fit_one <- function(sub, label, window_m, covs, term, strat = TRUE) {
  d <- sub
  if (window_m < Inf) {
    d$ev <- ifelse(d$OS_Time_Months > window_m, 0, d$OS_Event)
    d$tm <- pmin(d$OS_Time_Months, window_m)
  } else { d$ev <- d$OS_Event; d$tm <- d$OS_Time_Months }
  d$FDS_z <- as.numeric(scale(d$FDS))
  vars <- switch(covs,
    "unadj" = term,
    "stage" = c(term, "Stage4"),
    "clin" = c(term, "Stage4", "Age", "Sex"),
    "clin_keap1" = c(term, "MUT_KEAP1", "Stage4", "Age", "Sex"),
    "clin_egfr" = c(term, "MUT_EGFR", "Stage4", "Age", "Sex")
  )
  need <- unique(c("tm", "ev", "Cohort", vars))
  d <- d[complete.cases(d[, need, drop = FALSE]), ]
  if ("Stage4" %in% vars) d$Stage4 <- droplevels(d$Stage4)
  if ("Sex" %in% vars) d$Sex <- droplevels(d$Sex)
  rhs <- paste(vars, collapse = " + ")
  if (strat && length(unique(d$Cohort)) > 1) rhs <- paste(rhs, "+ strata(Cohort)")
  m <- coxph(as.formula(paste("Surv(tm, ev) ~", rhs)), data = d)
  s <- summary(m)$coefficients; ci <- summary(m)$conf.int
  ph_p <- tryCatch(cox.zph(m)$table[term, "p"], error = function(e) NA)
  data.frame(Subset = label, Window = ifelse(window_m < Inf, "3yr", "Full"), Covs = covs, Term = term,
             N = nrow(d), Events = sum(d$ev), HR = ci[term, "exp(coef)"],
             L95 = ci[term, "lower .95"], U95 = ci[term, "upper .95"],
             P = s[term, "Pr(>|z|)"], PH_P = ph_p, stringsAsFactors = FALSE)
}

wt <- df[df$MUT_KEAP1 == 0, ]
no_all <- df[df$CPTAC2020_Overlap == 0, ]
no_wt <- wt[wt$CPTAC2020_Overlap == 0, ]

res <- list()
for (w in c(36, Inf)) {
  for (tm in c("High", "FE1", "FDS_z")) {
    res[[length(res)+1]] <- fit_one(df, "Primary_All", w, "unadj", tm)
    res[[length(res)+1]] <- fit_one(df, "Primary_All", w, "clin", tm)
    res[[length(res)+1]] <- fit_one(df, "Primary_All", w, "clin_keap1", tm)
    res[[length(res)+1]] <- fit_one(wt, "Primary_KEAP1_WT", w, "unadj", tm)
    res[[length(res)+1]] <- fit_one(wt, "Primary_KEAP1_WT", w, "stage", tm)
    res[[length(res)+1]] <- fit_one(wt, "Primary_KEAP1_WT", w, "clin", tm)
    res[[length(res)+1]] <- fit_one(wt, "Primary_KEAP1_WT", w, "clin_egfr", tm)
    res[[length(res)+1]] <- fit_one(no_all, "NonOv_Primary_All", w, "clin", tm)
    res[[length(res)+1]] <- fit_one(no_wt, "NonOv_Primary_WT", w, "clin", tm)
  }
}
out <- do.call(rbind, res)
write.csv(out, file.path(out_dir, "V51_TableS15E_Unified_Survival.csv"), row.names = FALSE)

cat("\n=== KEY UNIFIED SURVIVAL MODELS (FIXED STAGE & PRIMARY ONLY) ===\n")
key <- out[(out$Window == "3yr" & out$Term == "High" & out$Covs %in% c("clin", "clin_keap1")) |
           (out$Window == "Full" & out$Term %in% c("High", "FE1") & out$Subset == "Primary_KEAP1_WT" & out$Covs %in% c("unadj", "stage", "clin", "clin_egfr")) |
           (out$Window == "Full" & out$Term %in% c("High", "FE1") & out$Subset == "NonOv_Primary_WT" & out$Covs == "clin"), ]
for (i in seq_len(nrow(key))) {
  r <- key[i, ]
  cat(sprintf("%-18s %-4s %-10s %-5s N=%3d Ev=%3d HR=%.3f (%.2f-%.2f) P=%.4g\n",
      r$Subset, r$Window, r$Covs, r$Term, r$N, r$Events, r$HR, r$L95, r$U95, r$P))
}
