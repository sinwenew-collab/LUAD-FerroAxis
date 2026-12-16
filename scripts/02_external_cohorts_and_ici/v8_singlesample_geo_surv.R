suppressPackageStartupMessages(library(survival))
d <- read.csv("d:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis/results/v8_singlesample_audit/GEO_5cohorts_with_ssFDS.csv")
# Align OS time (years or days? check max)
tmax <- max(d$OS.time, na.rm = TRUE)
win <- if (tmax > 100) 3 * 365.25 else 3.0
d$tm3 <- pmin(d$OS.time, win)
d$ev3 <- ifelse(d$OS.time > win, 0, d$OS)
d$Cohort <- factor(d$Cohort)
# Standardize ssFDS_rank per cohort SD for HR per SD comparability AND also raw 0.05-unit unstandardized!
d$ss_z <- ave(d$ssFDS_rank, d$Cohort, FUN = function(x) as.numeric(scale(x)))
d$fds_z <- ave(d$FDS, d$Cohort, FUN = function(x) as.numeric(scale(x)))
d$ss_raw10 <- d$ssFDS_rank * 10 # per 0.10 (10 percentile points) raw cohort-free unit

# 1. 5-GEO stratified 3yr
m5_ss  <- summary(coxph(Surv(tm3, ev3) ~ ss_z + strata(Cohort), d))
m5_raw <- summary(coxph(Surv(tm3, ev3) ~ ss_raw10 + strata(Cohort), d))
m5_fds <- summary(coxph(Surv(tm3, ev3) ~ fds_z + strata(Cohort), d))

# 2. 4-GEO adjusted (Stage I-IV, Age, Sex) — exclude GSE30219
d4 <- d[d$Cohort != "GSE30219", ]
d4$Stage4 <- factor(gsub("^([1-4]).*", "Stage \\1", gsub("Stage\\s*", "", d4$Stage, ignore.case=TRUE)))
# Clean roman stage
clean_st <- function(x) {
  x <- toupper(trimws(as.character(x)))
  ifelse(grepl("^(STAGE\\s*)?(IV|4)", x), "IV",
  ifelse(grepl("^(STAGE\\s*)?(III|3)", x), "III",
  ifelse(grepl("^(STAGE\\s*)?(II|2)", x), "II",
  ifelse(grepl("^(STAGE\\s*)?(I|1)", x), "I", NA))))
}
d4$Stage4 <- factor(clean_st(d4$Stage), levels = c("I","II","III","IV"))
d4$Sex <- factor(d4$Gender)
d4$Age <- as.numeric(d4$Age)
d4c <- d4[complete.cases(d4[, c("tm3","ev3","ss_z","fds_z","Stage4","Age","Sex","Cohort")]), ]
d4c$ss_z <- as.numeric(scale(d4c$ssFDS_rank))
d4c$ss_z_coh <- ave(d4c$ssFDS_rank, d4c$Cohort, FUN = function(x) as.numeric(scale(x)))
d4c$fds_z_coh <- ave(d4c$FDS, d4c$Cohort, FUN = function(x) as.numeric(scale(x)))

m4_ss_coh <- summary(coxph(Surv(tm3, ev3) ~ ss_z_coh + Stage4 + Age + Sex + strata(Cohort), d4c))
m4_ss_raw <- summary(coxph(Surv(tm3, ev3) ~ ss_raw10 + Stage4 + Age + Sex + strata(Cohort), d4c))
m4_fds    <- summary(coxph(Surv(tm3, ev3) ~ fds_z_coh + Stage4 + Age + Sex + strata(Cohort), d4c))

rows <- data.frame(
  Model = c("5-GEO 3yr strat (FDS per SD)", "5-GEO 3yr strat (ssFDS per SD)", "5-GEO 3yr strat (raw ssFDS per +0.10)",
            "4-GEO 3yr adj (FDS per SD)", "4-GEO 3yr adj (ssFDS per SD)", "4-GEO 3yr adj (raw ssFDS per +0.10)"),
  N = c(nrow(d), nrow(d), nrow(d), nrow(d4c), nrow(d4c), nrow(d4c)),
  Events = c(sum(d$ev3), sum(d$ev3), sum(d$ev3), sum(d4c$ev3), sum(d4c$ev3), sum(d4c$ev3)),
  HR = c(m5_fds$conf.int[1,1], m5_ss$conf.int[1,1], m5_raw$conf.int[1,1],
         m4_fds$conf.int[1,1], m4_ss_coh$conf.int[1,1], m4_ss_raw$conf.int[1,1]),
  L95 = c(m5_fds$conf.int[1,3], m5_ss$conf.int[1,3], m5_raw$conf.int[1,3],
          m4_fds$conf.int[1,3], m4_ss_coh$conf.int[1,3], m4_ss_raw$conf.int[1,3]),
  U95 = c(m5_fds$conf.int[1,4], m5_ss$conf.int[1,4], m5_raw$conf.int[1,4],
          m4_fds$conf.int[1,4], m4_ss_coh$conf.int[1,4], m4_ss_raw$conf.int[1,4]),
  P = c(m5_fds$coefficients[1,5], m5_ss$coefficients[1,5], m5_raw$coefficients[1,5],
        m4_fds$coefficients[1,5], m4_ss_coh$coefficients[1,5], m4_ss_raw$coefficients[1,5])
)
write.csv(rows, "d:/Users/31675/Desktop/铁死亡肺腺癌/LUAD_FerroAxis/results/v8_singlesample_audit/V8_SingleSample_GEO_Survival.csv", row.names = FALSE)
for (i in seq_len(nrow(rows))) {
  r <- rows[i, ]
  cat(sprintf("%-38s N=%4d Ev=%3d HR=%.3f (%.2f-%.2f) P=%.4g\n", r$Model, r$N, r$Events, r$HR, r$L95, r$U95, r$P))
}
