# BMTRY-743 project 1
# Yao Xin
# 10-05-2026
# reproduce fig and table from: 
# Ge et. al. (2017) Phenome-wide heritability analysis of the UK Biobank. PLOS Genetics, 13(4), e1006711. 


## ---------------------------- source 01 and 02------------------------------
# run class demonstration code 
# source(gwas_demo_pipeline.R)
# source(02_heritability_estimation.R)

dir_result <- file.path('/Users/catherine/Library/CloudStorage/GoogleDrive-catherinespicy@gmail.com/My Drive/00 Catherine Study/!MUSC/classes/BIOINFO/GWAS/results')
dir_result_h <- file.path('/Users/catherine/Library/CloudStorage/GoogleDrive-catherinespicy@gmail.com/My Drive/00 Catherine Study/!MUSC/classes/BIOINFO/GWAS/results_heritability')

### inspect
heritability_results <- read.csv(file = file.path(dir_result_h, "snp_heritability_estimates.csv"), check.names = FALSE)

# =========Heritability objects for both phenotypes ============
# 02.R fitted only quantitative_trait. Repeat the same REML fits for
# case_status, reusing 02.R's GRM (K) and covariate matrices, which do not
# depend on the trait. Results are stored per trait in one list.

run_h2 <- function(trait) {
  y_t <- pheno[[trait]]
  fit_no_pc <- fit_grm_reml(y_t, X_no_pc, K)
  fit_pc    <- fit_grm_reml(y_t, X_with_pc, K)
  list(
    y = y_t,
    fit_no_pc = fit_no_pc,
    fit_pc = fit_pc,
    heritability_results = data.frame(          # same layout as 02.R's table
      trait = trait,
      model = c("Age + sex + batch", "Age + sex + batch + PC1"),
      h2_SNP = c(fit_no_pc$h2, fit_pc$h2),
      profile_CI_low  = c(fit_no_pc$profile_ci[1], fit_pc$profile_ci[1]),
      profile_CI_high = c(fit_no_pc$profile_ci[2], fit_pc$profile_ci[2]),
      sigma_g2 = c(fit_no_pc$sigma_g2, fit_pc$sigma_g2),
      sigma_e2 = c(fit_no_pc$sigma_e2, fit_pc$sigma_e2)
    )
  )
}

h2_by_trait <- lapply(c(quantitative_trait = "quantitative_trait",
                        case_status = "case_status"), run_h2)

all_heritability_results <- do.call(rbind,
                     lapply(h2_by_trait, `[[`, "heritability_results"))
print(all_heritability_results, digits = 3, row.names = FALSE)

#  REPRODUCING RESULT ------ 
##   Table 1 #### 
# TABLE 1 — SNP heritability of the simulated phenotypes, in the format of
# Table 1 in Ge et al. (2017) PLoS Genet 13(4): e1006711
#
#   Table 1A: covariates = age + sex + batch            (no ancestry PCs)
#   Table 1B: covariates = age + sex + batch + PC(s)     (ancestry-adjusted)

TABLE_DIR <- file.path(PROJECT_DIR, "results_heritability")
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)
TRAITS <- c(quantitative_trait = "continuous", case_status = "binary")

table1_row <- function(trait, model = c("fit_no_pc", "fit_pc")) {
  model <- match.arg(model)
  res <- h2_by_trait[[trait]]
  fit <- res[[model]]
  type <- TRAITS[[trait]]
  data.frame(
    Phenotype = trait,
    Type = type,
    N = sum(!is.na(res$y)),
    Prev = if (type == "binary") sprintf("%.2f%%", 100 * mean(res$y, na.rm = TRUE)) else "NA",
    h2 = round(fit$h2, 3),
    CI_95 = sprintf("%.3f-%.3f", fit$profile_ci[1], fit$profile_ci[2])
  )
}

make_table <- function(model) {
  out <- do.call(rbind, lapply(names(TRAITS), table1_row, model = model))
  rownames(out) <- NULL
  out
}

table1A <- make_table("fit_no_pc")
table1B <- make_table("fit_pc")

pc_cols <- grep("^PC", colnames(X_with_pc), value = TRUE)

cat("\nTable 1A. SNP heritability (REML), adjusted for age, sex and batch\n")
print(table1A, row.names = FALSE)

cat(sprintf("\nTable 1B. SNP heritability (REML), adjusted for age, sex, batch and %s\n",
            paste(pc_cols, collapse = ", ")))
print(table1B, row.names = FALSE)

cat("\nCI_95: 95% profile-likelihood confidence interval from REML.",
    "\ncase_status: h2 on the observed 0/1 scale (not converted to liability scale).\n")

write.csv(table1A, file.path(TABLE_DIR, "table1A_no_pc.csv"), row.names = FALSE)
write.csv(table1B, file.path(TABLE_DIR, "table1B_with_pc.csv"), row.names = FALSE)


## Fig 2: h2 in females vs males, with CI  #####

# building stratified models for x1 and x2 
SEX_LEVELS <- sort(unique(as.character(pheno$sex)))   # "Female", "Male"

### Stratified models (with PCs) ----------------------
# Covariates for one stratum: X_with_pc restricted to its rows
stratum_X <- function(idx) {
  X <- X_with_pc[idx, , drop = FALSE]
  X[, qr(X)$pivot[seq_len(qr(X)$rank)], drop = FALSE]
    # drop the 1 col that is all 0 
}

fit_sex_stratum <- function(trait, sex) {
  # filter out correct idx
  idx <- which(as.character(pheno$sex) == sex & !is.na(pheno[[trait]]))
  # fit grm_reml 
  fit <- fit_grm_reml(pheno[[trait]][idx], 
                      stratum_X(idx), 
                      K[idx, idx])
  data.frame(trait = trait, sex = sex, N = length(idx),
             h2_SNP = fit$h2,
             profile_CI_low = fit$profile_ci[1],
             profile_CI_high = fit$profile_ci[2])
}

h2_by_sex <- do.call(rbind, lapply(names(TRAITS), function(tr) {
  do.call(rbind, lapply(SEX_LEVELS, function(s) fit_sex_stratum(tr, s)))
}))
rownames(h2_by_sex) <- NULL

print(h2_by_sex, digits = 3, row.names = FALSE)
# write.csv(h2_by_sex, file.path(FIG_DIR, "fig2_h2_by_sex.csv"), row.names = FALSE)

### plot fig2 ---------------------------------------

# one "I"-shaped interval per sex at each phenotype,
# dot marks the REML estimate
SEX_LEVELS <- sort(unique(as.character(pheno$sex)))   # "Female", "Male"
SEX_COLORS <- c(Female = "#d55e00", Male = "#3360b5")
SEX_OFFSET <- c(Female = -0.06, Male = 0.06)   # small nudge so overlapping CIs stay visible

trait_x <- match(h2_by_sex$trait, names(TRAITS))
x <- trait_x + SEX_OFFSET[h2_by_sex$sex]
col <- SEX_COLORS[h2_by_sex$sex]

png(file.path(TABLE_DIR, "fig2_h2_by_sex.png"), width = 1000, height = 900, res = 180)
par(mar = c(8, 5, 2, 1), bg = "white", col.axis = "gray30", col.lab = "gray20", fg = "gray40")
plot(NA, xlim = c(0.5, length(TRAITS) + 0.5), ylim = c(0, 1),
     xaxs = "i", yaxs = "i", xaxt = "n", las = 1, xlab = "", ylab = "Heritability")
axis(1, at = seq_along(TRAITS), labels = FALSE, tcl = 0.4)
axis(3, at = seq_along(TRAITS), labels = FALSE, tcl = 0.4)
axis(4, labels = FALSE, tcl = 0.4)
text(seq_along(TRAITS), par("usr")[3] - 0.04, labels = names(TRAITS),
      adj = c(1, 1), xpd = TRUE, col = "gray30")
arrows(x, h2_by_sex$profile_CI_low, x, h2_by_sex$profile_CI_high,
       angle = 90, code = 3, length = 0.07, lwd = 2.5, col = col)
points(x, h2_by_sex$h2_SNP, pch = 19, cex = 0.7, col = col)
legend("bottomleft", legend = SEX_LEVELS, col = SEX_COLORS[SEX_LEVELS], lwd = 6,
       bty = "n", inset = c(0.04, 0.04), seg.len = 1.5, text.col = "gray20")

dev.off()

cat("Saved fig2_h2_by_sex.png and fig2_h2_by_sex.csv to", normalizePath(TABLE_DIR), "\n")



##   Fig 3A: h2 in sliding age windows, with CI ####

# Sliding age windows from 25 to 85: 20 years wide, moving 10 years at a time
# (25-44, 35-54, 45-64, 55-74, 65-85). In each window and for each trait, h2 is
# refit with 02.R's fit_grm_reml(), adjusting for the PC-adjusted covariates

AGE_MIN <- 25
AGE_MAX <- 85
WINDOW  <- 20
STEP    <- 10
MIN_N   <- 50     # skip windows too small to fit

window_starts <- seq(AGE_MIN, AGE_MAX - WINDOW, by = STEP)   # 25 35 45 55 65


### fit a separate h2 for each window -----
# stratum_X same as above 

# function: refit per age window
fit_age_window <- function(trait, start) {
  end <- start + WINDOW
  in_window <- pheno$age >= start &
    (pheno$age < end | (end == AGE_MAX & pheno$age <= end))   # last window keeps 85
  idx <- which(in_window & !is.na(pheno[[trait]]))
  out <- data.frame(trait = trait,
                    window = sprintf("%d-%d", start, ifelse(end == AGE_MAX, end, end - 1)),
                    age_mid = start + WINDOW / 2, N = length(idx),
                    h2_SNP = NA_real_, profile_CI_low = NA_real_,
                    profile_CI_high = NA_real_)
  if (length(idx) < MIN_N) return(out)
  fit <- fit_grm_reml(pheno[[trait]][idx], stratum_X(idx), K[idx, idx])
  out$h2_SNP <- fit$h2
  out$profile_CI_low <- fit$profile_ci[1]
  out$profile_CI_high <- fit$profile_ci[2]
  out
}

h2_by_age <- do.call(rbind, lapply(names(TRAITS), function(tr) {
  do.call(rbind, lapply(window_starts, function(a) fit_age_window(tr, a)))
}))
rownames(h2_by_age) <- NULL

print(h2_by_age, digits = 3, row.names = FALSE)
# write.csv(h2_by_age, file.path(FIG_DIR, "fig3A_h2_by_age.csv"), row.names = FALSE)

h2_by_age$N
round(h2_by_age$profile_CI_low,2)
round(h2_by_age$h2_SNP,2)

### plot fig3 ----
LINE_COL <- "#3360b5"
BAND_COL <- adjustcolor("#9A9CC8", alpha.f = 0.45)

png(file.path(TABLE_DIR, "fig3A_h2_by_age.png"),
    width = 900 * length(TRAITS), height = 900, res = 180)
par(mfrow = c(1, length(TRAITS)), mar = c(6, 5, 3, 1),
    bg = "white", col.axis = "gray30", col.lab = "gray20", fg = "gray40")

for (tr in names(TRAITS)) {
  d <- h2_by_age[h2_by_age$trait == tr & !is.na(h2_by_age$h2_SNP), ]
  plot(NA, xlim = range(h2_by_age$age_mid) + c(-5, 5), ylim = c(0, 1), xaxt = "n", las = 1,
       xlab = "", ylab = "Heritability",
       main = tr, font.main = 1, cex.main = 1.2)
  axis(1, at = d$age_mid, labels = sprintf("%s\nN=%d", d$window, d$N),
       tcl = 0.4, cex.axis = 0.75, padj = 0.5)
  mtext("Age window (years)", side = 1, line = 4.3, col = "gray20")
  polygon(c(d$age_mid, rev(d$age_mid)),
          c(d$profile_CI_low, rev(d$profile_CI_high)),
          col = BAND_COL, border = NA)
  lines(d$age_mid, d$h2_SNP, col = LINE_COL, lwd = 2)
  points(d$age_mid, d$h2_SNP, col = LINE_COL, pch = 19, cex = 0.6)
}
dev.off()

cat("Saved fig3A_h2_by_age.png and fig3A_h2_by_age.csv to", normalizePath(FIG_DIR), "\n")


## Fig new: h2 in groups -----
### stratified models by self reported group 
# plot vs. groups of self-reported-group 
GRP_LEVELS <- sort(unique(as.character(pheno$self_report_group)))   # "Female", "Male"

fit_grp_stratum <- function(trait, grp) {
  # filter out correct idx
  idx <- which(as.character(pheno$self_report_group) == grp & 
                 !is.na(pheno[[trait]]))
  # fit grm_reml 
  fit <- fit_grm_reml(pheno[[trait]][idx], 
                      stratum_X(idx), 
                      K[idx, idx])
  data.frame(trait = trait, group = grp, N = length(idx),
             h2_SNP = fit$h2,
             profile_CI_low = fit$profile_ci[1],
             profile_CI_high = fit$profile_ci[2])
}

h2_by_grp <- do.call(rbind, lapply(names(TRAITS), function(tr) {
  do.call(rbind, lapply(GRP_LEVELS, function(s) fit_grp_stratum(tr, s)))
}))
rownames(h2_by_grp) <- NULL

print(h2_by_grp, digits = 3, row.names = FALSE)


### plot fig 4 ------

# one "I"-shaped interval per sex at each phenotype,
# dot marks the REML estimate
GRP_LEVELS <- sort(unique(as.character(pheno$self_report_group)))   # "Female", "Male"
GRP_COLORS <- c("Group_A" = "#f4b942", "Group_B" = "green4")
GRP_OFFSET <- c("Group_A" = -0.06, "Group_B" = 0.06)   # small nudge so overlapping CIs stay visible

trait_x <- match(h2_by_grp$trait, names(TRAITS))
x <- trait_x + GRP_OFFSET[h2_by_grp$group]
col <- GRP_COLORS[h2_by_grp$group]

png(file.path(TABLE_DIR, "fig4_h2_by_grp.png"), width = 1000, height = 900, res = 180)
par(mar = c(8, 5, 2, 1), bg = "white", col.axis = "gray30", col.lab = "gray20", fg = "gray40")
plot(NA, xlim = c(0.5, length(TRAITS) + 0.5), ylim = c(0, 1),
     xaxs = "i", yaxs = "i", xaxt = "n", las = 1, xlab = "", ylab = "Heritability")
axis(1, at = seq_along(TRAITS), labels = FALSE, tcl = 0.4)
axis(3, at = seq_along(TRAITS), labels = FALSE, tcl = 0.4)
axis(4, labels = FALSE, tcl = 0.4)
text(seq_along(TRAITS), par("usr")[3] - 0.04, labels = names(TRAITS),
     adj = c(1, 1), xpd = TRUE, col = "gray30")
arrows(x, h2_by_grp$profile_CI_low, x, h2_by_grp$profile_CI_high,
       angle = 90, code = 3, length = 0.07, lwd = 2.5, col = col)
points(x, h2_by_grp$h2_SNP, pch = 19, cex = 0.7, col = col)
legend("bottomleft", legend = GRP_LEVELS, col = GRP_COLORS[GRP_LEVELS], lwd = 6,
       bty = "n", inset = c(0.04, 0.04), seg.len = 1.5, text.col = "gray20")

dev.off()




