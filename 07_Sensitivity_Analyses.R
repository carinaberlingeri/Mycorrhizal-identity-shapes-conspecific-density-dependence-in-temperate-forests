################################################################################
##################### SENSITIVITY ANALYSES (exponent) #########################
################################################################################
# Author: Carina Berlingeri
# Purpose: NCI functional-form (exponent) sensitivity -- reads directly from
# 03_Individual_cleaning's real, current output (no manual copies, no
# scratchpad). Model fit + table together, same convention as every other
# real script in this pipeline. (Radius sensitivity, 5/10/15/20m, lives in
# 06_Supplementary_Models_And_Figures.R instead, alongside the rest of the supplementary robustness
# checks.)

# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
dir.create(file.path(project_root, "data", "pipeline_outputs", "06_Sensitivity_Analyses"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(project_root, "data", "pipeline_outputs", "06_Sensitivity_Analyses"))
cleaning_output_dir <- file.path(project_root, "data", "pipeline_outputs", "03_Individual_cleaning")

library(dplyr)
library(lme4)
library(lmerTest)
library(survival)
library(writexl)

fit_or_load <- function(path, fit_expr) {
  if (file.exists(path)) readRDS(path)
  else { m <- fit_expr; saveRDS(m, path); m }
}

all_tree_env <- read.csv(file.path(cleaning_output_dir, "all_tree_env_FINAL.csv"))
used_available_dat <- read.csv(file.path(cleaning_output_dir, "recruit_used_available_NCI_source_env.csv"))

# Manual delta-method AM/EcM slope+p extractor -- AM = main effect; EcM = main
# + interaction, SE from the full covariance (not naively summed). Same
# pattern used throughout this project's joint_contrast()-style code.
extract_am_ecm <- function(b, V, main_term, int_term) {
  est_am <- b[main_term]; se_am <- sqrt(V[main_term, main_term])
  est_ec <- b[main_term] + b[int_term]
  se_ec <- sqrt(V[main_term, main_term] + V[int_term, int_term] + 2 * V[main_term, int_term])
  p_am <- 2 * pnorm(-abs(est_am / se_am)); p_ec <- 2 * pnorm(-abs(est_ec / se_ec))
  data.frame(AM_est = unname(est_am), AM_p = unname(p_am), EcM_est = unname(est_ec), EcM_p = unname(p_ec))
}

################################################################################
######### NCI FUNCTIONAL-FORM (EXPONENT) SENSITIVITY ##########################
################################################################################
# Backs the Methods claim: "We confirmed that our main growth, survival, and
# recruitment findings were qualitatively robust to an alternative functional
# form, with two exceptions: the single-model AM recruitment effect reversed
# sign (Supplementary Table 40) and the AM growth CC-HH contrast became
# significant (Supplementary Table 41)." Two configs -- CURRENT
# (DBH^2/distance^2, i.e. alpha=2, beta=2, the published analysis) and
# alpha=1/beta=1. NCI's components can't
# be recomputed from the final per-tree CSV alone, so the alpha=1/beta=1
# config isn't a quick recompute here -- it needs its own full pipeline rerun:
# set nci_alpha <- 1 and nci_beta <- 1 in both 02_NCI_Calculation.R and
# 04_Edge_Filtering_And_Merge.R (currently 2/2 in both, matching CURRENT
# above) and rerun them end to end, writing to a separate copy of
# data/pipeline_outputs so the 2/2 outputs this script also depends on aren't
# overwritten. Point exp1_1_dir below at that rerun's own
# 03_Individual_cleaning folder.
# An earlier alpha=1.5/beta=1.5 config existed in an old, orphaned table
# (data/pipeline_outputs/Supplements/Table_ExponentSensitivity_SUPP_10_07_26.xlsx)
# but no underlying rerun for it exists anywhere in the repo (checked:
# ARCHIVE/, zipfiles/, project root) -- not reproducible, so dropped here
# rather than copied forward unverified.
#
# CURRENT-config models are loaded straight from the already-fitted/cached
# .rds files in 04_Main_models_and_figures (no refit);
# alpha=1/beta=1 models are fit fresh here, on the rerun's data, with the
# identical formulas/filters/covariates used throughout this project, and
# cached under this folder (06_Sensitivity_Analyses) so a second run is instant.

exp1_1_dir <- file.path(project_root, "..", "EXPONENT_1_1_RERUN", "data", "pipeline_outputs", "03_Individual_cleaning")
stopifnot(file.exists(file.path(exp1_1_dir, "all_tree_env_FINAL.csv")))
# ^ not included in this repo -- see the comment above for how to regenerate it

main_models_dir <- "../04_Main_models_and_figures"

## ---- shared data-prep builders (parameterized on the source tree_env / used-available frames, so CURRENT and the rerun share one code path) ----

build_het_data <- function(tree_df) {
  base <- tree_df %>%
    mutate(
      myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
      myco = factor(myco, levels = c("AM", "EcM")),
      site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
      log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
    )
  rgr <- base %>% mutate(surv = NA) %>%
    filter(myco %in% c("AM", "EcM"), alive1 == 1, alive2 == 1, !is.na(rgr), rgr >= 0,
           !is.na(nci.conmycdiffspp.10), !is.na(consppercnci.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
           !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
           !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade))
  surv <- base %>% mutate(surv = ifelse(mort == 1, 0, 1)) %>%
    filter(myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
           !is.na(nci.conmycdiffspp.10), !is.na(consppercnci.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
           !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
           !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade))
  list(rgr = rgr, surv = surv)
}

build_rec_data <- function(used_avail_df) {
  dat_rec <- used_avail_df %>%
    mutate(
      focal_myco = case_when(candidate_myco == "ECM" ~ "EcM", candidate_myco == "AM" ~ "AM", TRUE ~ NA_character_),
      focal_myco = factor(focal_myco, levels = c("AM", "EcM")),
      l_source = log1p(source_consp_stems_10_30)
    ) %>%
    filter(!is.na(focal_myco))
  dat_rec %>%
    mutate(
      hetperc_equiv = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (cmhsNCI.10 / NCI.10) * 100),
      consperc_equiv = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (conspNCI.10 / NCI.10) * 100)
    ) %>%
    filter(!is.na(hetperc_equiv))
}

## ---- het-slope extractor (shared across growth/survival) ----
het_slope_row <- function(config_label, m, n) {
  b <- fixef(m); V <- as.matrix(vcov(m)); nm <- names(b)
  main_term <- nm[grepl("nci.conmycdiffspp.10", nm, fixed = TRUE) & !grepl(":", nm)]
  int_term  <- nm[grepl("nci.conmycdiffspp.10", nm, fixed = TRUE) & grepl(":", nm)]
  cbind(data.frame(config = config_label, n = n, AIC = AIC(m)), extract_am_ecm(b, V, main_term, int_term))
}

## ---- joint-contrast helper (same logic as 05_Main_Models_And_Figures.R's joint_contrast(), reproduced here so this script stays self-contained) ----
joint_contrast_sens <- function(model, weights_am, weights_ec, label, is_clogit = FALSE) {
  b <- if (is_clogit) { bb <- coef(model); bb[is.na(bb)] <- 0; bb } else fixef(model)
  V <- as.matrix(vcov(model)); nm <- names(b)
  w_am <- setNames(numeric(length(b)), nm); w_am[names(weights_am)] <- unlist(weights_am)
  w_ec <- setNames(numeric(length(b)), nm); w_ec[names(weights_ec)] <- unlist(weights_ec)
  est_am <- sum(w_am * b); se_am <- sqrt(as.numeric(t(w_am) %*% V %*% w_am))
  est_ec <- sum(w_ec * b); se_ec <- sqrt(as.numeric(t(w_ec) %*% V %*% w_ec))
  data.frame(
    contrast_code = label, myco = c("AM", "EcM"), estimate = c(est_am, est_ec), SE = c(se_am, se_ec),
    p = c(2*pnorm(-abs(est_am/se_am)), 2*pnorm(-abs(est_ec/se_ec)))
  )
}

build_joint_contrasts <- function(config_label, m_rgr, m_surv, m_rec, sd_cmhs_g, sd_consp_g, sd_cmhs_s, sd_consp_s) {
  mk <- function(m, sd_cmhs, sd_consp, is_clogit, cmhs_main, consp_main, vr) {
    b <- if (is_clogit) coef(m) else fixef(m); nm <- names(b)
    cmhs_int  <- nm[grepl(if (is_clogit) "hetperc_equiv" else "nci.conmycdiffspp.10", nm, fixed = TRUE) &
                     grepl(if (is_clogit) "focal_mycoEcM" else "mycoEcM", nm, fixed = TRUE) &
                     !grepl(if (is_clogit) "consperc_equiv" else "consppercnci.10", nm, fixed = TRUE)]
    consp_int <- nm[grepl(if (is_clogit) "consperc_equiv" else "consppercnci.10", nm, fixed = TRUE) &
                     grepl(if (is_clogit) "focal_mycoEcM" else "mycoEcM", nm, fixed = TRUE)]
    stopifnot(length(cmhs_int) == 1, length(consp_int) == 1)
    hd <- joint_contrast_sens(m, setNames(list(1/sd_cmhs), cmhs_main), setNames(list(1/sd_cmhs, 1/sd_cmhs), c(cmhs_main, cmhs_int)), "H-D", is_clogit)
    cd <- joint_contrast_sens(m, setNames(list(1/sd_consp), consp_main), setNames(list(1/sd_consp, 1/sd_consp), c(consp_main, consp_int)), "C-D", is_clogit)
    ch <- joint_contrast_sens(m, setNames(list(1/sd_consp, -1/sd_cmhs), c(consp_main, cmhs_main)),
                               setNames(list(1/sd_consp, 1/sd_consp, -1/sd_cmhs, -1/sd_cmhs), c(consp_main, consp_int, cmhs_main, cmhs_int)), "C-H", is_clogit)
    bind_rows(hd, cd, ch) %>% mutate(vital_rate = vr, config = config_label, .before = 1)
  }
  bind_rows(
    mk(m_rgr,  sd_cmhs_g, sd_consp_g, FALSE, "scale(nci.conmycdiffspp.10)", "scale(consppercnci.10)", "growth"),
    mk(m_surv, sd_cmhs_s, sd_consp_s, FALSE, "scale(nci.conmycdiffspp.10)", "scale(consppercnci.10)", "survival"),
    mk(m_rec,  1, 1, TRUE, "hetperc_equiv", "consperc_equiv", "recruitment")
  )
}

fmt_p <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", formatC(round(p, 3), format = "f", digits = 3)))

################################################################################
## ---- CONFIG 1: CURRENT (alpha=2, beta=2) -- load cached, no refitting ----
################################################################################

m_rgr_het_cur  <- readRDS(file.path(main_models_dir, "m_rgr_het_MAIN_v1.rds"))
m_surv_het_cur <- readRDS(file.path(main_models_dir, "m_surv_het_MAIN_v1.rds"))
m_rec_het_cur  <- readRDS(file.path(main_models_dir, "m_rec_het_MAIN_v1.rds"))
m_rgr_joint_cur  <- readRDS(file.path(main_models_dir, "m_rgr_jointpct_MAIN_v1.rds"))
m_surv_joint_cur <- readRDS(file.path(main_models_dir, "m_surv_jointpct_MAIN_v1.rds"))
m_rec_joint_cur  <- readRDS(file.path(main_models_dir, "m_rec_jointpct_MAIN_v1.rds"))

cur_het <- build_het_data(all_tree_env)
cur_rec <- build_rec_data(used_available_dat)
sd_cmhs_g_cur  <- sd(cur_het$rgr$nci.conmycdiffspp.10, na.rm = TRUE)
sd_consp_g_cur <- sd(cur_het$rgr$consppercnci.10, na.rm = TRUE)
sd_cmhs_s_cur  <- sd(cur_het$surv$nci.conmycdiffspp.10, na.rm = TRUE)
sd_consp_s_cur <- sd(cur_het$surv$consppercnci.10, na.rm = TRUE)

################################################################################
## ---- CONFIG 2: alpha=1, beta=1 (full pipeline rerun) -- refit fresh ----
################################################################################

all_tree_env_exp11 <- read.csv(file.path(exp1_1_dir, "all_tree_env_FINAL.csv"))
used_available_dat_exp11 <- read.csv(file.path(exp1_1_dir, "recruit_used_available_NCI_source_env.csv"))

exp11_het <- build_het_data(all_tree_env_exp11)
exp11_rec <- build_rec_data(used_available_dat_exp11)

m_rgr_het_exp11 <- fit_or_load("m_rgr_het_EXP1_1_SENS.rds", lmer(
  rgr ~ scale(nci.conmycdiffspp.10) * myco + scale(log_NCI10) + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = exp11_het$rgr, REML = TRUE))

m_surv_het_exp11 <- fit_or_load("m_surv_het_EXP1_1_SENS.rds", glmer(
  surv ~ scale(nci.conmycdiffspp.10) * myco + scale(log_NCI10) + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = exp11_het$surv, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))

m_rec_het_exp11 <- fit_or_load("m_rec_het_EXP1_1_SENS.rds",
  clogit(used ~ l_source + hetperc_equiv + focal_myco:hetperc_equiv + strata(match_id), data = exp11_rec, method = "efron"))

m_rgr_joint_exp11 <- fit_or_load("m_rgr_joint_EXP1_1_SENS.rds", lmer(
  rgr ~ scale(consppercnci.10) * myco + scale(nci.conmycdiffspp.10) * myco + scale(log_NCI10) + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = exp11_het$rgr, REML = TRUE))

m_surv_joint_exp11 <- fit_or_load("m_surv_joint_EXP1_1_SENS.rds", glmer(
  surv ~ scale(consppercnci.10) * myco + scale(nci.conmycdiffspp.10) * myco + scale(log_NCI10) + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = exp11_het$surv, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))

m_rec_joint_exp11 <- fit_or_load("m_rec_joint_EXP1_1_SENS.rds",
  clogit(used ~ l_source + consperc_equiv + focal_myco:consperc_equiv + hetperc_equiv + focal_myco:hetperc_equiv + strata(match_id),
         data = exp11_rec, method = "efron"))

sd_cmhs_g_exp11  <- sd(exp11_het$rgr$nci.conmycdiffspp.10, na.rm = TRUE)
sd_consp_g_exp11 <- sd(exp11_het$rgr$consppercnci.10, na.rm = TRUE)
sd_cmhs_s_exp11  <- sd(exp11_het$surv$nci.conmycdiffspp.10, na.rm = TRUE)
sd_consp_s_exp11 <- sd(exp11_het$surv$consppercnci.10, na.rm = TRUE)

################################################################################
## ---- ASSEMBLE COMPARISON TABLES ----
################################################################################
# Growth/Survival/Recruitment sheets below: the single-term (het model only)
# AIC + AM/EcM slope comparison, 2,2 vs 1,1. Joint_Contrasts_sheet: the
# HC-HH/CC-HH/CC-HC contrasts for the joint model, 2,2 vs 1,1.

Growth_sheet <- bind_rows(
  het_slope_row("alpha2_beta2 (CURRENT)", m_rgr_het_cur, nobs(m_rgr_het_cur)),
  het_slope_row("alpha1_beta1", m_rgr_het_exp11, nobs(m_rgr_het_exp11))
) %>% mutate(delta_AIC = round(AIC - AIC[config == "alpha2_beta2 (CURRENT)"], 1), .after = AIC)

Survival_sheet <- bind_rows(
  het_slope_row("alpha2_beta2 (CURRENT)", m_surv_het_cur, nobs(m_surv_het_cur)),
  het_slope_row("alpha1_beta1", m_surv_het_exp11, nobs(m_surv_het_exp11))
) %>% mutate(delta_AIC = round(AIC - AIC[config == "alpha2_beta2 (CURRENT)"], 1), .after = AIC)

rec_slope_row <- function(config_label, m, n) {
  b <- coef(m); b[is.na(b)] <- 0; V <- as.matrix(vcov(m)); nm <- names(b)
  main_term <- "hetperc_equiv"; int_term <- nm[grepl("hetperc_equiv", nm, fixed = TRUE) & grepl("focal_mycoEcM", nm, fixed = TRUE)]
  cbind(data.frame(config = config_label, n = n, AIC = AIC(m)), extract_am_ecm(b, V, main_term, int_term))
}
Recruitment_sheet <- bind_rows(
  rec_slope_row("alpha2_beta2 (CURRENT)", m_rec_het_cur, nrow(cur_rec %>% filter(!is.na(hetperc_equiv)))),
  rec_slope_row("alpha1_beta1", m_rec_het_exp11, nrow(exp11_rec))
) %>% mutate(delta_AIC = round(AIC - AIC[config == "alpha2_beta2 (CURRENT)"], 1), .after = AIC)

Joint_Contrasts_sheet <- bind_rows(
  build_joint_contrasts("alpha2_beta2 (CURRENT)", m_rgr_joint_cur, m_surv_joint_cur, m_rec_joint_cur,
                        sd_cmhs_g_cur, sd_consp_g_cur, sd_cmhs_s_cur, sd_consp_s_cur),
  build_joint_contrasts("alpha1_beta1", m_rgr_joint_exp11, m_surv_joint_exp11, m_rec_joint_exp11,
                        sd_cmhs_g_exp11, sd_consp_g_exp11, sd_cmhs_s_exp11, sd_consp_s_exp11)
) %>% mutate(estimate = signif(estimate, 3), SE = signif(SE, 3), p = fmt_p(p))

write_xlsx(list(Growth = Growth_sheet, Survival = Survival_sheet, Recruitment = Recruitment_sheet,
                Joint_Contrasts = Joint_Contrasts_sheet),
           path = "Table_ExponentSensitivity_SUPP_v1.xlsx")
write.csv(Growth_sheet, "Table_ExponentSensitivity_Growth_SUPP_v1.csv", row.names = FALSE)
write.csv(Survival_sheet, "Table_ExponentSensitivity_Survival_SUPP_v1.csv", row.names = FALSE)
write.csv(Recruitment_sheet, "Table_ExponentSensitivity_Recruitment_SUPP_v1.csv", row.names = FALSE)
write.csv(Joint_Contrasts_sheet, "Table_ExponentSensitivity_JointContrasts_SUPP_v1.csv", row.names = FALSE)

cat("\n=== EXPONENT SENSITIVITY: saved Table_ExponentSensitivity_SUPP_v1.xlsx (4 sheets) ===\n")
cat("\n--- Growth ---\n"); print(Growth_sheet, digits = 4)
cat("\n--- Survival ---\n"); print(Survival_sheet, digits = 4)
cat("\n--- Recruitment (all 8 sites, not WindOnly) ---\n"); print(Recruitment_sheet, digits = 4)
cat("\n--- Joint_Contrasts ---\n"); print(Joint_Contrasts_sheet, digits = 4)
