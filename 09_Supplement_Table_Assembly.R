################################################################################
##################### SUPPLEMENT TABLE ASSEMBLY ###############################
################################################################################
# Author: Carina Berlingeri
# Purpose: pure table-formatting/consolidation -- no model fitting happens
# here. Every model below is already fit and cached (.rds) by
# 05_Main_Models_And_Figures.R or 06_Supplementary_Models_And_Figures.R; this script just
# reads them and builds clean, consistently-formatted reference tables, all
# in one place. Some content here duplicates a table that already exists
# elsewhere (by design, for convenience -- not a sign anything is wrong).
#
# Conventions applied uniformly: p-values never shown in scientific notation
# (formatted via fmt_p: "<0.001" or a 3-decimal string); survival models show
# OR (exponentiated) with Marginal/Conditional R2 appended; recruitment
# (clogit) models show OR with Concordance appended (no R2 -- clogit has none).

# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
dir.create(file.path(project_root, "data", "pipeline_outputs", "05_Supplements"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(project_root, "data", "pipeline_outputs", "05_Supplements"))
main_dir <- file.path(project_root, "data", "pipeline_outputs", "04_Main_models_and_figures")
supp_dir <- file.path(project_root, "data", "pipeline_outputs", "05_Supplements")

library(dplyr)
library(tibble)
library(broom.mixed)
library(broom)
library(performance)
library(writexl)
library(readxl)
library(survival)

fmt_p <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", formatC(round(p, 3), format = "f", digits = 3)))

build_table_lmer_glmer <- function(model, is_binomial) {
  td <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE, conf.method = "Wald", exponentiate = is_binomial)
  has_df <- "df" %in% names(td)
  out <- td %>%
    mutate(DF = if (has_df) df else NA_real_, `Stat type` = if (has_df) "t" else "z") %>%
    select(term, estimate, conf.low, conf.high, DF, statistic, p.value, `Stat type`) %>%
    rename(Term = term, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high, Statistic = statistic, `P-value` = p.value)
  names(out)[names(out) == "estimate"] <- if (is_binomial) "OR" else "Estimate"
  out$`P-value` <- fmt_p(out$`P-value`)
  r2 <- r2_nakagawa(model)
  est_col <- if (is_binomial) "OR" else "Estimate"
  extra <- tibble(Term = c("Marginal R2", "Conditional R2"))
  extra[[est_col]] <- c(signif(r2$R2_marginal, 3), signif(r2$R2_conditional, 3))
  bind_rows(out, extra)
}

build_table_clogit <- function(model) {
  out <- tidy(model, exponentiate = TRUE, conf.int = TRUE) %>%
    select(term, estimate, conf.low, conf.high, p.value) %>%
    rename(Term = term, OR = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high, `P-value` = p.value)
  out$`P-value` <- fmt_p(out$`P-value`)
  conc <- unname(model$concordance["concordance"])
  bind_rows(out, tibble(Term = "Concordance", OR = signif(conc, 4)))
}

################################################################################
######### FILE 1: TOTAL NCI #####################################################
################################################################################

# Summary (AM/EcM own-slope + contrast, all with p-values) already exists as
# its own sheet in Table_TotalNCI_SUPP_10_05_26.xlsx -- copy-through rather
# than recomputing, same pattern used for radius sensitivity/quadrat-level.
totalnci_summary <- as.data.frame(read_excel(file.path(supp_dir, "Table_TotalNCI_SUPP_10_05_26.xlsx"), sheet = "Summary"))

write_xlsx(
  list(
    Summary     = totalnci_summary,
    Growth      = build_table_lmer_glmer(readRDS(file.path(supp_dir, "m_rgr_totalNCI_SUPP_10_05_26.rds")), is_binomial = FALSE),
    Survival    = build_table_lmer_glmer(readRDS(file.path(supp_dir, "m_surv_totalNCI_SUPP_10_05_26.rds")), is_binomial = TRUE),
    Recruitment = build_table_clogit(readRDS(file.path(supp_dir, "m_rec_totalNCI_SUPP_10_05_26.rds")))
  ),
  path = "Table_TotalNCI_Assembly_v1.xlsx"
)
cat("Saved Table_TotalNCI_Assembly_v1.xlsx (4 tabs)\n")

################################################################################
######### FILE 2: MAIN COMPOSITION MODELS (heterospecific/overall/conspecific) #
################################################################################

write_xlsx(
  list(
    Growth_Heterospecific      = build_table_lmer_glmer(readRDS(file.path(main_dir, "m_rgr_het_MAIN_v1.rds")), FALSE),
    Growth_Overall             = build_table_lmer_glmer(readRDS(file.path(main_dir, "m_rgr_overall_MAIN_v1.rds")), FALSE),
    Growth_Conspecific         = build_table_lmer_glmer(readRDS(file.path(main_dir, "m_rgr_consp_MAIN_v1.rds")), FALSE),
    Survival_Heterospecific    = build_table_lmer_glmer(readRDS(file.path(main_dir, "m_surv_het_MAIN_v1.rds")), TRUE),
    Survival_Overall           = build_table_lmer_glmer(readRDS(file.path(main_dir, "m_surv_overall_MAIN_v1.rds")), TRUE),
    Survival_Conspecific       = build_table_lmer_glmer(readRDS(file.path(main_dir, "m_surv_consp_MAIN_v1.rds")), TRUE),
    Recruitment_Heterospecific = build_table_clogit(readRDS(file.path(main_dir, "m_rec_het_MAIN_v1.rds"))),
    Recruitment_Overall        = build_table_clogit(readRDS(file.path(main_dir, "m_rec_overall_MAIN_v1.rds"))),
    Recruitment_Conspecific    = build_table_clogit(readRDS(file.path(main_dir, "m_rec_consp_MAIN_v1.rds")))
  ),
  path = "Table_MainComposition_Assembly_v1.xlsx"
)
cat("Saved Table_MainComposition_Assembly_v1.xlsx (9 tabs)\n")

################################################################################
######### FILE 3: JOINT MODEL (full coefficient tables + contrast summary) #####
################################################################################

joint_contrasts <- read.csv(file.path(main_dir, "Table_JointComponentContrasts_AllDemography_MAIN_v2.csv")) %>%
  mutate(p_value = fmt_p(p_value))

write_xlsx(
  list(
    Growth           = build_table_lmer_glmer(readRDS(file.path(main_dir, "m_rgr_jointpct_MAIN_v1.rds")), FALSE),
    Survival         = build_table_lmer_glmer(readRDS(file.path(main_dir, "m_surv_jointpct_MAIN_v1.rds")), TRUE),
    Recruitment      = build_table_clogit(readRDS(file.path(main_dir, "m_rec_jointpct_MAIN_v1.rds"))),
    Contrast_Summary = joint_contrasts
  ),
  path = "Table_JointModel_Assembly_v1.xlsx"
)
cat("Saved Table_JointModel_Assembly_v1.xlsx (4 tabs)\n")

################################################################################
######### FILE 4: MAIN-FIGURE ENV-MOD (4 variables x 3 vital rates) ############
################################################################################

envmod_main_models <- list(
  env_N_min_total  = list(g = "m_envmod_within_Nmin.rds",   s = "m_envmod_surv_within_env_N_min_total.rds",       r = "m_envmod_recruit_within_env_N_min_total.rds"),
  env_P            = list(g = "m_envmod_within_P.rds",      s = "m_envmod_surv_within_env_P.rds",                 r = "m_envmod_recruit_within_env_P.rds"),
  site_aet         = list(g = "m_envmod_between_aet.rds",   s = "m_envmod_surv_between_site_aet.rds",             r = "m_envmod_recruit_between_site_aet.rds"),
  site_mean_N_0_30 = list(g = "m_envmod_between_siteN.rds", s = "m_envmod_surv_between_site_mean_N_0_30.rds",     r = "m_envmod_recruit_between_site_mean_N_0_30.rds")
)

envmod_main_sheets <- list()
for (vname in names(envmod_main_models)) {
  f <- envmod_main_models[[vname]]
  envmod_main_sheets[[paste0(vname, "_growth")]]      <- build_table_lmer_glmer(readRDS(file.path(main_dir, f$g)), FALSE)
  envmod_main_sheets[[paste0(vname, "_survival")]]    <- build_table_lmer_glmer(readRDS(file.path(main_dir, f$s)), TRUE)
  envmod_main_sheets[[paste0(vname, "_recruitment")]] <- build_table_clogit(readRDS(file.path(main_dir, f$r)))
}

write_xlsx(envmod_main_sheets, path = "Table_EnvModMain_Assembly_v1.xlsx")
cat("Saved Table_EnvModMain_Assembly_v1.xlsx (12 tabs)\n")

################################################################################
######### FILE 5: ADDITIONAL ENV-MOD VARIABLES (triple-interaction only) #######
################################################################################

envmod_additional <- as.data.frame(read_excel(file.path(supp_dir, "Table_EnvMod_TripleInteraction_Additional_SUPP.xlsx")))

write_xlsx(list(TripleInteraction_Additional = envmod_additional), path = "Table_EnvModAdditional_Assembly_v1.xlsx")
cat("Saved Table_EnvModAdditional_Assembly_v1.xlsx (1 tab)\n")

################################################################################
######### FILE 6: CLADE ROBUSTNESS (angio/gymno covariate, angiosperm-only) ####
################################################################################

# Summary (AM/EcM own mycpercnci.10 slope + contrast, all with p-values)
# already exists as its own sheet in Table_CladeRobustness_SUPP_10_05_26.xlsx.
clade_summary <- as.data.frame(read_excel(file.path(supp_dir, "Table_CladeRobustness_SUPP_10_05_26.xlsx"), sheet = "Summary"))

write_xlsx(
  list(
    Summary                = clade_summary,
    Angio_Gymno_Neighbor   = build_table_lmer_glmer(readRDS(file.path(supp_dir, "m_rgr_angio_gymno_neighbor_SUPP_10_05_26.rds")), FALSE),
    Angiosperm_Only_Subset = build_table_lmer_glmer(readRDS(file.path(supp_dir, "m_rgr_angiosperm_only_SUPP_10_05_26.rds")), FALSE)
  ),
  path = "Table_CladeRobustness_Assembly_v1.xlsx"
)
cat("Saved Table_CladeRobustness_Assembly_v1.xlsx (3 tabs)\n")

################################################################################
######### FILE 7: RADIUS SENSITIVITY (growth/survival/recruitment) #############
################################################################################
# Straight copy-through -- this table's structure (AIC/BIC/logLik by radius,
# not a single model's coefficients) doesn't fit the build_table_* helpers
# above, and it's already correctly formatted (fmt_p-equivalent handling was
# applied when it was built in 06_Supplementary_Models_And_Figures.R). No model to call here -- the
# radius-by-radius comparison IS the table.

radius_sens_file <- file.path(supp_dir, "Table_RadiusSensitivity_SUPP_v1.xlsx")
radius_sheets <- setNames(
  lapply(excel_sheets(radius_sens_file), function(s) as.data.frame(read_excel(radius_sens_file, sheet = s))),
  excel_sheets(radius_sens_file)
)
write_xlsx(radius_sheets, path = "Table_RadiusSensitivity_Assembly_v1.xlsx")
cat("Saved Table_RadiusSensitivity_Assembly_v1.xlsx (", length(radius_sheets), "tabs)\n")

################################################################################
######### FILE 8: RECRUITMENT, QUADRAT-LEVEL ROBUSTNESS ########################
################################################################################
# Straight copy-through -- already built with R2 + fmt_p in 06_Supplementary_Models_And_Figures.R.

quadrat_file <- file.path(supp_dir, "Table_Recruitment_QuadratLevel_SUPP_10_07_26.xlsx")
quadrat_summary <- as.data.frame(read_excel(quadrat_file, sheet = "Summary"))
quadrat_tab <- as.data.frame(read_excel(quadrat_file, sheet = "Recruitment_QuadratLevel"))
write_xlsx(list(Summary = quadrat_summary, Recruitment_QuadratLevel = quadrat_tab), path = "Table_RecruitmentQuadratLevel_Assembly_v1.xlsx")
cat("Saved Table_RecruitmentQuadratLevel_Assembly_v1.xlsx (2 tabs)\n")

cat("\n\nALL 8 ASSEMBLY WORKBOOKS SAVED (38 tabs total). No models were refit -- all read from cache.\n")
