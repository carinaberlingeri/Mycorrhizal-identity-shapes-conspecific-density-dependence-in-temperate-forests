################################################################################
##################### FINAL MAIN PAPER MODELS AND FIGURES ######################
################################################################################
# Author: Carina Berlingeri
# Purpose: growth, survival, and recruitment models + figures for the main
# paper -- three separate models per vital rate (not one joint model):
#   1. conmycorrhizal-heterospecific %  (nci.conmycdiffspp.10)
#   2. overall conmycorrhizal %         (mycpercnci.10)
#   3. conspecific %                    (consppercnci.10)
# same formulas, covariates, filters, scaling, and random effects across all three.
#
# growth response is the original rgr with the rgr >= 0 filter, not rgr_qc --
# the growth-QC flag only ever changed 21 modeled observations and didn't
# change any conclusion, so that stays its own separate sensitivity check,
# not part of the main models here.

# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
dir.create(file.path(project_root, "data", "pipeline_outputs", "04_Main_models_and_figures"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(project_root, "data", "pipeline_outputs", "04_Main_models_and_figures"))
cleaning_output_dir <- file.path(project_root, "data", "pipeline_outputs", "03_Individual_cleaning")

################################################################################
# PACKAGES
################################################################################

library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)

library(lme4)
library(lmerTest)
library(glmmTMB)
library(survival)

library(performance)
library(broom.mixed)
library(broom)
library(emmeans)

library(patchwork)
library(spdep)
library(bestNormalize)
library(ggrepel)
library(purrr)
library(scales)

library(gridExtra)
library(grid)

################################################################################
# DATA
################################################################################

all_tree_env <- read.csv(file.path(cleaning_output_dir, "all_tree_env_FINAL.csv")) # all sites trees w/ environmental data

################################################################################
# THEMES
################################################################################

presentation_theme <- theme_minimal(
  base_family = "Helvetica",
  base_size = 18
) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),

    axis.line = element_line(color = "black", linewidth = 0.8),

    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),

    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),

    strip.text = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),

    legend.position = "top"
  )

myco_colors <- c("AM" = "dodgerblue", "EcM" = "goldenrod")

# Smaller text than presentation_theme's defaults (base_size=18 was crowding
# axis titles into the next panel at 90mm/panel across a 3-panel row) --
# applied via `&` onto the assembled patchwork, not by editing
# presentation_theme itself, so the copied-over base theme stays faithful to
# the original template.
compact_theme <- theme(
  axis.title = element_text(size = 10),
  axis.text = element_text(size = 9),
  legend.title = element_text(size = 9),
  legend.text = element_text(size = 8),
  plot.margin = margin(5.5, 8, 14, 5.5),
  # plot.title (the "Growth"/"Survival"/"Recruitment" column headers, via
  # ggtitle() + title_theme further down) and plot.tag (the a/b/c panel
  # labels from plot_annotation(tag_levels = ...)) otherwise fall back to
  # presentation_theme's base_size = 18 defaults, which looks oversized next
  # to this theme's 8-10pt axis text/titles -- sized down here instead.
  plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
  plot.tag = element_text(size = 10, face = "bold")
)

# Fit once, cache to disk, reload on every subsequent run instead of
# refitting -- same "fit once" convention the original template already used
# (commented-out saveRDS() + readRDS() pairs). `fit_expr` is an unevaluated
# R expression (lazy-evaluated function argument), so it's never actually run
# when the cached file already exists.
fit_or_load <- function(path, fit_expr) {
  if (file.exists(path)) {
    cat("Loading cached model:", path, "\n")
    readRDS(path)
  } else {
    cat("Fitting model (no cache yet):", path, "\n")
    m <- fit_expr
    saveRDS(m, path)
    m
  }
}

# performance::check_collinearity() errors on the recruitment (clogit)
# environmental-modulation models specifically, because their formula's "*"
# expansion includes a bare `focal_myco` main-effect term whose coefficient
# is structurally NA -- myco is constant within every matched stratum (same
# reason species can't be a clogit random effect, see Methods), so that term
# is non-identifiable by construction, not a modeling error. performance's
# verbose-alert code chokes on the resulting NA. This wrapper reports that
# plainly instead of halting the script; the real predictors of interest
# (hetperc_equiv, the environmental variable, and their interactions) are
# unaffected and are the same predictors already checked cleanly in the
# matching growth/survival models for that variable.
check_collinearity_safe <- function(m, label = deparse(substitute(m))) {
  tryCatch(print(check_collinearity(m)), error = function(e) {
    cat("  [", label, ": VIF check unavailable -- clogit's non-identifiable",
        "myco main-effect term (NA coefficient, expected under the stratified",
        "design) trips a performance-package bug. See comment above",
        "check_collinearity_safe().]\n", sep = "")
  })
}

# Every check_collinearity()/check_overdispersion() call on the het/overall/
# consp/joint growth, survival, and recruitment models below (12 calls total)
# is what feeds the VIF/collinearity/dispersion diagnostics summary -- printed
# to console here, not assembled into its own table anywhere else in the repo.

################################################################################
################################### GROWTH ######################################
################################################################################

####################
## CONMYCORRHIZAL, HETEROSPECIFIC (fit first -- panel assembly order below is
## het / overall / consp, the row order I use throughout the rest of this
## project)
####################

rgr_all_het <- all_tree_env %>%
  mutate(
    myco = case_when(
      myco == "AM" ~ "AM",
      myco == "ECM" ~ "EcM",
      TRUE ~ NA_character_
    ),
    myco = factor(myco, levels = c("AM", "EcM")),
    site = factor(site),
    spp = factor(spp),
    latin = factor(latin),
    major_clade = factor(major_clade),
    log_dbh1 = log(dbh1),
    log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"),
    alive1 == 1,
    alive2 == 1,
    !is.na(rgr),
    rgr >= 0,
    !is.na(nci.conmycdiffspp.10),
    !is.na(NCI.10),
    !is.na(dbh1),
    dbh1 > 0,
    !is.na(env_pH),
    !is.na(env_elevation),
    !is.na(env_slope),
    !is.na(site),
    !is.na(spp),
    !is.na(latin),
    !is.na(major_clade)
  )

m_rgr_het <- fit_or_load("m_rgr_het_MAIN_v1.rds", lmer(
  rgr ~
    scale(nci.conmycdiffspp.10) * myco +
    scale(log_NCI10) +
    scale(log_dbh1) +
    major_clade +
    scale(env_pH) +
    scale(env_elevation) +
    scale(env_slope) +
    (1 | site) +
    (1 | latin),
  data = rgr_all_het,
  REML = TRUE
))

summary(m_rgr_het)
r2_nakagawa(m_rgr_het)
check_collinearity(m_rgr_het)

emtrends(m_rgr_het, pairwise ~ myco, var = "nci.conmycdiffspp.10")

grid_het <- seq(0, 100, length.out = 200)
meds_het <- list(
  log_NCI10 = median(rgr_all_het$log_NCI10, na.rm = TRUE),
  log_dbh1 = median(rgr_all_het$log_dbh1, na.rm = TRUE),
  env_pH = median(rgr_all_het$env_pH, na.rm = TRUE),
  env_elevation = median(rgr_all_het$env_elevation, na.rm = TRUE),
  env_slope = median(rgr_all_het$env_slope, na.rm = TRUE)
)
pred_all_rgr_het <- as.data.frame(
  emmeans(m_rgr_het, ~ nci.conmycdiffspp.10 | myco,
          at = c(list(nci.conmycdiffspp.10 = grid_het), meds_het),
          by = "myco", type = "response", data = rgr_all_het)
)

################################################################################
# EFFECT SIZE
################################################################################

AM_low_rgr_het <- pred_all_rgr_het %>% filter(myco == "AM") %>% slice_min(abs(nci.conmycdiffspp.10 - 0), n = 1)
AM_high_rgr_het <- pred_all_rgr_het %>% filter(myco == "AM") %>% slice_min(abs(nci.conmycdiffspp.10 - 100), n = 1)
EcM_low_rgr_het <- pred_all_rgr_het %>% filter(myco == "EcM") %>% slice_min(abs(nci.conmycdiffspp.10 - 0), n = 1)
EcM_high_rgr_het <- pred_all_rgr_het %>% filter(myco == "EcM") %>% slice_min(abs(nci.conmycdiffspp.10 - 100), n = 1)

slopes_rgr_het <- as.data.frame(emtrends(m_rgr_het, ~ myco, var = "nci.conmycdiffspp.10", data = rgr_all_het))
ratio_rgr_het <- abs(slopes_rgr_het$nci.conmycdiffspp.10.trend[slopes_rgr_het$myco == "EcM"]) /
  abs(slopes_rgr_het$nci.conmycdiffspp.10.trend[slopes_rgr_het$myco == "AM"])

effect_rgr_het <- tibble(
  guild = c("AM", "EcM"),
  r_low = c(AM_low_rgr_het$emmean, EcM_low_rgr_het$emmean),
  r_high = c(AM_high_rgr_het$emmean, EcM_high_rgr_het$emmean),
  abs_change = r_high - r_low,
  rel_change_pct = 100 * abs_change / r_low,
  AM_EcM_slope_ratio = round(ratio_rgr_het, 2)
)
effect_rgr_het
write.csv(effect_rgr_het, "Data_Growth_EffectSize_Heterospecific_MAIN_v1.csv", row.names = FALSE)

####################
## CONMYCORRHIZAL, OVERALL
####################

rgr_all <- all_tree_env %>%
  mutate(
    myco = case_when(
      myco == "AM" ~ "AM",
      myco == "ECM" ~ "EcM",
      TRUE ~ NA_character_
    ),
    myco = factor(myco, levels = c("AM", "EcM")),
    site = factor(site),
    spp = factor(spp),
    latin = factor(latin),
    major_clade = factor(major_clade),
    log_dbh1 = log(dbh1),
    log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"),
    alive1 == 1,
    alive2 == 1,
    !is.na(rgr),
    rgr >= 0,
    !is.na(mycpercnci.10),
    !is.na(NCI.10),
    !is.na(dbh1),
    dbh1 > 0,
    !is.na(env_pH),
    !is.na(env_elevation),
    !is.na(env_slope),
    !is.na(site),
    !is.na(spp),
    !is.na(latin),
    !is.na(major_clade)
  )

m_rgr <- fit_or_load("m_rgr_overall_MAIN_v1.rds", lmer(
  rgr ~
    scale(mycpercnci.10) * myco +
    scale(log_NCI10) +
    scale(log_dbh1) +
    major_clade +
    scale(env_pH) +
    scale(env_elevation) +
    scale(env_slope) +
    (1 | site) +
    (1 | latin),
  data = rgr_all,
  REML = TRUE
))

summary(m_rgr)
r2_nakagawa(m_rgr)
check_collinearity(m_rgr)

emtrends(m_rgr, pairwise ~ myco, var = "mycpercnci.10")

grid_all <- seq(0, 100, length.out = 200)
meds_all <- list(
  log_NCI10 = median(rgr_all$log_NCI10, na.rm = TRUE),
  log_dbh1 = median(rgr_all$log_dbh1, na.rm = TRUE),
  env_pH = median(rgr_all$env_pH, na.rm = TRUE),
  env_elevation = median(rgr_all$env_elevation, na.rm = TRUE),
  env_slope = median(rgr_all$env_slope, na.rm = TRUE)
)
pred_all_rgr <- as.data.frame(
  emmeans(m_rgr, ~ mycpercnci.10 | myco,
          at = c(list(mycpercnci.10 = grid_all), meds_all),
          by = "myco", type = "response", data = rgr_all)
)

################################################################################
# EFFECT SIZE
################################################################################

AM_low_rgr_overall <- pred_all_rgr %>% filter(myco == "AM") %>% slice_min(abs(mycpercnci.10 - 0), n = 1)
AM_high_rgr_overall <- pred_all_rgr %>% filter(myco == "AM") %>% slice_min(abs(mycpercnci.10 - 100), n = 1)
EcM_low_rgr_overall <- pred_all_rgr %>% filter(myco == "EcM") %>% slice_min(abs(mycpercnci.10 - 0), n = 1)
EcM_high_rgr_overall <- pred_all_rgr %>% filter(myco == "EcM") %>% slice_min(abs(mycpercnci.10 - 100), n = 1)

slopes_rgr_overall <- as.data.frame(emtrends(m_rgr, ~ myco, var = "mycpercnci.10", data = rgr_all))
ratio_rgr_overall <- abs(slopes_rgr_overall$mycpercnci.10.trend[slopes_rgr_overall$myco == "EcM"]) /
  abs(slopes_rgr_overall$mycpercnci.10.trend[slopes_rgr_overall$myco == "AM"])

effect_rgr_overall <- tibble(
  guild = c("AM", "EcM"),
  r_low = c(AM_low_rgr_overall$emmean, EcM_low_rgr_overall$emmean),
  r_high = c(AM_high_rgr_overall$emmean, EcM_high_rgr_overall$emmean),
  abs_change = r_high - r_low,
  rel_change_pct = 100 * abs_change / r_low,
  AM_EcM_slope_ratio = round(ratio_rgr_overall, 2)
)
effect_rgr_overall
write.csv(effect_rgr_overall, "Data_Growth_EffectSize_Overall_MAIN_v1.csv", row.names = FALSE)

####################
## CONSPECIFIC
####################

rgr_all_consp <- all_tree_env %>%
  mutate(
    myco = case_when(
      myco == "AM" ~ "AM",
      myco == "ECM" ~ "EcM",
      TRUE ~ NA_character_
    ),
    myco = factor(myco, levels = c("AM", "EcM")),
    site = factor(site),
    spp = factor(spp),
    latin = factor(latin),
    major_clade = factor(major_clade),
    log_dbh1 = log(dbh1),
    log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"),
    alive1 == 1,
    alive2 == 1,
    !is.na(rgr),
    rgr >= 0,
    !is.na(consppercnci.10),
    !is.na(NCI.10),
    !is.na(dbh1),
    dbh1 > 0,
    !is.na(env_pH),
    !is.na(env_elevation),
    !is.na(env_slope),
    !is.na(site),
    !is.na(spp),
    !is.na(latin),
    !is.na(major_clade)
  )

m_rgr_consp <- fit_or_load("m_rgr_consp_MAIN_v1.rds", lmer(
  rgr ~
    scale(consppercnci.10) * myco +
    scale(log_NCI10) +
    scale(log_dbh1) +
    major_clade +
    scale(env_pH) +
    scale(env_elevation) +
    scale(env_slope) +
    (1 | site) +
    (1 | latin),
  data = rgr_all_consp,
  REML = TRUE
))

summary(m_rgr_consp)
r2_nakagawa(m_rgr_consp)
check_collinearity(m_rgr_consp)

emtrends(m_rgr_consp, pairwise ~ myco, var = "consppercnci.10")

grid_consp <- seq(0, 100, length.out = 200)
meds_consp <- list(
  log_NCI10 = median(rgr_all_consp$log_NCI10, na.rm = TRUE),
  log_dbh1 = median(rgr_all_consp$log_dbh1, na.rm = TRUE),
  env_pH = median(rgr_all_consp$env_pH, na.rm = TRUE),
  env_elevation = median(rgr_all_consp$env_elevation, na.rm = TRUE),
  env_slope = median(rgr_all_consp$env_slope, na.rm = TRUE)
)
pred_all_rgr_consp <- as.data.frame(
  emmeans(m_rgr_consp, ~ consppercnci.10 | myco,
          at = c(list(consppercnci.10 = grid_consp), meds_consp),
          by = "myco", type = "response")
)

################################################################################
# EFFECT SIZE
################################################################################

AM_low_rgr_consp <- pred_all_rgr_consp %>% filter(myco == "AM") %>% slice_min(abs(consppercnci.10 - 0), n = 1)
AM_high_rgr_consp <- pred_all_rgr_consp %>% filter(myco == "AM") %>% slice_min(abs(consppercnci.10 - 100), n = 1)
EcM_low_rgr_consp <- pred_all_rgr_consp %>% filter(myco == "EcM") %>% slice_min(abs(consppercnci.10 - 0), n = 1)
EcM_high_rgr_consp <- pred_all_rgr_consp %>% filter(myco == "EcM") %>% slice_min(abs(consppercnci.10 - 100), n = 1)

slopes_rgr_consp <- as.data.frame(emtrends(m_rgr_consp, ~ myco, var = "consppercnci.10"))
ratio_rgr_consp <- abs(slopes_rgr_consp$consppercnci.10.trend[slopes_rgr_consp$myco == "EcM"]) /
  abs(slopes_rgr_consp$consppercnci.10.trend[slopes_rgr_consp$myco == "AM"])

effect_rgr_consp <- tibble(
  guild = c("AM", "EcM"),
  r_low = c(AM_low_rgr_consp$emmean, EcM_low_rgr_consp$emmean),
  r_high = c(AM_high_rgr_consp$emmean, EcM_high_rgr_consp$emmean),
  abs_change = r_high - r_low,
  rel_change_pct = 100 * abs_change / r_low,
  AM_EcM_slope_ratio = round(ratio_rgr_consp, 2)
)
effect_rgr_consp
write.csv(effect_rgr_consp, "Data_Growth_EffectSize_Conspecific_MAIN_v1.csv", row.names = FALSE)

################################################################################
# MODEL TABLE
################################################################################

tab_rgr_consp <- tidy(m_rgr_consp, effects = "fixed", conf.int = TRUE, conf.method = "Wald") %>%
  select(term, estimate, conf.low, conf.high, df, statistic, p.value) %>%
  rename(Term = term, Estimate = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         DF = df, `t value` = statistic, `P-value` = p.value) %>%
  mutate(`P-value` = ifelse(`P-value` < 0.001, "<0.001", sprintf("%.3f", `P-value`)),
         across(c(Estimate, `Lower 95% CI`, `Upper 95% CI`), ~ signif(.x, 3)))
tab_rgr_consp

cat("Done: 3 separate growth models fit (het, overall, consp), predictions computed.\n")
cat("n: het =", nrow(rgr_all_het), " overall =", nrow(rgr_all), " consp =", nrow(rgr_all_consp), "\n")

################################################################################
######### FIGURE TYPE 2: PREDICTED + OBSERVED DATA POINTS #######################
######### this is Extended Data Fig. 9 (growth panels), not a main figure #####
################################################################################

set.seed(123)

rgr_all_het_plot <- rgr_all_het %>% group_by(myco) %>% sample_n(3000) %>% ungroup()
rgr_all_plot <- rgr_all %>% group_by(myco) %>% sample_n(3000) %>% ungroup()
rgr_all_consp_plot <- rgr_all_consp %>% group_by(myco) %>% sample_n(3000) %>% ungroup()

# the actual Extended Data Fig. 9 panels are built from these points/
# prediction-line CSVs in 08_Extended_Data_Figures.R -- not built
# as ggplot objects here.

data_withdata_points <- bind_rows(
  rgr_all_het_plot %>% transmute(model = "heterospecific", pct = nci.conmycdiffspp.10, myco, rgr),
  rgr_all_plot %>% transmute(model = "overall", pct = mycpercnci.10, myco, rgr),
  rgr_all_consp_plot %>% transmute(model = "conspecific", pct = consppercnci.10, myco, rgr)
)

# prediction line underneath the points above
data_absolute <- bind_rows(
  pred_all_rgr_het %>% transmute(model = "heterospecific", pct = nci.conmycdiffspp.10, myco, emmean, asymp.LCL, asymp.UCL),
  pred_all_rgr %>% transmute(model = "overall", pct = mycpercnci.10, myco, emmean, asymp.LCL, asymp.UCL),
  pred_all_rgr_consp %>% transmute(model = "conspecific", pct = consppercnci.10, myco, emmean, asymp.LCL, asymp.UCL)
)

write.csv(data_withdata_points, "Data_Growth_WithData_Points_MAIN_v1.csv", row.names = FALSE)
write.csv(data_absolute, "Data_Growth_WithData_PredictionLine_MAIN_v1.csv", row.names = FALSE)
cat("Saved growth's Extended Data Fig. 9 points/prediction-line CSVs\n")

################################################################################
######### FIGURE TYPE 4: MEDIAN-CENTERED, COVARIANCE-CORRECT CI ################
################################################################################
# Recreates the Fig_Combined_Main_Centered.pdf approach: predicted value at
# the MEDIAN observed composition% is subtracted from the prediction at every
# other grid point, for AM and EcM separately. The CI on that DIFFERENCE is
# computed via emmeans::contrast() (trt.vs.ctrl against the median grid
# point), which uses the model's full covariance matrix -- NOT two separately
# -computed CIs subtracted from each other. adjust="none" is set explicitly:
# emmeans defaults to a Dunnett multiplicity correction for trt.vs.ctrl, which
# would widen these into simultaneous-band CIs rather than the pointwise CIs
# wanted here.

compute_centered <- function(model, data, comp_var, grid_x, meds) {
  at_list <- c(setNames(list(grid_x), comp_var), meds)
  form <- as.formula(paste0("~ ", comp_var, " | myco"))
  emm <- emmeans(model, form, at = at_list, by = "myco")
  med_val <- median(data[[comp_var]], na.rm = TRUE)
  med_idx <- which.min(abs(grid_x - med_val))
  contr <- contrast(emm, method = "trt.vs.ctrl", ref = med_idx, by = "myco", adjust = "none")
  df <- as.data.frame(confint(contr))
  # trt.vs.ctrl drops the reference row itself (diff against itself == 0) --
  # reattach the actual x-value for each remaining grid point (order preserved,
  # skipping med_idx), and add the reference point back explicitly (diff = 0).
  x_no_ref <- grid_x[-med_idx]
  out <- df %>%
    group_by(myco) %>%
    mutate(pct = x_no_ref) %>%
    ungroup() %>%
    transmute(myco, pct, diff = estimate, SE, lwr = asymp.LCL, upr = asymp.UCL)
  ref_rows <- data.frame(myco = levels(data$myco), pct = med_val, diff = 0, SE = 0, lwr = 0, upr = 0)
  out <- bind_rows(out, ref_rows) %>% arrange(myco, pct)
  attr(out, "median_value") <- med_val
  out
}

centered_het <- compute_centered(m_rgr_het, rgr_all_het, "nci.conmycdiffspp.10", grid_het, meds_het)
centered_all <- compute_centered(m_rgr, rgr_all, "mycpercnci.10", grid_all, meds_all)
centered_consp <- compute_centered(m_rgr_consp, rgr_all_consp, "consppercnci.10", grid_consp, meds_consp)

cat("Median composition% used as reference: het =", attr(centered_het, "median_value"),
    " overall =", attr(centered_all, "median_value"), " consp =", attr(centered_consp, "median_value"), "\n")

p4_het <- ggplot(centered_het, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Heterospecific Conmycorrhizal NCI",
       y = expression(atop("Relative growth rate", "(" * yr^{-1} * ")"))) +
  presentation_theme

p4_all <- ggplot(centered_all, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conmycorrhizal NCI",
       y = expression(atop("Relative growth rate", "(" * yr^{-1} * ")"))) +
  presentation_theme

p4_consp <- ggplot(centered_consp, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conspecific NCI",
       y = expression(atop("Relative growth rate", "(" * yr^{-1} * ")"))) +
  presentation_theme

Fig_Growth_Centered_MAIN_v1 <- p4_het + p4_all + p4_consp +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") & compact_theme

# Not saved standalone -- p4_het/p4_all/p4_consp are reused below in the combined Fig1_Centered_MAIN_v1 (3 vital rates x 3 composition terms)

data_centered <- bind_rows(
  centered_het %>% mutate(model = "heterospecific"),
  centered_all %>% mutate(model = "overall"),
  centered_consp %>% mutate(model = "conspecific")
) %>% select(model, pct, myco, diff, SE, lwr, upr)
write.csv(data_centered, "Data_Growth_Centered_MAIN_v1.csv", row.names = FALSE)
cat("Saved Fig_Growth_Centered_MAIN_v1.png/pdf + Data_Growth_Centered_MAIN_v1.csv (includes CI on the difference)\n")

################################################################################
######### RESULTS TABLE: AM/EcM SLOPES, CI, P, AM-EcM CONTRAST, N/SITES/SPP ####
################################################################################

make_slope_table <- function(model, data, comp_var, model_label) {
  tr <- emtrends(model, ~ myco, var = comp_var)
  tr_df <- as.data.frame(confint(tr))
  trend_col <- names(tr_df)[grepl("trend", names(tr_df))]
  p_df <- as.data.frame(summary(tr, infer = c(FALSE, TRUE)))
  slopes <- data.frame(
    model = model_label, myco = tr_df$myco, estimate = tr_df[[trend_col]], SE = tr_df$SE,
    lwr = tr_df$asymp.LCL, upr = tr_df$asymp.UCL, p_value = p_df$p.value
  )
  pw <- emtrends(model, pairwise ~ myco, var = comp_var)
  pw_df <- as.data.frame(confint(pw$contrasts))
  contrast_row <- data.frame(
    model = model_label, myco = "AM-EcM contrast", estimate = pw_df$estimate, SE = pw_df$SE,
    lwr = pw_df$asymp.LCL, upr = pw_df$asymp.UCL, p_value = as.data.frame(pw$contrasts)$p.value
  )
  info_row <- data.frame(
    model = model_label, myco = NA, estimate = NA, SE = NA, lwr = NA, upr = NA, p_value = NA,
    n = nrow(data), n_sites = nlevels(droplevels(data$site)), n_species = nlevels(droplevels(data$latin))
  )
  slopes$n <- NA; slopes$n_sites <- NA; slopes$n_species <- NA
  contrast_row$n <- NA; contrast_row$n_sites <- NA; contrast_row$n_species <- NA
  rbind(slopes, contrast_row, info_row)
}

tab_het <- make_slope_table(m_rgr_het, rgr_all_het, "nci.conmycdiffspp.10", "heterospecific")
tab_all <- make_slope_table(m_rgr, rgr_all, "mycpercnci.10", "overall")
tab_consp <- make_slope_table(m_rgr_consp, rgr_all_consp, "consppercnci.10", "conspecific")

Table_Growth_MAIN_v1 <- rbind(tab_het, tab_all, tab_consp)
write.csv(Table_Growth_MAIN_v1, "Table_Growth_MAIN_v1.csv", row.names = FALSE)
cat("\n=== Table_Growth_MAIN_v1.csv ===\n")
print(Table_Growth_MAIN_v1, digits = 4)

################################################################################
######### EXCEL WORKBOOK: SUMMARY TAB + FULL MODEL-OUTPUT TAB PER MODEL ########
################################################################################
# "All tree" full fixed-effect tables (every term -- Intercept, myco, log_NCI,
# log_dbh1, major_clade, env_pH/elevation/slope, composition x myco -- not
# just the composition slope), one tab per model, alongside the Summary tab
# (Table_Growth_MAIN_v1's content). Same tidy() construction as the original
# template's per-model tables.

library(writexl)

make_full_model_table <- function(model, label) {
  # lmer (+lmerTest) tidy() output has a `df` column and t-statistics;
  # glmer (binomial) has neither df nor a t-test -- it's a z-test. Handle
  # both without erroring, and record which kind of statistic it is so
  # growth and survival tabs can share one column layout. Binomial (survival)
  # models are exponentiated to OR, matching the recruitment clogit tables'
  # convention (make_full_model_table_clogit below) -- growth (continuous
  # outcome, lmer) has no OR concept and stays on the raw Estimate scale.
  is_binomial <- inherits(model, "glmerMod")
  td <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE, conf.method = "Wald", exponentiate = is_binomial)
  has_df <- "df" %in% names(td)
  out <- td %>%
    mutate(DF = if (has_df) df else NA_real_, `Stat type` = if (has_df) "t" else "z") %>%
    select(term, estimate, conf.low, conf.high, DF, statistic, p.value, `Stat type`) %>%
    rename(
      Term = term, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
      Statistic = statistic, `P-value` = p.value
    ) %>%
    mutate(Model = label, .before = 1)
  names(out)[names(out) == "estimate"] <- if (is_binomial) "OR" else "Estimate"
  out
}

full_tab_het <- make_full_model_table(m_rgr_het, "heterospecific")
full_tab_all <- make_full_model_table(m_rgr, "overall")
full_tab_consp <- make_full_model_table(m_rgr_consp, "conspecific")

write_xlsx(
  list(
    Summary = Table_Growth_MAIN_v1,
    Heterospecific_FullModel = full_tab_het,
    Overall_FullModel = full_tab_all,
    Conspecific_FullModel = full_tab_consp
  ),
  path = "Table_Growth_MAIN_v1.xlsx"
)
cat("Saved Table_Growth_MAIN_v1.xlsx -- 4 tabs: Summary, Heterospecific_FullModel, Overall_FullModel, Conspecific_FullModel\n")

################################################################################
######### JOINT PERCENTAGE-MODEL COMPONENT CONTRASTS (GROWTH) ##################
################################################################################
# NOT the /10-unit joint model from Primary_Joint_Models_08_28_26.R, and NOT
# the advisor's diffguild contrast from Exploratory_DiffGuild_Contrast_09_02_26.R
# -- a distinct, newly-specified joint model:
#   rgr ~ scale(consppercnci.10)*myco + scale(nci.conmycdiffspp.10)*myco +
#         covariates + REs
# consp% and cmhs% enter TOGETHER (mutually adjusted), with the remaining
# "heteromycorrhizal-heterospecific" share of NCI (neither conspecific nor
# conmycorrhizal-heterospecific) as the implicit, un-modeled (0%) reference
# category -- so each predictor's OWN coefficient already IS its contrast
# against that reference; the third comparison (consp vs. cmhs) is the
# difference between the two.
#
# Both predictors are scale()'d, so their raw fixed-effect coefficients are
# in DIFFERENT per-SD units (SD of consppercnci.10 != SD of
# nci.conmycdiffspp.10) -- every slope is first divided by its OWN
# predictor's SD to get to a common per-1-percentage-point scale BEFORE any
# subtraction, and every contrast (including consp-vs-cmhs, which involves
# two separate coefficients) is computed as one linear combination against
# the model's FULL fixed-effect covariance matrix -- never by combining two
# independently-computed SEs.

rgr_all_joint <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    myco = factor(myco, levels = c("AM", "EcM")),
    site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
    log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"), alive1 == 1, alive2 == 1, !is.na(rgr), rgr >= 0,
    !is.na(consppercnci.10), !is.na(nci.conmycdiffspp.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
    !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
    !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade)
  )

m_rgr_jointpct <- fit_or_load("m_rgr_jointpct_MAIN_v1.rds", lmer(
  rgr ~
    scale(consppercnci.10) * myco +
    scale(nci.conmycdiffspp.10) * myco +
    scale(log_NCI10) +
    scale(log_dbh1) +
    major_clade +
    scale(env_pH) +
    scale(env_elevation) +
    scale(env_slope) +
    (1 | site) +
    (1 | latin),
  data = rgr_all_joint, REML = TRUE
))
cat("\nJoint growth model: n =", nobs(m_rgr_jointpct), "sites =", nlevels(rgr_all_joint$site), "species =", nlevels(rgr_all_joint$latin), "\n")
summary(m_rgr_jointpct)
check_collinearity(m_rgr_jointpct)

sd_consp <- sd(rgr_all_joint$consppercnci.10, na.rm = TRUE)
sd_cmhs <- sd(rgr_all_joint$nci.conmycdiffspp.10, na.rm = TRUE)
cat("SD(consppercnci.10) =", sd_consp, " SD(nci.conmycdiffspp.10) =", sd_cmhs, "\n")

joint_contrast <- function(model, weights_am, weights_ec, label, is_clogit = FALSE) {
  b <- if (is_clogit) coef(model) else fixef(model)
  V <- as.matrix(vcov(model)); nm <- names(b)
  w_am <- setNames(numeric(length(b)), nm); w_am[names(weights_am)] <- unlist(weights_am)
  w_ec <- setNames(numeric(length(b)), nm); w_ec[names(weights_ec)] <- unlist(weights_ec)
  est_am <- sum(w_am * b); se_am <- sqrt(as.numeric(t(w_am) %*% V %*% w_am))
  est_ec <- sum(w_ec * b); se_ec <- sqrt(as.numeric(t(w_ec) %*% V %*% w_ec))
  data.frame(
    comparison = label, myco = c("AM", "EcM"), estimate = c(est_am, est_ec), SE = c(se_am, se_ec),
    lwr = c(est_am - 1.96*se_am, est_ec - 1.96*se_ec), upr = c(est_am + 1.96*se_am, est_ec + 1.96*se_ec),
    p_value = c(2*pnorm(-abs(est_am/se_am)), 2*pnorm(-abs(est_ec/se_ec)))
  )
}

nm_j <- names(fixef(m_rgr_jointpct))
cmhs_main <- "scale(nci.conmycdiffspp.10)"; consp_main <- "scale(consppercnci.10)"
cmhs_int <- nm_j[grepl("nci.conmycdiffspp.10", nm_j, fixed = TRUE) & grepl("mycoEcM", nm_j, fixed = TRUE)]
consp_int <- nm_j[grepl("consppercnci.10", nm_j, fixed = TRUE) & grepl("mycoEcM", nm_j, fixed = TRUE)]
stopifnot(length(cmhs_int) == 1, length(consp_int) == 1)

# Contrast 1: cmhs - diffguild (= the cmhs slope itself, per-pp)
c1 <- joint_contrast(m_rgr_jointpct,
  weights_am = setNames(list(1/sd_cmhs), cmhs_main),
  weights_ec = setNames(list(1/sd_cmhs, 1/sd_cmhs), c(cmhs_main, cmhs_int)),
  label = "Conmycorrhizal heterospecific - heteromycorrhizal heterospecific")

# Contrast 2: consp - diffguild (= the consp slope itself, per-pp)
c2 <- joint_contrast(m_rgr_jointpct,
  weights_am = setNames(list(1/sd_consp), consp_main),
  weights_ec = setNames(list(1/sd_consp, 1/sd_consp), c(consp_main, consp_int)),
  label = "Conspecific - heteromycorrhizal heterospecific")

# Contrast 3: consp - cmhs (full covariance between the two main effects, and
# between the two interactions, for EcM)
c3 <- joint_contrast(m_rgr_jointpct,
  weights_am = setNames(list(1/sd_consp, -1/sd_cmhs), c(consp_main, cmhs_main)),
  weights_ec = setNames(list(1/sd_consp, 1/sd_consp, -1/sd_cmhs, -1/sd_cmhs), c(consp_main, consp_int, cmhs_main, cmhs_int)),
  label = "Conspecific - Conmycorrhizal heterospecific")

Table_Growth_JointContrasts_v1 <- rbind(c1, c2, c3)
write.csv(Table_Growth_JointContrasts_v1, "Table_Growth_JointContrasts_MAIN_v1.csv", row.names = FALSE)
cat("\n=== Table_Growth_JointContrasts_MAIN_v1.csv (per-1-percentage-point scale) ===\n")
print(Table_Growth_JointContrasts_v1, digits = 4)

################################################################################
################################## SURVIVAL #####################################
################################################################################
# Same structure as growth above: 3 separate glmer(binomial) models (het,
# overall, consp -- not combined), same validated formulas/filters/covariates/
# REs copied unchanged from Main_Models_and_Figures_08_20_26.R, 4 figure
# types, results table, Excel workbook. surv = ifelse(mort==1, 0, 1); alive1
# == 1 filter (alive at census 1; no alive2 filter -- that's what makes this
# survival rather than growth's alive1 & alive2 filter).

####################
## CONMYCORRHIZAL, HETEROSPECIFIC (fit first -- same het/overall/consp order)
####################

surv_all_het <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    myco = factor(myco, levels = c("AM", "EcM")),
    site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
    surv = ifelse(mort == 1, 0, 1), log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
    !is.na(nci.conmycdiffspp.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
    !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
    !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade)
  )

m_surv_het <- fit_or_load("m_surv_het_MAIN_v1.rds", glmer(
  surv ~ scale(nci.conmycdiffspp.10) * myco + scale(log_NCI10) + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = surv_all_het, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))
))

isSingular(m_surv_het); summary(m_surv_het); r2_nakagawa(m_surv_het)
check_collinearity(m_surv_het); check_overdispersion(m_surv_het)
emtrends(m_surv_het, pairwise ~ myco, var = "nci.conmycdiffspp.10")

grid_shet <- seq(0, 100, length.out = 200)
meds_shet <- list(
  log_NCI10 = median(surv_all_het$log_NCI10, na.rm = TRUE), log_dbh1 = median(surv_all_het$log_dbh1, na.rm = TRUE),
  env_pH = median(surv_all_het$env_pH, na.rm = TRUE), env_elevation = median(surv_all_het$env_elevation, na.rm = TRUE),
  env_slope = median(surv_all_het$env_slope, na.rm = TRUE)
)
pred_all_surv_het <- as.data.frame(
  emmeans(m_surv_het, ~ nci.conmycdiffspp.10 | myco, at = c(list(nci.conmycdiffspp.10 = grid_shet), meds_shet), by = "myco", type = "response", data = surv_all_het)
)

################################################################################
# EFFECT SIZE
################################################################################
# AM's own slope here is NOT statistically significant (CI crosses zero) --
# the raw EcM/AM ratio is numerically unstable/misleading when the
# denominator isn't distinguishable from zero, so AM_slope_significant is
# flagged explicitly in the saved table rather than left implicit.

AM_low_surv_het <- pred_all_surv_het %>% filter(myco == "AM") %>% slice_min(abs(nci.conmycdiffspp.10 - 0), n = 1)
AM_high_surv_het <- pred_all_surv_het %>% filter(myco == "AM") %>% slice_min(abs(nci.conmycdiffspp.10 - 100), n = 1)
EcM_low_surv_het <- pred_all_surv_het %>% filter(myco == "EcM") %>% slice_min(abs(nci.conmycdiffspp.10 - 0), n = 1)
EcM_high_surv_het <- pred_all_surv_het %>% filter(myco == "EcM") %>% slice_min(abs(nci.conmycdiffspp.10 - 100), n = 1)

slopes_surv_het <- as.data.frame(summary(emtrends(m_surv_het, ~ myco, var = "nci.conmycdiffspp.10", data = surv_all_het), infer = c(FALSE, TRUE)))
am_slope_surv_het <- slopes_surv_het$nci.conmycdiffspp.10.trend[slopes_surv_het$myco == "AM"]
ecm_slope_surv_het <- slopes_surv_het$nci.conmycdiffspp.10.trend[slopes_surv_het$myco == "EcM"]
am_p_surv_het <- slopes_surv_het$p.value[slopes_surv_het$myco == "AM"]
ecm_p_surv_het <- slopes_surv_het$p.value[slopes_surv_het$myco == "EcM"]
ratio_surv_het <- abs(ecm_slope_surv_het) / abs(am_slope_surv_het)

effect_surv_het <- tibble(
  guild = c("AM", "EcM"),
  r_low = c(AM_low_surv_het$prob, EcM_low_surv_het$prob),
  r_high = c(AM_high_surv_het$prob, EcM_high_surv_het$prob),
  abs_change = r_high - r_low,
  rel_change_pct = 100 * abs_change / r_low,
  slope_p_value = c(am_p_surv_het, ecm_p_surv_het),
  slope_significant = c(am_p_surv_het, ecm_p_surv_het) < 0.05,
  AM_EcM_slope_ratio = round(ratio_surv_het, 2)
)
effect_surv_het
write.csv(effect_surv_het, "Data_Survival_EffectSize_Heterospecific_MAIN_v1.csv", row.names = FALSE)

####################
## CONMYCORRHIZAL, OVERALL
####################

surv_all <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    myco = factor(myco, levels = c("AM", "EcM")),
    site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
    surv = ifelse(mort == 1, 0, 1), log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
    !is.na(mycpercnci.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
    !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
    !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade)
  )

m_surv <- fit_or_load("m_surv_overall_MAIN_v1.rds", glmer(
  surv ~ scale(mycpercnci.10) * myco + scale(log_NCI10) + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = surv_all, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))
))

isSingular(m_surv); summary(m_surv); r2_nakagawa(m_surv)
check_collinearity(m_surv); check_overdispersion(m_surv)
emtrends(m_surv, pairwise ~ myco, var = "mycpercnci.10")

grid_sall <- seq(0, 100, length.out = 200)
meds_sall <- list(
  log_NCI10 = median(surv_all$log_NCI10, na.rm = TRUE), log_dbh1 = median(surv_all$log_dbh1, na.rm = TRUE),
  env_pH = median(surv_all$env_pH, na.rm = TRUE), env_elevation = median(surv_all$env_elevation, na.rm = TRUE),
  env_slope = median(surv_all$env_slope, na.rm = TRUE)
)
pred_all_surv <- as.data.frame(
  emmeans(m_surv, ~ mycpercnci.10 | myco, at = c(list(mycpercnci.10 = grid_sall), meds_sall), by = "myco", type = "response")
)

####################
## CONSPECIFIC
####################

surv_all_consp <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    myco = factor(myco, levels = c("AM", "EcM")),
    site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
    surv = ifelse(mort == 1, 0, 1), log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
    !is.na(consppercnci.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
    !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
    !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade)
  )

m_surv_consp <- fit_or_load("m_surv_consp_MAIN_v1.rds", glmer(
  surv ~ scale(consppercnci.10) * myco + scale(log_NCI10) + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = surv_all_consp, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
))

isSingular(m_surv_consp); summary(m_surv_consp); r2_nakagawa(m_surv_consp)
check_collinearity(m_surv_consp); check_overdispersion(m_surv_consp)
emtrends(m_surv_consp, pairwise ~ myco, var = "consppercnci.10")

grid_sconsp <- seq(0, 100, length.out = 200)
meds_sconsp <- list(
  log_NCI10 = median(surv_all_consp$log_NCI10, na.rm = TRUE), log_dbh1 = median(surv_all_consp$log_dbh1, na.rm = TRUE),
  env_pH = median(surv_all_consp$env_pH, na.rm = TRUE), env_elevation = median(surv_all_consp$env_elevation, na.rm = TRUE),
  env_slope = median(surv_all_consp$env_slope, na.rm = TRUE)
)
pred_all_surv_consp <- as.data.frame(
  emmeans(m_surv_consp, ~ consppercnci.10 | myco, at = c(list(consppercnci.10 = grid_sconsp), meds_sconsp), by = "myco", type = "response")
)

################################################################################
# EFFECT SIZE
################################################################################

AM_low_surv_consp <- pred_all_surv_consp %>% filter(myco == "AM") %>% slice_min(abs(consppercnci.10 - 0), n = 1)
AM_high_surv_consp <- pred_all_surv_consp %>% filter(myco == "AM") %>% slice_min(abs(consppercnci.10 - 100), n = 1)
EcM_low_surv_consp <- pred_all_surv_consp %>% filter(myco == "EcM") %>% slice_min(abs(consppercnci.10 - 0), n = 1)
EcM_high_surv_consp <- pred_all_surv_consp %>% filter(myco == "EcM") %>% slice_min(abs(consppercnci.10 - 100), n = 1)

slopes_surv_consp <- as.data.frame(emtrends(m_surv_consp, ~ myco, var = "consppercnci.10"))
ratio_surv_consp <- abs(slopes_surv_consp$consppercnci.10.trend[slopes_surv_consp$myco == "EcM"]) /
  abs(slopes_surv_consp$consppercnci.10.trend[slopes_surv_consp$myco == "AM"])

effect_surv_consp <- tibble(
  guild = c("AM", "EcM"),
  r_low = c(AM_low_surv_consp$prob, EcM_low_surv_consp$prob),
  r_high = c(AM_high_surv_consp$prob, EcM_high_surv_consp$prob),
  abs_change = r_high - r_low,
  rel_change_pct = 100 * abs_change / r_low,
  AM_EcM_slope_ratio = round(ratio_surv_consp, 2)
)
effect_surv_consp
write.csv(effect_surv_consp, "Data_Survival_EffectSize_Conspecific_MAIN_v1.csv", row.names = FALSE)

################################################################################
# MODEL TABLE
################################################################################

tab_surv_consp <- tidy(m_surv_consp, effects = "fixed", conf.int = TRUE, conf.method = "Wald") %>%
  select(term, estimate, conf.low, conf.high, statistic, p.value) %>%
  rename(Term = term, Estimate = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         `z value` = statistic, `P-value` = p.value) %>%
  mutate(`P-value` = ifelse(`P-value` < 0.001, "<0.001", sprintf("%.3f", `P-value`)),
         across(c(Estimate, `Lower 95% CI`, `Upper 95% CI`), ~ signif(.x, 3)))
tab_surv_consp

cat("Done: 3 separate survival models fit (het, overall, consp), predictions computed.\n")
cat("n: het =", nrow(surv_all_het), " overall =", nrow(surv_all), " consp =", nrow(surv_all_consp), "\n")

################################################################################
######### FIGURE TYPE 2: PREDICTED + OBSERVED (JITTERED) DATA POINTS ###########
######### this is Extended Data Fig. 9 (survival panels), not a main figure ###
################################################################################

set.seed(123)
surv_all_het_plot <- surv_all_het %>% group_by(myco) %>% sample_n(3000) %>% ungroup()
surv_all_plot <- surv_all %>% group_by(myco) %>% sample_n(3000) %>% ungroup()
surv_all_consp_plot <- surv_all_consp %>% group_by(myco) %>% sample_n(3000) %>% ungroup()

# the actual Extended Data Fig. 9 panels are built from these points/
# prediction-line CSVs in 08_Extended_Data_Figures.R -- not built
# as ggplot objects here.

data_surv_withdata_points <- bind_rows(
  surv_all_het_plot %>% transmute(model = "heterospecific", pct = nci.conmycdiffspp.10, myco, surv),
  surv_all_plot %>% transmute(model = "overall", pct = mycpercnci.10, myco, surv),
  surv_all_consp_plot %>% transmute(model = "conspecific", pct = consppercnci.10, myco, surv)
)

# prediction line underneath the points above
data_surv_absolute <- bind_rows(
  pred_all_surv_het %>% transmute(model = "heterospecific", pct = nci.conmycdiffspp.10, myco, prob, asymp.LCL, asymp.UCL),
  pred_all_surv %>% transmute(model = "overall", pct = mycpercnci.10, myco, prob, asymp.LCL, asymp.UCL),
  pred_all_surv_consp %>% transmute(model = "conspecific", pct = consppercnci.10, myco, prob, asymp.LCL, asymp.UCL)
)

write.csv(data_surv_withdata_points, "Data_Survival_WithData_Points_MAIN_v1.csv", row.names = FALSE)
write.csv(data_surv_absolute, "Data_Survival_WithData_PredictionLine_MAIN_v1.csv", row.names = FALSE)
cat("Saved survival's Extended Data Fig. 9 points/prediction-line CSVs\n")

################################################################################
######### FIGURE TYPE 4: MEDIAN-CENTERED, COVARIANCE-CORRECT CI (LOGIT SCALE) ##
################################################################################
# Same technique as growth's Figure Type 4, but on the LOGIT (link) scale --
# matching the original Fig_Combined_Main_Centered.pdf's "Relative log-odds
# of survival (vs. median)" framing. emmeans's default scale (no
# type="response") is the link scale for a binomial glmer, which is what's
# wanted here.

centered_shet <- compute_centered(m_surv_het, surv_all_het, "nci.conmycdiffspp.10", grid_shet, meds_shet)
centered_sall <- compute_centered(m_surv, surv_all, "mycpercnci.10", grid_sall, meds_sall)
centered_sconsp <- compute_centered(m_surv_consp, surv_all_consp, "consppercnci.10", grid_sconsp, meds_sconsp)

cat("Median composition% used as reference (survival): het =", attr(centered_shet, "median_value"),
    " overall =", attr(centered_sall, "median_value"), " consp =", attr(centered_sconsp, "median_value"), "\n")

s4_het <- ggplot(centered_shet, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Heterospecific Conmycorrhizal NCI",
       y = expression(atop("Relative log-odds", "of survival"))) +
  presentation_theme

s4_all <- ggplot(centered_sall, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conmycorrhizal NCI",
       y = expression(atop("Relative log-odds", "of survival"))) +
  presentation_theme

s4_consp <- ggplot(centered_sconsp, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conspecific NCI",
       y = expression(atop("Relative log-odds", "of survival"))) +
  presentation_theme

Fig_Survival_Centered_MAIN_v1 <- s4_het + s4_all + s4_consp +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") & compact_theme

# Not saved standalone -- s4_het/s4_all/s4_consp are reused below in the combined Fig1_Centered_MAIN_v1 (3 vital rates x 3 composition terms)

data_surv_centered <- bind_rows(
  centered_shet %>% mutate(model = "heterospecific"),
  centered_sall %>% mutate(model = "overall"),
  centered_sconsp %>% mutate(model = "conspecific")
) %>% select(model, pct, myco, diff, SE, lwr, upr)
write.csv(data_surv_centered, "Data_Survival_Centered_MAIN_v1.csv", row.names = FALSE)
cat("Saved Fig_Survival_Centered_MAIN_v1.png/pdf + Data_Survival_Centered_MAIN_v1.csv (includes CI on the difference, logit scale)\n")

################################################################################
######### RESULTS TABLE + EXCEL WORKBOOK ########################################
################################################################################

tab_shet <- make_slope_table(m_surv_het, surv_all_het, "nci.conmycdiffspp.10", "heterospecific")
tab_sall <- make_slope_table(m_surv, surv_all, "mycpercnci.10", "overall")
tab_sconsp <- make_slope_table(m_surv_consp, surv_all_consp, "consppercnci.10", "conspecific")

Table_Survival_MAIN_v1 <- rbind(tab_shet, tab_sall, tab_sconsp)
write.csv(Table_Survival_MAIN_v1, "Table_Survival_MAIN_v1.csv", row.names = FALSE)
cat("\n=== Table_Survival_MAIN_v1.csv ===\n")
print(Table_Survival_MAIN_v1, digits = 4)

full_tab_shet <- make_full_model_table(m_surv_het, "heterospecific")
full_tab_sall <- make_full_model_table(m_surv, "overall")
full_tab_sconsp <- make_full_model_table(m_surv_consp, "conspecific")

write_xlsx(
  list(
    Summary = Table_Survival_MAIN_v1,
    Heterospecific_FullModel = full_tab_shet,
    Overall_FullModel = full_tab_sall,
    Conspecific_FullModel = full_tab_sconsp
  ),
  path = "Table_Survival_MAIN_v1.xlsx"
)
cat("Saved Table_Survival_MAIN_v1.xlsx -- 4 tabs: Summary, Heterospecific_FullModel, Overall_FullModel, Conspecific_FullModel\n")

################################################################################
######### JOINT PERCENTAGE-MODEL COMPONENT CONTRASTS (SURVIVAL) ################
################################################################################
# same joint model / contrast logic as growth's version above, adapted to
# glmer(binomial): contrasts are on the LOG-ODDS scale (matches survival's
# own established Type-4 "vs. median" convention), per 1 percentage point.
# just the standalone forest plot here -- no combined figure like growth's.

surv_all_joint <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    myco = factor(myco, levels = c("AM", "EcM")),
    site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
    surv = ifelse(mort == 1, 0, 1), log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
    !is.na(consppercnci.10), !is.na(nci.conmycdiffspp.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
    !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
    !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade)
  )

m_surv_jointpct <- fit_or_load("m_surv_jointpct_MAIN_v1.rds", glmer(
  surv ~ scale(consppercnci.10) * myco + scale(nci.conmycdiffspp.10) * myco +
    scale(log_NCI10) + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = surv_all_joint, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))
))
cat("\nJoint survival model: n =", nobs(m_surv_jointpct), "sites =", nlevels(surv_all_joint$site), "species =", nlevels(surv_all_joint$latin), "\n")
summary(m_surv_jointpct)
check_collinearity(m_surv_jointpct)
check_overdispersion(m_surv_jointpct)

sd_consp_s <- sd(surv_all_joint$consppercnci.10, na.rm = TRUE)
sd_cmhs_s <- sd(surv_all_joint$nci.conmycdiffspp.10, na.rm = TRUE)
nm_js <- names(fixef(m_surv_jointpct))
cmhs_int_s <- nm_js[grepl("nci.conmycdiffspp.10", nm_js, fixed = TRUE) & grepl("mycoEcM", nm_js, fixed = TRUE)]
consp_int_s <- nm_js[grepl("consppercnci.10", nm_js, fixed = TRUE) & grepl("mycoEcM", nm_js, fixed = TRUE)]
stopifnot(length(cmhs_int_s) == 1, length(consp_int_s) == 1)

sc1 <- joint_contrast(m_surv_jointpct, setNames(list(1/sd_cmhs_s), cmhs_main), setNames(list(1/sd_cmhs_s, 1/sd_cmhs_s), c(cmhs_main, cmhs_int_s)),
                       "Conmycorrhizal heterospecific - heteromycorrhizal heterospecific")
sc2 <- joint_contrast(m_surv_jointpct, setNames(list(1/sd_consp_s), consp_main), setNames(list(1/sd_consp_s, 1/sd_consp_s), c(consp_main, consp_int_s)),
                       "Conspecific - heteromycorrhizal heterospecific")
sc3 <- joint_contrast(m_surv_jointpct, setNames(list(1/sd_consp_s, -1/sd_cmhs_s), c(consp_main, cmhs_main)),
                       setNames(list(1/sd_consp_s, 1/sd_consp_s, -1/sd_cmhs_s, -1/sd_cmhs_s), c(consp_main, consp_int_s, cmhs_main, cmhs_int_s)),
                       "Conspecific - Conmycorrhizal heterospecific")

Table_Survival_JointContrasts_v1 <- rbind(sc1, sc2, sc3)
write.csv(Table_Survival_JointContrasts_v1, "Table_Survival_JointContrasts_MAIN_v1.csv", row.names = FALSE)
cat("\n=== Table_Survival_JointContrasts_MAIN_v1.csv (log-odds per 1 percentage point) ===\n")
print(Table_Survival_JointContrasts_v1, digits = 4)

################################################################################
################################ RECRUITMENT ####################################
################################################################################
# Same 3-separate-models structure as growth/survival, but recruitment is
# structurally different: used-vs-available conditional logistic regression
# (clogit), strata(match_id) instead of (1|site)+(1|latin), and NO myco main
# effect (it's constant within each stratum, absorbed by strata() -- only
# the composition x myco INTERACTION is estimable). Model formulas, the
# delta-method prediction machinery (partial_pred_clogit_single,
# find_interaction_term), and figure conventions are copied from
# Main_Models_and_Figures_08_20_26.R's %-based recruitment section unchanged.
#
# Structural note that changes what "Figure Type 1" means here: clogit has
# no intercept and no absolute baseline (it's conditioned out by the partial
# likelihood), so there IS NO absolute-prediction analog to growth/survival's
# Type 1. The established convention (already built and used in the original
# template) is ALREADY a median-centered log-odds, back-transformed through
# the inverse-logit to a 0-1 "relative preference" scale -- that's Type 1
# here. Type 4 (below) is the same underlying centered contrast, but left on
# the raw log-odds scale, for direct comparability with growth's RGR-units
# and survival's logit-units "vs. median" figures.

used_available_dat <- read.csv(file.path(cleaning_output_dir, "recruit_used_available_NCI_source_env.csv"))

dat_rec <- used_available_dat %>%
  mutate(
    focal_myco = case_when(candidate_myco == "ECM" ~ "EcM", candidate_myco == "AM" ~ "AM", TRUE ~ NA_character_),
    focal_myco = factor(focal_myco, levels = c("AM", "EcM")),
    l_source = log1p(source_consp_stems_10_30)
  ) %>%
  filter(!is.na(focal_myco))

rec_dat_pct <- dat_rec %>%
  mutate(
    mycperc_equiv = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (conmycNCI.10 / NCI.10) * 100),
    consperc_equiv = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (conspNCI.10 / NCI.10) * 100),
    hetperc_equiv = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (cmhsNCI.10 / NCI.10) * 100)
  )

cat("Recruit points with NCI.10 == 0 (dropped from % version):",
    sum(rec_dat_pct$NCI.10 == 0 | is.na(rec_dat_pct$NCI.10)), "of", nrow(rec_dat_pct), "\n")

## ---- shared helpers, copied from the validated template ----

fit_rec_clogit <- function(x_col, data) {
  form <- as.formula(paste0("used ~ l_source + ", x_col, " + focal_myco:", x_col, " + strata(match_id)"))
  clogit(form, data = data, method = "efron")
}

# Match on substrings, not a hardcoded "factor:covariate" order -- coxph/
# clogit's coefficient names can come out as either "l_consp:focal_mycoEcM"
# or "focal_mycoEcM:l_consp" depending on how the terms object resolves them.
find_interaction_term <- function(names_vec, x_col) {
  it <- names_vec[grepl(x_col, names_vec, fixed = TRUE) & grepl("focal_mycoEcM", names_vec, fixed = TRUE)]
  if (length(it) == 1) it else NA_character_
}

# Delta-method prediction: clogit's partial likelihood doesn't work with
# emmeans the way lmer/glmer do (the match_id x myco nesting structure blows
# up the reference grid), so the gradient-vector x covariance-matrix SE is
# computed by hand instead. Unchanged from the validated template.
partial_pred_clogit_single <- function(model, dat_used, x_col, n_grid = 200) {
  coefs <- coef(model); vc <- vcov(model)
  used <- dat_used %>% filter(used == 1)
  int_term <- find_interaction_term(names(coefs), x_col)
  x_seq <- seq(quantile(used[[x_col]], 0.02, na.rm = TRUE), quantile(used[[x_col]], 0.98, na.rm = TRUE), length.out = n_grid)
  x_med <- median(used[[x_col]], na.rm = TRUE)
  make_eta <- function(x_val, myco_lvl) {
    eta <- coefs["l_source"] * median(used$l_source, na.rm = TRUE) + coefs[x_col] * x_val
    if (myco_lvl == "EcM" && !is.na(int_term)) eta <- eta + coefs[int_term] * x_val
    eta
  }
  make_se <- function(x_val, myco_lvl) {
    grad <- setNames(rep(0, length(coefs)), names(coefs))
    grad["l_source"] <- median(used$l_source, na.rm = TRUE)
    grad[x_col] <- x_val
    if (myco_lvl == "EcM" && !is.na(int_term)) grad[int_term] <- x_val
    g <- grad[rownames(vc)]
    sqrt(max(0, as.numeric(t(g) %*% vc %*% g)))
  }
  bind_rows(lapply(c("AM", "EcM"), function(m) {
    eta_vals <- sapply(x_seq, make_eta, myco_lvl = m)
    se_vals <- sapply(x_seq, make_se, myco_lvl = m)
    eta_med <- make_eta(x_med, m)
    eta_rel <- eta_vals - eta_med
    tibble(
      x = x_seq, prob = exp(eta_rel) / (1 + exp(eta_rel)),
      prob_lci = exp(eta_rel - 1.96 * se_vals) / (1 + exp(eta_rel - 1.96 * se_vals)),
      prob_uci = exp(eta_rel + 1.96 * se_vals) / (1 + exp(eta_rel + 1.96 * se_vals)),
      myco = factor(m, levels = c("AM", "EcM"))
    )
  }))
}

####################
## CONMYCORRHIZAL, HETEROSPECIFIC
####################

m_rec_het <- fit_or_load("m_rec_het_MAIN_v1.rds",
  fit_rec_clogit("hetperc_equiv", rec_dat_pct %>% filter(!is.na(hetperc_equiv)))
)
summary(m_rec_het); performance::check_collinearity(m_rec_het)
cat("Concordance (c-stat):", m_rec_het$concordance["concordance"], "\n")

pred_rec_het <- partial_pred_clogit_single(m_rec_het, rec_dat_pct %>% filter(!is.na(hetperc_equiv)), "hetperc_equiv", n_grid = 200)

################################################################################
# EFFECT SIZE
################################################################################

AM_low_rec_het <- pred_rec_het %>% filter(myco == "AM") %>% slice_min(abs(x - 0), n = 1)
AM_high_rec_het <- pred_rec_het %>% filter(myco == "AM") %>% slice_min(abs(x - 100), n = 1)
EcM_low_rec_het <- pred_rec_het %>% filter(myco == "EcM") %>% slice_min(abs(x - 0), n = 1)
EcM_high_rec_het <- pred_rec_het %>% filter(myco == "EcM") %>% slice_min(abs(x - 100), n = 1)

b_rec_het <- coef(m_rec_het); nm_rec_het <- names(b_rec_het)
int_term_rec_het <- nm_rec_het[grepl("hetperc_equiv", nm_rec_het, fixed = TRUE) & grepl("focal_mycoEcM", nm_rec_het, fixed = TRUE)]
am_slope_rec_het <- b_rec_het["hetperc_equiv"]
ecm_slope_rec_het <- b_rec_het["hetperc_equiv"] + b_rec_het[int_term_rec_het]
ratio_rec_het <- abs(ecm_slope_rec_het) / abs(am_slope_rec_het)

effect_rec_het <- tibble(
  guild = c("AM", "EcM"),
  r_low = c(AM_low_rec_het$prob, EcM_low_rec_het$prob),
  r_high = c(AM_high_rec_het$prob, EcM_high_rec_het$prob),
  abs_change = r_high - r_low,
  rel_change_pct = 100 * abs_change / r_low,
  AM_EcM_slope_ratio = round(unname(ratio_rec_het), 2)
)
effect_rec_het
write.csv(effect_rec_het, "Data_Recruitment_EffectSize_Heterospecific_MAIN_v1.csv", row.names = FALSE)

####################
## CONMYCORRHIZAL, OVERALL
####################

m_rec_overall <- fit_or_load("m_rec_overall_MAIN_v1.rds",
  fit_rec_clogit("mycperc_equiv", rec_dat_pct %>% filter(!is.na(mycperc_equiv)))
)
summary(m_rec_overall); performance::check_collinearity(m_rec_overall)
cat("Concordance (c-stat):", m_rec_overall$concordance["concordance"], "\n")

pred_rec_overall <- partial_pred_clogit_single(m_rec_overall, rec_dat_pct %>% filter(!is.na(mycperc_equiv)), "mycperc_equiv", n_grid = 200)

####################
## CONSPECIFIC
####################

m_rec_consp <- fit_or_load("m_rec_consp_MAIN_v1.rds",
  fit_rec_clogit("consperc_equiv", rec_dat_pct %>% filter(!is.na(consperc_equiv)))
)
summary(m_rec_consp); performance::check_collinearity(m_rec_consp)
cat("Concordance (c-stat):", m_rec_consp$concordance["concordance"], "\n")

pred_rec_consp <- partial_pred_clogit_single(m_rec_consp, rec_dat_pct %>% filter(!is.na(consperc_equiv)), "consperc_equiv", n_grid = 200)

################################################################################
# EFFECT SIZE
################################################################################

AM_low_rec_consp <- pred_rec_consp %>% filter(myco == "AM") %>% slice_min(abs(x - 0), n = 1)
AM_high_rec_consp <- pred_rec_consp %>% filter(myco == "AM") %>% slice_min(abs(x - 100), n = 1)
EcM_low_rec_consp <- pred_rec_consp %>% filter(myco == "EcM") %>% slice_min(abs(x - 0), n = 1)
EcM_high_rec_consp <- pred_rec_consp %>% filter(myco == "EcM") %>% slice_min(abs(x - 100), n = 1)

# clogit has no emtrends support -- same manual delta-method slope extraction
# used for the recruitment joint-model/env-mod sections elsewhere in this script.
b_rec_consp <- coef(m_rec_consp); nm_rec_consp <- names(b_rec_consp)
int_term_rec_consp <- nm_rec_consp[grepl("consperc_equiv", nm_rec_consp, fixed = TRUE) & grepl("focal_mycoEcM", nm_rec_consp, fixed = TRUE)]
am_slope_rec_consp <- b_rec_consp["consperc_equiv"]
ecm_slope_rec_consp <- b_rec_consp["consperc_equiv"] + b_rec_consp[int_term_rec_consp]
ratio_rec_consp <- abs(ecm_slope_rec_consp) / abs(am_slope_rec_consp)

effect_rec_consp <- tibble(
  guild = c("AM", "EcM"),
  r_low = c(AM_low_rec_consp$prob, EcM_low_rec_consp$prob),
  r_high = c(AM_high_rec_consp$prob, EcM_high_rec_consp$prob),
  abs_change = r_high - r_low,
  rel_change_pct = 100 * abs_change / r_low,
  AM_EcM_slope_ratio = round(unname(ratio_rec_consp), 2)
)
effect_rec_consp
write.csv(effect_rec_consp, "Data_Recruitment_EffectSize_Conspecific_MAIN_v1.csv", row.names = FALSE)

################################################################################
# MODEL TABLE
################################################################################

tab_rec_consp <- tidy(m_rec_consp, conf.int = TRUE) %>%
  select(term, estimate, conf.low, conf.high, statistic, p.value) %>%
  rename(Term = term, Estimate = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         `z value` = statistic, `P-value` = p.value) %>%
  mutate(`P-value` = ifelse(`P-value` < 0.001, "<0.001", sprintf("%.3f", `P-value`)),
         across(c(Estimate, `Lower 95% CI`, `Upper 95% CI`), ~ signif(.x, 3)))
tab_rec_consp

cat("Done: 3 separate recruitment models fit (het, overall, consp).\n")
cat("n: het =", sum(!is.na(rec_dat_pct$hetperc_equiv)), " overall =", sum(!is.na(rec_dat_pct$mycperc_equiv)),
    " consp =", sum(!is.na(rec_dat_pct$consperc_equiv)), "\n")

################################################################################
######### FIGURE TYPE 2: PREDICTED + OBSERVED (JITTERED) USED/AVAILABLE #######
######### this is Extended Data Fig. 9 (recruitment panels), not a main figure#
################################################################################

set.seed(123)
rec_het_plot <- rec_dat_pct %>% filter(!is.na(hetperc_equiv)) %>% group_by(focal_myco) %>% sample_n(min(3000, n())) %>% ungroup() %>% mutate(myco = focal_myco)
rec_all_plot <- rec_dat_pct %>% filter(!is.na(mycperc_equiv)) %>% group_by(focal_myco) %>% sample_n(min(3000, n())) %>% ungroup() %>% mutate(myco = focal_myco)
rec_consp_plot <- rec_dat_pct %>% filter(!is.na(consperc_equiv)) %>% group_by(focal_myco) %>% sample_n(min(3000, n())) %>% ungroup() %>% mutate(myco = focal_myco)

# the actual Extended Data Fig. 9 panels are built from these points/
# prediction-line CSVs in 08_Extended_Data_Figures.R -- not built
# as ggplot objects here.

data_rec_withdata_points <- bind_rows(
  rec_het_plot %>% transmute(model = "heterospecific", pct = hetperc_equiv, myco = focal_myco, used),
  rec_all_plot %>% transmute(model = "overall", pct = mycperc_equiv, myco = focal_myco, used),
  rec_consp_plot %>% transmute(model = "conspecific", pct = consperc_equiv, myco = focal_myco, used)
)

# prediction line underneath the points above
data_rec_absolute <- bind_rows(
  pred_rec_het %>% mutate(model = "heterospecific"),
  pred_rec_overall %>% mutate(model = "overall"),
  pred_rec_consp %>% mutate(model = "conspecific")
) %>% select(model, pct = x, myco, prob, prob_lci, prob_uci)

write.csv(data_rec_withdata_points, "Data_Recruitment_WithData_Points_MAIN_v1.csv", row.names = FALSE)
write.csv(data_rec_absolute, "Data_Recruitment_WithData_PredictionLine_MAIN_v1.csv", row.names = FALSE)
cat("Saved recruitment's Extended Data Fig. 9 points/prediction-line CSVs\n")

################################################################################
######### FIGURE TYPE 4: MEDIAN-CENTERED, RAW LOG-ODDS SCALE, MANUAL ##########
######### DELTA-METHOD CI (mirrors growth/survival's Type 4 exactly) ##########
################################################################################
# Same centering idea as growth/survival's Type 4 -- but done by hand via
# coefficients + full covariance matrix (like partial_pred_clogit_single
# above), NOT emmeans::contrast(): a 200-point grid x 2 myco x ~14,000 match_id
# strata would blow past emmeans' reference-grid size limit (hit and solved
# this exact problem earlier in this project's environmental-modulation and
# absolute-component work). Left on the raw log-odds scale (not back-
# transformed to probability), for direct comparability with growth's RGR-
# units and survival's logit-units "vs. median" centered figures.

compute_centered_clogit <- function(model, data, comp_var, grid_x) {
  b <- coef(model); V <- as.matrix(vcov(model)); nm <- names(b); b[is.na(b)] <- 0
  int_term <- find_interaction_term(nm, comp_var)
  l_source_val <- median(data$l_source[data$used == 1], na.rm = TRUE)
  med_val <- median(data[[comp_var]][data$used == 1], na.rm = TRUE)
  build_eta_vec <- function(myco_lvl, x) {
    val <- setNames(numeric(length(b)), nm)
    if ("l_source" %in% nm) val["l_source"] <- l_source_val
    val[comp_var] <- x
    if (myco_lvl == "EcM" && !is.na(int_term)) val[int_term] <- x
    val
  }
  out <- data.frame()
  for (myco_lvl in c("AM", "EcM")) {
    c_ref <- build_eta_vec(myco_lvl, med_val)
    for (x in grid_x) {
      c_x <- build_eta_vec(myco_lvl, x)
      d <- c_x - c_ref
      est <- sum(d * b); se <- sqrt(as.numeric(t(d) %*% V %*% d))
      out <- rbind(out, data.frame(myco = myco_lvl, pct = x, diff = est, SE = se, lwr = est - 1.96*se, upr = est + 1.96*se))
    }
  }
  attr(out, "median_value") <- med_val
  out
}

grid_rec_het <- seq(quantile(rec_dat_pct$hetperc_equiv, 0.02, na.rm = TRUE), quantile(rec_dat_pct$hetperc_equiv, 0.98, na.rm = TRUE), length.out = 200)
grid_rec_all <- seq(quantile(rec_dat_pct$mycperc_equiv, 0.02, na.rm = TRUE), quantile(rec_dat_pct$mycperc_equiv, 0.98, na.rm = TRUE), length.out = 200)
grid_rec_consp <- seq(quantile(rec_dat_pct$consperc_equiv, 0.02, na.rm = TRUE), quantile(rec_dat_pct$consperc_equiv, 0.98, na.rm = TRUE), length.out = 200)

centered_rhet <- compute_centered_clogit(m_rec_het, rec_dat_pct %>% filter(!is.na(hetperc_equiv)), "hetperc_equiv", grid_rec_het)
centered_rall <- compute_centered_clogit(m_rec_overall, rec_dat_pct %>% filter(!is.na(mycperc_equiv)), "mycperc_equiv", grid_rec_all)
centered_rconsp <- compute_centered_clogit(m_rec_consp, rec_dat_pct %>% filter(!is.na(consperc_equiv)), "consperc_equiv", grid_rec_consp)

cat("Median composition% used as reference (recruitment): het =", attr(centered_rhet, "median_value"),
    " overall =", attr(centered_rall, "median_value"), " consp =", attr(centered_rconsp, "median_value"), "\n")

r4_het <- ggplot(centered_rhet, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Heterospecific Conmycorrhizal NCI",
       y = expression(atop("Relative log-odds", "of recruitment"))) +
  presentation_theme

r4_all <- ggplot(centered_rall, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conmycorrhizal NCI",
       y = expression(atop("Relative log-odds", "of recruitment"))) +
  presentation_theme

r4_consp <- ggplot(centered_rconsp, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conspecific NCI",
       y = expression(atop("Relative log-odds", "of recruitment"))) +
  presentation_theme

Fig_Recruitment_Centered_MAIN_v1 <- r4_het + r4_all + r4_consp +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") & compact_theme

# Not saved standalone -- r4_het/r4_all/r4_consp are reused below in the combined Fig1_Centered_MAIN_v1 (3 vital rates x 3 composition terms)

data_rec_centered <- bind_rows(
  centered_rhet %>% mutate(model = "heterospecific"),
  centered_rall %>% mutate(model = "overall"),
  centered_rconsp %>% mutate(model = "conspecific")
) %>% select(model, pct, myco, diff, SE, lwr, upr)
write.csv(data_rec_centered, "Data_Recruitment_Centered_MAIN_v1.csv", row.names = FALSE)
cat("Saved Fig_Recruitment_Centered_MAIN_v1.png/pdf + Data_Recruitment_Centered_MAIN_v1.csv (includes CI on the difference, log-odds scale)\n")
cat("Fig_Recruitment_Centered_MAIN_v1 (Type 4, log-odds) stays as-is -- it already used\n")
cat("compute_centered_clogit()'s correct contrast-gradient method, so it's not affected by the bug fixed below.\n")

################################################################################
######### FINAL MANUSCRIPT FIGURE 1: ONE FIGURE, 3 ROWS x 3 COLUMNS ############
######### row = composition term (conmyc-het / conmycorrhizal / conspecific), #
######### column = vital rate (growth / survival / recruitment) ##############
################################################################################
# Same p4_*/s4_*/r4_* panel objects already built above for the per-vital-rate
# Centered figures -- reused here, no new models or predictions -- just
# recombined into a single 3x3 figure: row 1 = conmyc-heterospecific
# (growth, survival, recruitment), row 2 = conmycorrhizal/overall (same 3),
# row 3 = conspecific (same 3).

# Column headers (Growth/Survival/Recruitment) added only to the top row,
# via local copies -- p4_het/s4_het/r4_het themselves are left unmodified
# since they're reused as-is in the standalone per-vital-rate Centered figures.
title_theme <- theme(plot.title = element_text(hjust = 0.5, face = "bold"))
row_het <- (p4_het + ggtitle("Growth") + title_theme) +
  (s4_het + ggtitle("Survival") + title_theme) +
  (r4_het + ggtitle("Recruitment") + title_theme) +
  plot_layout(ncol = 3)
row_all   <- p4_all   + s4_all   + r4_all   + plot_layout(ncol = 3)
row_consp <- p4_consp + s4_consp + r4_consp + plot_layout(ncol = 3)

Fig1_Centered_MAIN_v1 <- row_het / row_all / row_consp +
  plot_layout(guides = "collect") &
  theme(legend.position = "top") & compact_theme

Fig1_Centered_MAIN_v1 <- Fig1_Centered_MAIN_v1 + plot_annotation(tag_levels = "a")

ggsave("Fig1_Centered_MAIN_v1_10_01_26.pdf", Fig1_Centered_MAIN_v1, width = 270/25.4, height = 260/25.4, units = "in")
ggsave("Fig1_Centered_MAIN_v1_10_01_26.png", Fig1_Centered_MAIN_v1, width = 270/25.4, height = 260/25.4, units = "in", dpi = 600)

cat("Saved Fig1_Centered_MAIN_v1.png/pdf -- one figure, 3 rows (conmyc-het / conmycorrhizal / conspecific)\n")
cat("x 3 columns (growth / survival / recruitment); each panel reused directly from the Type-4 centered figures above.\n")

# Presentation version: same panels, same layout -- just WITHOUT compact_theme's
# manuscript-sized shrinking, so it keeps presentation_theme's own larger
# defaults (already baked into every panel when built, base_size = 18) for
# reading on a slide instead of in print. No new figure design, just a
# bigger-text render of the identical content.
Fig1_Centered_MAIN_v1_presentation <- row_het / row_all / row_consp +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")
Fig1_Centered_MAIN_v1_presentation <- Fig1_Centered_MAIN_v1_presentation + plot_annotation(tag_levels = "a")

ggsave("Fig1_Centered_MAIN_v1_10_01_26_presentation.pdf", Fig1_Centered_MAIN_v1_presentation, width = 378/25.4, height = 364/25.4, units = "in")
ggsave("Fig1_Centered_MAIN_v1_10_01_26_presentation.png", Fig1_Centered_MAIN_v1_presentation, width = 378/25.4, height = 364/25.4, units = "in", dpi = 600)
cat("Saved Fig1_Centered_MAIN_v1_10_01_26_presentation.png/pdf\n")

################################################################################
######### RECRUITMENT PREDICTION FIX (v2): ODDS RATIO vs. MEDIAN, ##############
######### CORRECT CONTRAST-GRADIENT CI (fixes a bug in Types 1-3) ##############
################################################################################
# partial_pred_clogit_single()'s CI used SE[eta(x)] (the gradient of the
# ABSOLUTE linear predictor: l_source held at its median PLUS x_val*coef),
# not SE[eta(x) - eta(x_med)] (the gradient of the CONTRAST, which should
# drop l_source entirely -- it's the same value on both sides and cancels --
# and weight the composition term by (x_val - x_med), not x_val alone).
# point estimates (the line itself) were correct; only the CI band was wrong.
# this bug was copied in verbatim from Main_Models_and_Figures_08_20_26.R, so
# it predates this script. doesn't touch model coefficients, slopes,
# p-values, the joint-contrast tables, or any AM/EcM conclusion -- none of
# those ever used this function. no models are refit here; m_rec_het/
# m_rec_overall/m_rec_consp and rec_dat_pct are reused exactly as already
# fit above.
#
# compute_centered_clogit() (used for the existing Type 4 figure) already
# does this correctly: it builds the FULL fixed-effect vector at x and at
# the median, and takes the CONTRAST of the vectors (d <- c_x - c_ref)
# before computing SE -- l_source cancels automatically, and the composition
# term's effective weight is (x - x_med) by construction. reusing it as-is
# here, just exponentiated to an odds ratio instead of left on the log-odds
# scale.

compute_OR_clogit <- function(model, data, comp_var, grid_x) {
  out <- compute_centered_clogit(model, data, comp_var, grid_x)  # already-correct contrast + SE, unchanged
  out$OR <- exp(out$diff); out$OR_lwr <- exp(out$lwr); out$OR_upr <- exp(out$upr)
  out
}

pred_rec_het_v2 <- compute_OR_clogit(m_rec_het, rec_dat_pct %>% filter(!is.na(hetperc_equiv)), "hetperc_equiv", grid_rec_het)
pred_rec_overall_v2 <- compute_OR_clogit(m_rec_overall, rec_dat_pct %>% filter(!is.na(mycperc_equiv)), "mycperc_equiv", grid_rec_all)
pred_rec_consp_v2 <- compute_OR_clogit(m_rec_consp, rec_dat_pct %>% filter(!is.na(consperc_equiv)), "consperc_equiv", grid_rec_consp)

## ---- verification: OR = 1 and CI collapses to 1 exactly at the median ----
cat("\n=== VERIFICATION: OR = 1, CI collapses to 1, at each median reference ===\n")
verify_or_at_median <- function(model, data, comp_var, label) {
  med <- median(data[[comp_var]][data$used == 1], na.rm = TRUE)
  chk <- compute_OR_clogit(model, data, comp_var, med)
  cat("\n---", label, "--- median", comp_var, "=", med, "\n")
  print(chk[, c("myco", "diff", "SE", "OR", "OR_lwr", "OR_upr")])
}
verify_or_at_median(m_rec_het, rec_dat_pct %>% filter(!is.na(hetperc_equiv)), "hetperc_equiv", "heterospecific")
verify_or_at_median(m_rec_overall, rec_dat_pct %>% filter(!is.na(mycperc_equiv)), "mycperc_equiv", "overall")
verify_or_at_median(m_rec_consp, rec_dat_pct %>% filter(!is.na(consperc_equiv)), "consperc_equiv", "conspecific")

## ---- Figure 1 (v2): main three-panel OR figure ----
make_rec_panel_OR <- function(pred_df, x_lab) {
  ggplot(pred_df, aes(x = pct, y = OR, colour = myco, fill = myco)) +
    geom_ribbon(aes(ymin = OR_lwr, ymax = OR_upr), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 1.3) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
    labs(x = x_lab, y = "Recruitment odds ratio relative to median composition") +
    presentation_theme
}

r1_het_v2 <- make_rec_panel_OR(pred_rec_het_v2, "% Heterospecific Conmycorrhizal NCI (10 m)")
r1_all_v2 <- make_rec_panel_OR(pred_rec_overall_v2, "% Conmycorrhizal NCI (10 m)")
r1_consp_v2 <- make_rec_panel_OR(pred_rec_consp_v2, "% Conspecific NCI (10 m)")

Fig_Recruitment_Absolute_v2 <- r1_het_v2 + r1_all_v2 + r1_consp_v2 +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") & compact_theme

ggsave("Fig_Recruitment_Absolute_v2.pdf", Fig_Recruitment_Absolute_v2, width = 270/25.4, height = 90/25.4, units = "in")
ggsave("Fig_Recruitment_Absolute_v2.png", Fig_Recruitment_Absolute_v2, width = 270/25.4, height = 90/25.4, units = "in", dpi = 600)

data_rec_absolute_v2 <- bind_rows(
  pred_rec_het_v2 %>% mutate(model = "heterospecific"),
  pred_rec_overall_v2 %>% mutate(model = "overall"),
  pred_rec_consp_v2 %>% mutate(model = "conspecific")
) %>% select(model, pct, myco, OR, OR_lwr, OR_upr, diff, SE, lwr, upr)
write.csv(data_rec_absolute_v2, "Data_Recruitment_Absolute_v2.csv", row.names = FALSE)
cat("Saved Fig_Recruitment_Absolute_v2.png/pdf + Data_Recruitment_Absolute_v2.csv\n")

## ---- Figure 2 (v2): observed-data overlay ----
# The raw "used" outcome (0/1) has no natural position on an OR scale (OR
# ranges over positive reals; used/available is a binary label) -- rescaled
# into the OR panel's own plotted range purely as a density indicator (used=0
# near the bottom, used=1 near the top), the same visual role the 0/1 jitter
# always played on the old probability-scale panel. These points are NOT
# aligned to the OR value scale and should not be read off it.
make_rec_panel_OR_withdata <- function(pred_df, raw_df, x_col, x_lab) {
  or_range <- range(c(pred_df$OR_lwr, pred_df$OR_upr), na.rm = TRUE)
  raw_df <- raw_df %>% mutate(used_rescaled = or_range[1] + used * diff(or_range))
  ggplot() +
    geom_jitter(data = raw_df, aes(x = .data[[x_col]], y = used_rescaled, color = focal_myco),
                width = 0, height = 0.035 * diff(or_range), alpha = 0.05, size = 0.35) +
    geom_ribbon(data = pred_df, aes(x = pct, ymin = OR_lwr, ymax = OR_upr, fill = myco), alpha = 0.05, color = NA) +
    geom_line(data = pred_df, aes(x = pct, y = OR, color = myco), linewidth = 2) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
    labs(x = x_lab, y = "Recruitment odds ratio relative to median composition") +
    presentation_theme + theme(legend.position = "top")
}

r2_het_v2 <- make_rec_panel_OR_withdata(pred_rec_het_v2, rec_het_plot, "hetperc_equiv", "% Heterospecific Conmycorrhizal NCI (10 m)")
r2_all_v2 <- make_rec_panel_OR_withdata(pred_rec_overall_v2, rec_all_plot, "mycperc_equiv", "% Conmycorrhizal NCI (10 m)")
r2_consp_v2 <- make_rec_panel_OR_withdata(pred_rec_consp_v2, rec_consp_plot, "consperc_equiv", "% Conspecific NCI (10 m)")

Fig_Recruitment_WithData_v2 <- r2_het_v2 + r2_all_v2 + r2_consp_v2 +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") & compact_theme

ggsave("Fig_Recruitment_WithData_v2.pdf", Fig_Recruitment_WithData_v2, width = 270/25.4, height = 90/25.4, units = "in")
ggsave("Fig_Recruitment_WithData_v2.png", Fig_Recruitment_WithData_v2, width = 270/25.4, height = 90/25.4, units = "in", dpi = 600)

data_rec_withdata_points_v2 <- bind_rows(
  rec_het_plot %>% transmute(model = "heterospecific", pct = hetperc_equiv, myco = focal_myco, used),
  rec_all_plot %>% transmute(model = "overall", pct = mycperc_equiv, myco = focal_myco, used),
  rec_consp_plot %>% transmute(model = "conspecific", pct = consperc_equiv, myco = focal_myco, used)
)
write.csv(data_rec_withdata_points_v2, "Data_Recruitment_WithData_Points_v2.csv", row.names = FALSE)
write.csv(data_rec_absolute_v2, "Data_Recruitment_WithData_PredictionLine_v2.csv", row.names = FALSE)
cat("Saved Fig_Recruitment_WithData_v2.png/pdf + underlying points/prediction-line CSVs\n")

## ---- Figure 3 (v2): per-site overlay + corrected CSV ----
pred_site_rec_OR <- function(x_col, base_data) {
  purrr::map_dfr(unique(base_data$site), function(s) {
    site_data <- base_data %>% filter(site == s)
    m_s <- tryCatch(fit_rec_clogit(x_col, site_data), error = function(e) NULL)
    if (is.null(m_s)) return(tibble())
    used_s <- site_data %>% filter(used == 1)
    if (nrow(used_s) < 2) return(tibble())
    grid_s <- seq(quantile(used_s[[x_col]], 0.02, na.rm = TRUE), quantile(used_s[[x_col]], 0.98, na.rm = TRUE), length.out = 100)
    pred <- tryCatch(compute_OR_clogit(m_s, site_data, x_col, grid_s), error = function(e) NULL)
    if (is.null(pred)) return(tibble())
    pred %>% mutate(site = s)
  })
}

pred_site_rec_het_v2 <- pred_site_rec_OR("hetperc_equiv", rec_dat_pct %>% filter(!is.na(hetperc_equiv)))
pred_site_rec_all_v2 <- pred_site_rec_OR("mycperc_equiv", rec_dat_pct %>% filter(!is.na(mycperc_equiv)))
pred_site_rec_consp_v2 <- pred_site_rec_OR("consperc_equiv", rec_dat_pct %>% filter(!is.na(consperc_equiv)))

make_rec_panel_sites_OR <- function(pred_site_df, pred_pooled_df, x_lab) {
  ggplot() +
    geom_line(data = pred_site_df, aes(x = pct, y = OR, colour = myco, group = interaction(site, myco)), alpha = 0.3, linewidth = 0.4, show.legend = FALSE) +
    geom_line(data = pred_pooled_df, aes(x = pct, y = OR, colour = myco), linewidth = 2.2) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.5) +
    scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") +
    labs(x = x_lab, y = "Recruitment odds ratio relative to median composition") +
    presentation_theme
}

r3_het_v2 <- make_rec_panel_sites_OR(pred_site_rec_het_v2, pred_rec_het_v2, "% Heterospecific Conmycorrhizal NCI (10 m)")
r3_all_v2 <- make_rec_panel_sites_OR(pred_site_rec_all_v2, pred_rec_overall_v2, "% Conmycorrhizal NCI (10 m)")
r3_consp_v2 <- make_rec_panel_sites_OR(pred_site_rec_consp_v2, pred_rec_consp_v2, "% Conspecific NCI (10 m)")

Fig_Recruitment_SitesOverlay_v2 <- r3_het_v2 + r3_all_v2 + r3_consp_v2 +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") & compact_theme

ggsave("Fig_Recruitment_SitesOverlay_v2.pdf", Fig_Recruitment_SitesOverlay_v2, width = 270/25.4, height = 90/25.4, units = "in")
ggsave("Fig_Recruitment_SitesOverlay_v2.png", Fig_Recruitment_SitesOverlay_v2, width = 270/25.4, height = 90/25.4, units = "in", dpi = 600)

data_rec_sitesoverlay_v2 <- bind_rows(
  pred_site_rec_het_v2 %>% mutate(model = "heterospecific"),
  pred_site_rec_all_v2 %>% mutate(model = "overall"),
  pred_site_rec_consp_v2 %>% mutate(model = "conspecific")
) %>% select(model, pct, myco, site, OR, OR_lwr, OR_upr, diff, SE, lwr, upr)
write.csv(data_rec_sitesoverlay_v2, "Data_Recruitment_SitesOverlay_v2.csv", row.names = FALSE)
cat("Saved Fig_Recruitment_SitesOverlay_v2.png/pdf + Data_Recruitment_SitesOverlay_v2.csv\n")

cat("\nRecruitment prediction fix (v2) complete. No models refit, no coefficients/slopes/\n")
cat("joint-contrasts touched. Nothing under _MAIN_v1 names was overwritten.\n")

################################################################################
######### RESULTS TABLE + EXCEL WORKBOOK ########################################
################################################################################

make_slope_table_clogit <- function(model, data, comp_var, model_label) {
  b <- coef(model); V <- vcov(model); nm <- names(b)
  int_term <- find_interaction_term(nm, comp_var)
  est_am <- b[[comp_var]]; se_am <- sqrt(V[comp_var, comp_var])
  est_ec <- b[[comp_var]] + b[[int_term]]
  se_ec <- sqrt(V[comp_var, comp_var] + V[int_term, int_term] + 2 * V[comp_var, int_term])
  p_am <- 2 * pnorm(-abs(est_am / se_am)); p_ec <- 2 * pnorm(-abs(est_ec / se_ec))
  slopes <- data.frame(
    model = model_label, myco = c("AM", "EcM"), estimate = c(est_am, est_ec), SE = c(se_am, se_ec),
    lwr = c(est_am - 1.96*se_am, est_ec - 1.96*se_ec), upr = c(est_am + 1.96*se_am, est_ec + 1.96*se_ec),
    p_value = c(p_am, p_ec)
  )
  # AM - EcM contrast (same sign convention as growth/survival's emtrends pairwise "AM - EcM")
  contrast_est <- -b[[int_term]]; contrast_se <- sqrt(V[int_term, int_term])
  contrast_row <- data.frame(
    model = model_label, myco = "AM-EcM contrast", estimate = contrast_est, SE = contrast_se,
    lwr = contrast_est - 1.96*contrast_se, upr = contrast_est + 1.96*contrast_se,
    p_value = 2 * pnorm(-abs(contrast_est / contrast_se))
  )
  info_row <- data.frame(
    model = model_label, myco = NA, estimate = NA, SE = NA, lwr = NA, upr = NA, p_value = NA,
    n = nrow(data), n_sites = length(unique(data$site)), n_strata = length(unique(data$match_id))
  )
  slopes$n <- NA; slopes$n_sites <- NA; slopes$n_strata <- NA
  contrast_row$n <- NA; contrast_row$n_sites <- NA; contrast_row$n_strata <- NA
  rbind(slopes, contrast_row, info_row)
}

tab_rhet <- make_slope_table_clogit(m_rec_het, rec_dat_pct %>% filter(!is.na(hetperc_equiv)), "hetperc_equiv", "heterospecific")
tab_rall <- make_slope_table_clogit(m_rec_overall, rec_dat_pct %>% filter(!is.na(mycperc_equiv)), "mycperc_equiv", "overall")
tab_rconsp <- make_slope_table_clogit(m_rec_consp, rec_dat_pct %>% filter(!is.na(consperc_equiv)), "consperc_equiv", "conspecific")

Table_Recruitment_MAIN_v1 <- rbind(tab_rhet, tab_rall, tab_rconsp)
write.csv(Table_Recruitment_MAIN_v1, "Table_Recruitment_MAIN_v1.csv", row.names = FALSE)
cat("\n=== Table_Recruitment_MAIN_v1.csv ===\n")
print(Table_Recruitment_MAIN_v1, digits = 4)

make_full_model_table_clogit <- function(model, label) {
  tidy(model, exponentiate = TRUE, conf.int = TRUE) %>%
    select(term, estimate, conf.low, conf.high, p.value) %>%
    rename(Term = term, OR = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high, `P-value` = p.value) %>%
    mutate(Model = label, .before = 1)
}

full_tab_rhet <- make_full_model_table_clogit(m_rec_het, "heterospecific")
full_tab_rall <- make_full_model_table_clogit(m_rec_overall, "overall")
full_tab_rconsp <- make_full_model_table_clogit(m_rec_consp, "conspecific")

write_xlsx(
  list(
    Summary = Table_Recruitment_MAIN_v1,
    Heterospecific_FullModel = full_tab_rhet,
    Overall_FullModel = full_tab_rall,
    Conspecific_FullModel = full_tab_rconsp
  ),
  path = "Table_Recruitment_MAIN_v1.xlsx"
)
cat("Saved Table_Recruitment_MAIN_v1.xlsx -- 4 tabs: Summary, Heterospecific_FullModel, Overall_FullModel, Conspecific_FullModel\n")

################################################################################
######### JOINT PERCENTAGE-MODEL COMPONENT CONTRASTS (RECRUITMENT) #############
################################################################################
# Same contrast logic as growth/survival, adapted to clogit: consp% and
# cmhs% enter the SAME model together (raw, unscaled percentages -- matching
# every other recruitment model in this script; a coefficient here IS
# already per-1-percentage-point, so no SD back-transform is needed the way
# growth/survival's scale()'d models require). Standalone forest plot only.

m_rec_jointpct <- fit_or_load("m_rec_jointpct_MAIN_v1.rds",
  clogit(used ~ l_source + consperc_equiv + focal_myco:consperc_equiv + hetperc_equiv + focal_myco:hetperc_equiv + strata(match_id),
         data = rec_dat_pct %>% filter(!is.na(consperc_equiv), !is.na(hetperc_equiv)), method = "efron")
)
cat("\nJoint recruitment model: n =", nrow(rec_dat_pct %>% filter(!is.na(consperc_equiv), !is.na(hetperc_equiv))), "\n")
summary(m_rec_jointpct)
check_collinearity(m_rec_jointpct)

nm_jr <- names(coef(m_rec_jointpct))
cmhs_main_r <- "hetperc_equiv"; consp_main_r <- "consperc_equiv"
cmhs_int_r <- nm_jr[grepl("hetperc_equiv", nm_jr, fixed = TRUE) & grepl("focal_mycoEcM", nm_jr, fixed = TRUE)]
consp_int_r <- nm_jr[grepl("consperc_equiv", nm_jr, fixed = TRUE) & grepl("focal_mycoEcM", nm_jr, fixed = TRUE)]
stopifnot(length(cmhs_int_r) == 1, length(consp_int_r) == 1)

rc1 <- joint_contrast(m_rec_jointpct, setNames(list(1), cmhs_main_r), setNames(list(1, 1), c(cmhs_main_r, cmhs_int_r)),
                       "Conmycorrhizal heterospecific - heteromycorrhizal heterospecific", is_clogit = TRUE)
rc2 <- joint_contrast(m_rec_jointpct, setNames(list(1), consp_main_r), setNames(list(1, 1), c(consp_main_r, consp_int_r)),
                       "Conspecific - heteromycorrhizal heterospecific", is_clogit = TRUE)
rc3 <- joint_contrast(m_rec_jointpct, setNames(list(1, -1), c(consp_main_r, cmhs_main_r)),
                       setNames(list(1, 1, -1, -1), c(consp_main_r, consp_int_r, cmhs_main_r, cmhs_int_r)),
                       "Conspecific - Conmycorrhizal heterospecific", is_clogit = TRUE)

Table_Recruitment_JointContrasts_v1 <- rbind(rc1, rc2, rc3)
write.csv(Table_Recruitment_JointContrasts_v1, "Table_Recruitment_JointContrasts_MAIN_v1.csv", row.names = FALSE)
cat("\n=== Table_Recruitment_JointContrasts_MAIN_v1.csv (log-odds per 1 percentage point) ===\n")
print(Table_Recruitment_JointContrasts_v1, digits = 4)

################################################################################
######### ENVIRONMENTAL MODULATION (cmhs x myco x env_var) #####################
################################################################################
# the 4 variables i carry into the main paper, out of everything i screened:
# between-site = site_aet, total N (site_mean_N_0_30); within-site = N
# mineralization (env_N_min_total), phosphorus (env_P). nitrate (env_NO3)
# isn't a headline result -- it's in the additional/screening tier, fit and
# reported on its own in 06_Supplementary_Models_And_Figures.R alongside the other additional-tier
# variables; deliberately not fit or plotted here so it doesn't get refit a
# second time. same cmhs*myco*env_var model, same formula conventions, and
# the same cached .rds files already fit and validated during screening --
# reused here via fit_or_load (loads if present, fits fresh with the
# identical formula otherwise, so this section still works on its own even
# if those files ever go missing). base data reused directly from the
# growth/survival/recruitment sections above -- rgr_all_het/surv_all_het/
# rec_dat_pct already carry every env_*/site_* column, no rebuild needed.

envmod_vars <- list(
  env_N_min_total  = list(scale_type = "within",  growth_file = "m_envmod_within_Nmin.rds",
                            surv_file = "m_envmod_surv_within_env_N_min_total.rds",
                            rec_file  = "m_envmod_recruit_within_env_N_min_total.rds",
                            label = "Net N mineralization (mg N/kg)"),
  env_P            = list(scale_type = "within",  growth_file = "m_envmod_within_P.rds",
                            surv_file = "m_envmod_surv_within_env_P.rds",
                            rec_file  = "m_envmod_recruit_within_env_P.rds",
                            label = "Bray-extractable soil P (mg/kg)"),
  site_aet         = list(scale_type = "between", growth_file = "m_envmod_between_aet.rds",
                            surv_file = "m_envmod_surv_between_site_aet.rds",
                            rec_file  = "m_envmod_recruit_between_site_aet.rds",
                            label = "AET (mm/yr)"),
  site_mean_N_0_30 = list(scale_type = "between", growth_file = "m_envmod_between_siteN.rds",
                            surv_file = "m_envmod_surv_between_site_mean_N_0_30.rds",
                            rec_file  = "m_envmod_recruit_between_site_mean_N_0_30.rds",
                            label = "Total soil N (g/kg)")
)

envmod_growth_form <- function(env_var) as.formula(paste0(
  "rgr ~ scale(nci.conmycdiffspp.10) * myco * scale(", env_var, ") + scale(log_NCI10) + scale(log_dbh1) + major_clade + (1 | site) + (1 | latin)"
))
envmod_surv_form <- function(env_var) as.formula(paste0(
  "surv ~ scale(nci.conmycdiffspp.10) * myco * scale(", env_var, ") + scale(log_NCI10) + scale(log_dbh1) + major_clade + (1 | site) + (1 | latin)"
))
envmod_rec_form <- function(env_var) as.formula(paste0(
  "used ~ l_source + hetperc_equiv * focal_myco * ", env_var, " + strata(match_id)"
))

## ---- slope-curve + panel helpers (cmhs slope across the env_var's own range) ----

get_envmod_slope_lmer <- function(model, data, env_var, n_grid = 40, grid = NULL) {
  if (is.null(grid)) grid <- seq(quantile(data[[env_var]], 0.02, na.rm = TRUE), quantile(data[[env_var]], 0.98, na.rm = TRUE), length.out = n_grid)
  form <- as.formula(paste0("~ myco | ", env_var))
  tr <- as.data.frame(emtrends(model, form, var = "nci.conmycdiffspp.10", at = setNames(list(grid), env_var), data = data))
  trend_col <- names(tr)[grepl("trend", names(tr))]
  data.frame(env_raw = tr[[env_var]], myco = tr$myco, slope = tr[[trend_col]], lwr = tr$asymp.LCL, upr = tr$asymp.UCL)
}

get_envmod_slope_clogit <- function(model, data, env_var, n_grid = 40, grid = NULL) {
  b <- coef(model); V <- as.matrix(vcov(model)); nm <- names(b); b[is.na(b)] <- 0
  triple <- nm[grepl("hetperc_equiv", nm, fixed = TRUE) & grepl("focal_mycoEcM", nm, fixed = TRUE) & grepl(env_var, nm, fixed = TRUE)]
  myco_focal <- nm[grepl("hetperc_equiv", nm, fixed = TRUE) & grepl("focal_mycoEcM", nm, fixed = TRUE) & !grepl(env_var, nm, fixed = TRUE)]
  focal_env <- nm[grepl("hetperc_equiv", nm, fixed = TRUE) & grepl(env_var, nm, fixed = TRUE) & !grepl("focal_mycoEcM", nm, fixed = TRUE)]
  if (is.null(grid)) grid <- seq(quantile(data[[env_var]], 0.02, na.rm = TRUE), quantile(data[[env_var]], 0.98, na.rm = TRUE), length.out = n_grid)
  out <- data.frame()
  for (z in grid) {
    c_am <- setNames(numeric(length(b)), nm); c_am["hetperc_equiv"] <- 1; c_am[focal_env] <- z
    est_am <- sum(c_am * b); se_am <- sqrt(as.numeric(t(c_am) %*% V %*% c_am))
    c_ec <- c_am; c_ec[myco_focal] <- c_ec[myco_focal] + 1; c_ec[triple] <- c_ec[triple] + z
    est_ec <- sum(c_ec * b); se_ec <- sqrt(as.numeric(t(c_ec) %*% V %*% c_ec))
    out <- rbind(out,
      data.frame(env_raw = z, myco = "AM", slope = est_am, lwr = est_am - 1.96*se_am, upr = est_am + 1.96*se_am),
      data.frame(env_raw = z, myco = "EcM", slope = est_ec, lwr = est_ec - 1.96*se_ec, upr = est_ec + 1.96*se_ec))
  }
  out
}

# Per-site dots: evaluates the SAME fitted trend curve (via get_envmod_slope_lmer/
# _clogit's `grid` argument) at each site's median observed env_var value, rather
# than fitting an independent per-site slope -- these models only have random
# INTERCEPTS for site (recruitment's clogit can't have a site random effect at
# all, since it's conditioned out within each matched stratum), so there is no
# independently-estimated per-site slope to plot. A dot therefore shows where
# that site sits on the one shared population-level curve, not a separate effect.
get_envmod_site_dots <- function(data, env_var, slope_fun, model) {
  site_meds <- data %>%
    group_by(site) %>%
    summarise(med = median(.data[[env_var]], na.rm = TRUE), .groups = "drop")
  dots <- slope_fun(model, data, env_var, grid = site_meds$med)
  dots %>% left_join(site_meds %>% rename(env_raw = med), by = "env_raw")
}

# display names for sites where my plotting-convention code differs from the
# label i actually want shown in figures (WIND -> WFDP, TY -> TRC); any site
# not listed here just keeps its own uppercased code.
site_display_names <- c(WIND = "WFDP", TYSON = "TRC")

site_display_label <- function(site) {
  code <- toupper(as.character(site))
  ifelse(code %in% names(site_display_names), unname(site_display_names[code]), code)
}

make_envmod_panel <- function(df, x_lab, y_lab, rug_data = NULL) {
  p <- ggplot(df, aes(x = env_raw, y = slope, colour = myco, fill = myco)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 1.1) +
    scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
    labs(x = x_lab, y = y_lab) + presentation_theme
  if (!is.null(rug_data)) {
    # Between-site variables (one value per site -- Figures 2/3): no on-curve
    # dots, no site-name text in the panel at all -- just a tick mark at each
    # site's exact x value. Site identities/order are reported in the figure
    # caption instead (one fixed left-to-right order per row, since every
    # panel in a row shares the same x-axis variable) -- simpler than
    # labeling 8 closely-spaced sites directly in a compact panel.
    p <- p + geom_rug(data = rug_data, aes(x = env_raw), sides = "t", inherit.aes = FALSE,
                       colour = "grey30", linewidth = 0.5, length = unit(0.05, "npc"))
  }
  p
}

get_envmod_triple_p <- function(model) {
  s <- summary(model)$coefficients
  nm <- rownames(s)
  triple <- nm[grepl(":", nm) & lengths(regmatches(nm, gregexpr(":", nm))) >= 2]
  list(term = triple[1], estimate = s[triple[1], 1], se = s[triple[1], 2], p = s[triple[1], ncol(s)])
}

# AM's rate of change (how much AM's cmhs slope shifts per unit of the env
# variable) IS a single row -- the pure 2-way cmhs:env_var interaction --
# read directly, no combination needed. EcM's rate of change is NOT a single
# row; it's that same 2-way term PLUS the 3-way cmhs:mycoEcM:env_var term,
# combined via the model's full covariance matrix. For clogit, focal_mycoEcM's
# own coefficient is structurally NA (conditioned out within strata) -- zero
# it before summing, since 0*NA=NA in R would otherwise poison the whole
# combination even though that term's weight is 0.
get_envmod_rate_of_change <- function(model, env_var, is_clogit = FALSE) {
  if (is_clogit) {
    b <- coef(model); b[is.na(b)] <- 0; V <- as.matrix(vcov(model)); nm <- names(b)
    two_way <- nm[grepl("hetperc_equiv", nm, fixed = TRUE) & grepl(env_var, nm, fixed = TRUE) & !grepl("focal_mycoEcM", nm, fixed = TRUE)]
    three_way <- nm[grepl("hetperc_equiv", nm, fixed = TRUE) & grepl(env_var, nm, fixed = TRUE) & grepl("focal_mycoEcM", nm, fixed = TRUE)]
  } else {
    b <- fixef(model); V <- as.matrix(vcov(model)); nm <- names(b)
    two_way <- nm[grepl("nci.conmycdiffspp.10", nm, fixed = TRUE) & grepl(env_var, nm, fixed = TRUE) & !grepl("mycoEcM", nm, fixed = TRUE)]
    three_way <- nm[grepl("nci.conmycdiffspp.10", nm, fixed = TRUE) & grepl(env_var, nm, fixed = TRUE) & grepl("mycoEcM", nm, fixed = TRUE)]
  }
  stopifnot(length(two_way) == 1, length(three_way) == 1)
  am_est <- unname(b[two_way]); am_se <- sqrt(V[two_way, two_way]); am_p <- 2 * pnorm(-abs(am_est / am_se))
  grad <- setNames(rep(0, length(b)), nm); grad[two_way] <- 1; grad[three_way] <- 1
  ecm_est <- unname(sum(grad * b)); ecm_se <- sqrt(as.numeric(t(grad) %*% V %*% grad)); ecm_p <- 2 * pnorm(-abs(ecm_est / ecm_se))
  list(AM_rate = am_est, AM_p = am_p, EcM_rate = ecm_est, EcM_p = ecm_p)
}

## ---- main loop over the 5 variables ----

envmod_summary_rows <- list()
envmod_panels <- list()
envmod_models <- list()

for (vname in names(envmod_vars)) {
  v <- envmod_vars[[vname]]
  cat("\n=== Environmental modulation:", vname, "(", v$scale_type, ") ===\n")

  m_g <- fit_or_load(v$growth_file, lmer(envmod_growth_form(vname), data = rgr_all_het %>% filter(!is.na(.data[[vname]])), REML = TRUE))
  check_collinearity(m_g)
  g_data <- rgr_all_het %>% filter(!is.na(.data[[vname]]))
  g_curve <- get_envmod_slope_lmer(m_g, g_data, vname)
  g_dots  <- get_envmod_site_dots(g_data, vname, get_envmod_slope_lmer, m_g)
  g_triple <- get_envmod_triple_p(m_g)
  g_rate <- get_envmod_rate_of_change(m_g, vname)
  # Between-site variables (site_aet, site_mean_N_0_30 -- Figure 2) get a top
  # rug of tick marks at each site's exact x value, labeled with the site's
  # display name -- there's only one value per site, so the tick is exact,
  # not a median approximation. Shown on the growth (first) column only --
  # survival/recruitment share the exact same sites/x-positions within a row,
  # so repeating the ticks+labels on every column would be redundant. Within-
  # site variables (env_N_min_total, env_P -- Figure 3) get neither dots nor
  # ticks at all, since there the site value is only ever an approximation
  # (the site's median within-site value).
  is_between <- v$scale_type == "between"
  p_g <- make_envmod_panel(g_curve, v$label, "Growth: HC slope",
                            rug_data = if (is_between) g_dots else NULL)

  m_s <- fit_or_load(v$surv_file, glmer(envmod_surv_form(vname), data = surv_all_het %>% filter(!is.na(.data[[vname]])),
                                          family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
  check_collinearity(m_s)
  check_overdispersion(m_s)
  s_data <- surv_all_het %>% filter(!is.na(.data[[vname]]))
  s_curve <- get_envmod_slope_lmer(m_s, s_data, vname)
  s_triple <- get_envmod_triple_p(m_s)
  s_rate <- get_envmod_rate_of_change(m_s, vname)
  p_s <- make_envmod_panel(s_curve, v$label, "Survival: HC slope")

  r_data <- rec_dat_pct %>% filter(!is.na(hetperc_equiv), !is.na(.data[[vname]]))
  m_r <- fit_or_load(v$rec_file, clogit(envmod_rec_form(vname), data = r_data, method = "efron"))
  check_collinearity_safe(m_r, paste0(vname, " recruitment"))
  r_curve <- get_envmod_slope_clogit(m_r, r_data, vname)
  r_triple <- get_envmod_triple_p(m_r)
  r_rate <- get_envmod_rate_of_change(m_r, vname, is_clogit = TRUE)
  p_r <- make_envmod_panel(r_curve, v$label, "Recruitment: HC slope")

  envmod_panels[[vname]] <- list(g = p_g, s = p_s, r = p_r)
  envmod_models[[vname]] <- list(g = m_g, s = m_s, r = m_r)

  for (vr in list(list(lab = "growth", curve = g_curve, triple = g_triple, rate = g_rate, n = nobs(m_g), data = g_data),
                   list(lab = "survival", curve = s_curve, triple = s_triple, rate = s_rate, n = nobs(m_s), data = s_data),
                   list(lab = "recruitment", curve = r_curve, triple = r_triple, rate = r_rate, n = nrow(r_data), data = r_data))) {
    am_row <- vr$curve %>% filter(myco == "AM")
    ec_row <- vr$curve %>% filter(myco == "EcM")
    sites_used <- sort(unique(as.character(vr$data$site)))
    envmod_summary_rows[[paste(vname, vr$lab)]] <- data.frame(
      variable = vname, scale_type = v$scale_type, vital_rate = vr$lab, n = vr$n,
      n_sites = length(sites_used), site_names = paste(sites_used, collapse = ", "),
      triple_interaction_term = vr$triple$term, triple_estimate = vr$triple$estimate,
      triple_SE = vr$triple$se, triple_p = vr$triple$p, significant = vr$triple$p < 0.05,
      AM_slope_low = am_row$slope[1], AM_slope_high = am_row$slope[nrow(am_row)],
      EcM_slope_low = ec_row$slope[1], EcM_slope_high = ec_row$slope[nrow(ec_row)],
      AM_rate_of_change = vr$rate$AM_rate, AM_rate_of_change_p = vr$rate$AM_p,
      EcM_rate_of_change = vr$rate$EcM_rate, EcM_rate_of_change_p = vr$rate$EcM_p
    )
  }
}

Table_EnvMod_Summary_MAIN_v1 <- do.call(rbind, envmod_summary_rows)
rownames(Table_EnvMod_Summary_MAIN_v1) <- NULL
Table_EnvMod_Summary_MAIN_v1 <- Table_EnvMod_Summary_MAIN_v1 %>% arrange(scale_type, variable, vital_rate)

write_xlsx(list(Summary = Table_EnvMod_Summary_MAIN_v1), path = "Table_EnvMod_Summary_MAIN_v1.xlsx")
write.csv(Table_EnvMod_Summary_MAIN_v1, "Table_EnvMod_Summary_MAIN_v1.csv", row.names = FALSE)

cat("\n\n=== Table_EnvMod_Summary_MAIN_v1.xlsx/csv (", nrow(Table_EnvMod_Summary_MAIN_v1), "rows: 4 variables x 3 vital rates) ===\n")
print(Table_EnvMod_Summary_MAIN_v1, digits = 4)

################################################################################
######### FULL COEFFICIENT TABLES, 4 MAIN VARIABLES (R2/concordance incl.) #####
################################################################################
# Full per-term fixed-effect tables (every term, not just the triple
# interaction) for the 4 variables actually in Fig2/Fig3 -- reuses the SAME
# models fit in the loop above (envmod_models), no refitting. make_full_model_table/
# make_full_model_table_clogit are the same helpers already used for
# Table_Growth/Survival/Recruitment_MAIN_v1.xlsx above; R2/concordance rows
# appended here to match the convention used everywhere in 06_Supplementary_Models_And_Figures.R.

append_r2 <- function(tab, model) {
  r2 <- r2_nakagawa(model)
  est_col <- if ("OR" %in% names(tab)) "OR" else "Estimate"
  extra <- tibble(Model = tab$Model[1], Term = c("Marginal R2", "Conditional R2"))
  extra[[est_col]] <- c(signif(r2$R2_marginal, 3), signif(r2$R2_conditional, 3))
  bind_rows(tab, extra)
}
append_concordance <- function(tab, model) {
  bind_rows(tab, tibble(Model = tab$Model[1], Term = "Concordance",
                         OR = unname(signif(model$concordance["concordance"], 4))))
}

envmod_coef_sheets <- list()
for (vname in names(envmod_vars)) {
  m <- envmod_models[[vname]]
  envmod_coef_sheets[[paste0(vname, "_growth")]]      <- append_r2(make_full_model_table(m$g, vname), m$g)
  envmod_coef_sheets[[paste0(vname, "_survival")]]    <- append_r2(make_full_model_table(m$s, vname), m$s)
  envmod_coef_sheets[[paste0(vname, "_recruitment")]] <- append_concordance(make_full_model_table_clogit(m$r, vname), m$r)
}

write_xlsx(envmod_coef_sheets, path = "Table_EnvMod_Coefficients_MAIN_v1.xlsx")
cat("Saved Table_EnvMod_Coefficients_MAIN_v1.xlsx (4 variables, 12 tabs, R2/concordance included)\n")

################################################################################
######### FINAL MANUSCRIPT FIGURE 2: BETWEEN-SITE (AET, TOTAL N) ###############
######### row = variable, column = vital rate (growth/survival/recruitment) ###
################################################################################
# Same panel objects built in the loop above -- reused directly, no new
# models or predictions.

row_aet    <- envmod_panels[["site_aet"]]$g + envmod_panels[["site_aet"]]$s + envmod_panels[["site_aet"]]$r + plot_layout(ncol = 3)
row_totalN <- envmod_panels[["site_mean_N_0_30"]]$g + envmod_panels[["site_mean_N_0_30"]]$s + envmod_panels[["site_mean_N_0_30"]]$r + plot_layout(ncol = 3)

Fig2_Centered_MAIN_v1 <- row_aet / row_totalN +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "top") & compact_theme

ggsave("Fig2_Centered_MAIN_v1_10_01_26.pdf", Fig2_Centered_MAIN_v1, width = 270/25.4, height = 175/25.4, units = "in")
ggsave("Fig2_Centered_MAIN_v1_10_01_26.png", Fig2_Centered_MAIN_v1, width = 270/25.4, height = 175/25.4, units = "in", dpi = 600)
cat("\nSaved Fig2_Centered_MAIN_v1.png/pdf -- one figure, 2 rows (site_aet / site total N) x 3 columns (growth/survival/recruitment)\n")

# Presentation version -- same panels, just without compact_theme's
# manuscript-sized shrinking (presentation_theme's own larger defaults are
# already baked into every envmod panel at creation).
Fig2_Centered_MAIN_v1_presentation <- row_aet / row_totalN +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "top")

ggsave("Fig2_Centered_MAIN_v1_10_01_26_presentation.pdf", Fig2_Centered_MAIN_v1_presentation, width = 378/25.4, height = 245/25.4, units = "in")
ggsave("Fig2_Centered_MAIN_v1_10_01_26_presentation.png", Fig2_Centered_MAIN_v1_presentation, width = 378/25.4, height = 245/25.4, units = "in", dpi = 600)
cat("Saved Fig2_Centered_MAIN_v1_10_01_26_presentation.png/pdf\n")

# The top row of tick marks (panels a/d only) has no site-name text in the
# panel any more -- site identity/order goes in the figure caption instead,
# one fixed left-to-right order per row (every panel in a row shares the
# same x-axis variable, so there's exactly one order per row, not one per
# panel). Printed here from the SAME rug_data (g_dots) each panel was built
# from, so this always matches what's actually plotted.
site_order_for_caption <- function(vname) {
  dots <- get_envmod_site_dots(rgr_all_het %>% filter(!is.na(.data[[vname]])), vname, get_envmod_slope_lmer,
                                envmod_models[[vname]]$g)
  ord <- dots %>% distinct(site, env_raw) %>% arrange(env_raw) %>% mutate(site_label = site_display_label(site))
  paste(ord$site_label, collapse = ", ")
}
cat("\nFigure 2 caption -- site order, left to right:\n")
cat("  Panel a (AET):", site_order_for_caption("site_aet"), "\n")
cat("  Panel d (Total soil N):", site_order_for_caption("site_mean_N_0_30"), "\n")

################################################################################
######### FINAL MANUSCRIPT FIGURE 3: WITHIN-SITE (N MIN, P) ####################
######### row = variable, column = vital rate (growth/survival/recruitment) ###
################################################################################
# Nitrate (env_NO3) deliberately excluded -- moved to the additional/screening
# tier (see envmod_vars comment above); its own model/figure/table live in
# 06_Supplementary_Models_And_Figures.R instead of being refit here.

row_nmin <- envmod_panels[["env_N_min_total"]]$g + envmod_panels[["env_N_min_total"]]$s + envmod_panels[["env_N_min_total"]]$r + plot_layout(ncol = 3)
row_p    <- envmod_panels[["env_P"]]$g          + envmod_panels[["env_P"]]$s          + envmod_panels[["env_P"]]$r          + plot_layout(ncol = 3)

Fig3_Centered_MAIN_v1 <- row_nmin / row_p +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "top") & compact_theme

ggsave("Fig3_Centered_MAIN_v1_10_01_26.pdf", Fig3_Centered_MAIN_v1, width = 270/25.4, height = 175/25.4, units = "in")
ggsave("Fig3_Centered_MAIN_v1_10_01_26.png", Fig3_Centered_MAIN_v1, width = 270/25.4, height = 175/25.4, units = "in", dpi = 600)
cat("Saved Fig3_Centered_MAIN_v1.png/pdf -- one figure, 2 rows (N mineralization / P) x 3 columns (growth/survival/recruitment)\n")

# Presentation version -- same panels, without compact_theme's shrinking.
Fig3_Centered_MAIN_v1_presentation <- row_nmin / row_p +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "top")

ggsave("Fig3_Centered_MAIN_v1_10_01_26_presentation.pdf", Fig3_Centered_MAIN_v1_presentation, width = 378/25.4, height = 245/25.4, units = "in")
ggsave("Fig3_Centered_MAIN_v1_10_01_26_presentation.png", Fig3_Centered_MAIN_v1_presentation, width = 378/25.4, height = 245/25.4, units = "in", dpi = 600)
cat("Saved Fig3_Centered_MAIN_v1_10_01_26_presentation.png/pdf\n")

cat("\n\n################################################################################\n")
cat("ENVIRONMENTAL MODULATION SECTION COMPLETE (4 variables x 3 vital rates).\n")
cat("3 final figures: Fig1_Centered_MAIN_v1 (composition terms), Fig2_Centered_MAIN_v1\n")
cat("(between-site env), Fig3_Centered_MAIN_v1 (within-site env).\n")
cat("Joint models, advisor contrasts, and QC analyses NOT started in this script.\n")
cat("################################################################################\n")

################################################################################
######### COMBINED JOINT-COMPONENT CONTRAST FIGURE, ALL 3 VITAL RATES ##########
################################################################################
# NO refit, NO new contrast computation -- reuses c1/c2/c3 (growth),
# sc1/sc2/sc3 (survival), rc1/rc2/rc3 (recruitment), already computed above
# from the existing finalized joint percentage models (m_rgr_jointpct,
# m_surv_jointpct, m_rec_jointpct) via joint_contrast(), which uses each
# model's FULL fixed-effect covariance matrix (t(w) %*% vcov(model) %*% w),
# never two separately-computed SEs combined naively. every contrast is
# already on the per-1-percentage-point scale (each scale()'d coefficient
# divided by its own predictor's SD before any subtraction; recruitment's
# predictors were never scale()'d to begin with, so its coefficients are
# already per-1pp raw). doesn't touch the per-vital-rate contrast tables
# above (Table_Growth/Survival/Recruitment_JointContrasts_v1) -- new output
# only.

## ---- short labels + contrast codes, in the exact requested order ----

contrast_lookup <- data.frame(
  original_label = c(
    "Conmycorrhizal heterospecific - heteromycorrhizal heterospecific",
    "Conspecific - heteromycorrhizal heterospecific",
    "Conspecific - Conmycorrhizal heterospecific"
  ),
  code = c("HC-HH", "CC-HH", "CC-HC"),
  short_label = c(
    "Same myco, diff spp - diff myco, diff spp",
    "Same spp - diff myco, diff spp",
    "Same spp - same myco, diff spp"
  ),
  stringsAsFactors = FALSE
)

## ---- two-line y-axis tick labels: effect name on top, contrast code below ----
contrast_axis_labels <- c(
  "HC-HH" = "Mycorrhizal effect\n(HC-HH)",
  "CC-HC" = "Species effect\n(CC-HC)",
  "CC-HH" = "Combined effect\n(CC-HH)"
)

## ---- assemble raw (original-scale) rows for all 3 vital rates ----

build_jc_rows <- function(c1, c2, c3, vital_rate) {
  raw <- rbind(c1, c2, c3)
  raw$vital_rate <- vital_rate
  raw <- merge(raw, contrast_lookup, by.x = "comparison", by.y = "original_label", sort = FALSE)
  raw
}

jc_growth <- build_jc_rows(c1, c2, c3, "growth")
jc_surv   <- build_jc_rows(sc1, sc2, sc3, "survival")
jc_rec    <- build_jc_rows(rc1, rc2, rc3, "recruitment")

## ---- displayed scale: growth stays as RGR-slope difference; survival and ----
## ---- recruitment convert log-odds contrast + CI to % difference in odds ----

pct_odds <- function(x) 100 * (exp(x) - 1)

jc_growth$estimate_displayed <- jc_growth$estimate
jc_growth$lwr_displayed <- jc_growth$lwr
jc_growth$upr_displayed <- jc_growth$upr
jc_growth$units <- "RGR units per 1 percentage point"

jc_surv$estimate_displayed <- pct_odds(jc_surv$estimate)
jc_surv$lwr_displayed <- pct_odds(jc_surv$lwr)
jc_surv$upr_displayed <- pct_odds(jc_surv$upr)
jc_surv$units <- "% difference in odds per 1 percentage point"

jc_rec$estimate_displayed <- pct_odds(jc_rec$estimate)
jc_rec$lwr_displayed <- pct_odds(jc_rec$lwr)
jc_rec$upr_displayed <- pct_odds(jc_rec$upr)
jc_rec$units <- "% difference in odds per 1 percentage point"

## ---- shared factor order across all 3 panels (identical vertical spacing) ----

contrast_levels <- rev(contrast_lookup$code)
jc_growth$code <- factor(jc_growth$code, levels = contrast_levels)
jc_surv$code   <- factor(jc_surv$code,   levels = contrast_levels)
jc_rec$code    <- factor(jc_rec$code,    levels = contrast_levels)

## ---- CSV: vital rate, myco, contrast, original-scale + displayed scale, units ----

Table_JointComponentContrasts_AllDemography_MAIN_v2 <- rbind(jc_growth, jc_surv, jc_rec) %>%
  transmute(
    vital_rate, myco, contrast_code = code, contrast_label = short_label,
    estimate_original_scale = estimate, SE_original_scale = SE,
    lwr_original_scale = lwr, upr_original_scale = upr, p_value,
    estimate_displayed, lwr_displayed, upr_displayed, units
  )
write.csv(Table_JointComponentContrasts_AllDemography_MAIN_v2, "Table_JointComponentContrasts_AllDemography_MAIN_v2.csv", row.names = FALSE)
cat("\n=== Table_JointComponentContrasts_AllDemography_MAIN_v2.csv ===\n")
print(Table_JointComponentContrasts_AllDemography_MAIN_v2, digits = 4)

################################################################################
# FULL 0-100 PERCENTAGE-POINT RANGE EFFECT SIZE (derived from the per-1pp
# contrasts above -- no new model/prediction, just rescaling). Growth is
# linear (RGR units) so x100 is valid directly. Survival/recruitment are on
# the log-odds scale -- odds compound nonlinearly, so the per-1pp %-odds
# number is NOT simply multiplied by 100; instead the log-odds estimate is
# scaled by 100 first, then back-transformed via exp() to %-odds-change.
################################################################################

Table_JointComponentContrasts_FullRange_MAIN_v1 <- Table_JointComponentContrasts_AllDemography_MAIN_v2 %>%
  mutate(
    full_range_original_scale = estimate_original_scale * 100,
    full_range_lwr_original   = lwr_original_scale * 100,
    full_range_upr_original   = upr_original_scale * 100,
    full_range_displayed = ifelse(
      vital_rate == "growth",
      full_range_original_scale,
      (exp(full_range_original_scale) - 1) * 100
    ),
    full_range_lwr_displayed = ifelse(
      vital_rate == "growth",
      full_range_lwr_original,
      (exp(full_range_lwr_original) - 1) * 100
    ),
    full_range_upr_displayed = ifelse(
      vital_rate == "growth",
      full_range_upr_original,
      (exp(full_range_upr_original) - 1) * 100
    ),
    units = ifelse(vital_rate == "growth", "RGR units over full 0-100 percentage point range", "% difference in odds over full 0-100 percentage point range")
  ) %>%
  select(vital_rate, myco, contrast_code, contrast_label, p_value,
         full_range_displayed, full_range_lwr_displayed, full_range_upr_displayed, units)

write.csv(Table_JointComponentContrasts_FullRange_MAIN_v1, "Table_JointComponentContrasts_FullRange_MAIN_v1.csv", row.names = FALSE)
cat("\n=== Table_JointComponentContrasts_FullRange_MAIN_v1.csv ===\n")
print(Table_JointComponentContrasts_FullRange_MAIN_v1, digits = 4)

## ---- VERIFICATION (numeric, printed, before finalizing) ----

cat("\n\n=== VERIFICATION: joint-component contrasts (combined figure) ===\n")

# 1) H-D must equal the H (cmhs) coefficient itself, correctly back-transformed
#    to per-1pp units (growth/survival: divide by the predictor's own SD;
#    recruitment: raw, no division) -- since D is the omitted (0%) reference,
#    "H minus D" IS the H coefficient's own per-1pp slope.
H_check <- data.frame(
  vital_rate = c("growth", "growth", "survival", "survival", "recruitment", "recruitment"),
  myco = rep(c("AM", "EcM"), 3),
  HminusD_from_table = c(
    jc_growth$estimate[jc_growth$code == "HC-HH" & jc_growth$myco == "AM"],
    jc_growth$estimate[jc_growth$code == "HC-HH" & jc_growth$myco == "EcM"],
    jc_surv$estimate[jc_surv$code == "HC-HH" & jc_surv$myco == "AM"],
    jc_surv$estimate[jc_surv$code == "HC-HH" & jc_surv$myco == "EcM"],
    jc_rec$estimate[jc_rec$code == "HC-HH" & jc_rec$myco == "AM"],
    jc_rec$estimate[jc_rec$code == "HC-HH" & jc_rec$myco == "EcM"]
  ),
  H_coef_backtransformed = c(
    unname(fixef(m_rgr_jointpct)[cmhs_main]) / sd_cmhs,
    unname(fixef(m_rgr_jointpct)[cmhs_main] + fixef(m_rgr_jointpct)[cmhs_int]) / sd_cmhs,
    unname(fixef(m_surv_jointpct)[cmhs_main]) / sd_cmhs_s,
    unname(fixef(m_surv_jointpct)[cmhs_main] + fixef(m_surv_jointpct)[cmhs_int_s]) / sd_cmhs_s,
    unname(coef(m_rec_jointpct)[cmhs_main_r]),
    unname(coef(m_rec_jointpct)[cmhs_main_r] + coef(m_rec_jointpct)[cmhs_int_r])
  )
)
H_check$abs_diff <- abs(H_check$HminusD_from_table - H_check$H_coef_backtransformed)
cat("\n(1) H-D vs. back-transformed H coefficient (should match to floating-point precision):\n")
print(H_check, digits = 6)
stopifnot(all(H_check$abs_diff < 1e-8))

# 2) C-D must equal the C (consp) coefficient itself, correctly back-transformed
C_check <- data.frame(
  vital_rate = c("growth", "growth", "survival", "survival", "recruitment", "recruitment"),
  myco = rep(c("AM", "EcM"), 3),
  CminusD_from_table = c(
    jc_growth$estimate[jc_growth$code == "CC-HH" & jc_growth$myco == "AM"],
    jc_growth$estimate[jc_growth$code == "CC-HH" & jc_growth$myco == "EcM"],
    jc_surv$estimate[jc_surv$code == "CC-HH" & jc_surv$myco == "AM"],
    jc_surv$estimate[jc_surv$code == "CC-HH" & jc_surv$myco == "EcM"],
    jc_rec$estimate[jc_rec$code == "CC-HH" & jc_rec$myco == "AM"],
    jc_rec$estimate[jc_rec$code == "CC-HH" & jc_rec$myco == "EcM"]
  ),
  C_coef_backtransformed = c(
    unname(fixef(m_rgr_jointpct)[consp_main]) / sd_consp,
    unname(fixef(m_rgr_jointpct)[consp_main] + fixef(m_rgr_jointpct)[consp_int]) / sd_consp,
    unname(fixef(m_surv_jointpct)[consp_main]) / sd_consp_s,
    unname(fixef(m_surv_jointpct)[consp_main] + fixef(m_surv_jointpct)[consp_int_s]) / sd_consp_s,
    unname(coef(m_rec_jointpct)[consp_main_r]),
    unname(coef(m_rec_jointpct)[consp_main_r] + coef(m_rec_jointpct)[consp_int_r])
  )
)
C_check$abs_diff <- abs(C_check$CminusD_from_table - C_check$C_coef_backtransformed)
cat("\n(2) C-D vs. back-transformed C coefficient (should match to floating-point precision):\n")
print(C_check, digits = 6)
stopifnot(all(C_check$abs_diff < 1e-8))

# 3) C-H must equal (C-D) - (H-D) algebraically
CH_check <- data.frame(
  vital_rate = c("growth", "growth", "survival", "survival", "recruitment", "recruitment"),
  myco = rep(c("AM", "EcM"), 3),
  CminusH_from_table = c(
    jc_growth$estimate[jc_growth$code == "CC-HC" & jc_growth$myco == "AM"],
    jc_growth$estimate[jc_growth$code == "CC-HC" & jc_growth$myco == "EcM"],
    jc_surv$estimate[jc_surv$code == "CC-HC" & jc_surv$myco == "AM"],
    jc_surv$estimate[jc_surv$code == "CC-HC" & jc_surv$myco == "EcM"],
    jc_rec$estimate[jc_rec$code == "CC-HC" & jc_rec$myco == "AM"],
    jc_rec$estimate[jc_rec$code == "CC-HC" & jc_rec$myco == "EcM"]
  ),
  CminusD_minus_HminusD = C_check$CminusD_from_table - H_check$HminusD_from_table
)
CH_check$abs_diff <- abs(CH_check$CminusH_from_table - CH_check$CminusD_minus_HminusD)
cat("\n(3) C-H vs. (C-D) - (H-D) (should match to floating-point precision):\n")
print(CH_check, digits = 6)
stopifnot(all(CH_check$abs_diff < 1e-8))

# 4) Every CI uses the FULL covariance matrix, not two independent SEs summed
#    in quadrature -- demonstrated by showing the C-H contrast's actual SE
#    (from joint_contrast(), which uses the full vcov()) differs from the
#    naive sqrt(SE_C^2 + SE_H^2) whenever the C and H coefficients are
#    correlated (which check_collinearity() above shows they are, since both
#    enter the same joint model together).
cov_check <- data.frame(
  vital_rate = c("growth", "growth", "survival", "survival", "recruitment", "recruitment"),
  myco = rep(c("AM", "EcM"), 3),
  SE_CH_full_covariance = c(
    jc_growth$SE[jc_growth$code == "CC-HC" & jc_growth$myco == "AM"],
    jc_growth$SE[jc_growth$code == "CC-HC" & jc_growth$myco == "EcM"],
    jc_surv$SE[jc_surv$code == "CC-HC" & jc_surv$myco == "AM"],
    jc_surv$SE[jc_surv$code == "CC-HC" & jc_surv$myco == "EcM"],
    jc_rec$SE[jc_rec$code == "CC-HC" & jc_rec$myco == "AM"],
    jc_rec$SE[jc_rec$code == "CC-HC" & jc_rec$myco == "EcM"]
  ),
  SE_naive_independent = c(
    sqrt(jc_growth$SE[jc_growth$code == "CC-HH" & jc_growth$myco == "AM"]^2 + jc_growth$SE[jc_growth$code == "HC-HH" & jc_growth$myco == "AM"]^2),
    sqrt(jc_growth$SE[jc_growth$code == "CC-HH" & jc_growth$myco == "EcM"]^2 + jc_growth$SE[jc_growth$code == "HC-HH" & jc_growth$myco == "EcM"]^2),
    sqrt(jc_surv$SE[jc_surv$code == "CC-HH" & jc_surv$myco == "AM"]^2 + jc_surv$SE[jc_surv$code == "HC-HH" & jc_surv$myco == "AM"]^2),
    sqrt(jc_surv$SE[jc_surv$code == "CC-HH" & jc_surv$myco == "EcM"]^2 + jc_surv$SE[jc_surv$code == "HC-HH" & jc_surv$myco == "EcM"]^2),
    sqrt(jc_rec$SE[jc_rec$code == "CC-HH" & jc_rec$myco == "AM"]^2 + jc_rec$SE[jc_rec$code == "HC-HH" & jc_rec$myco == "AM"]^2),
    sqrt(jc_rec$SE[jc_rec$code == "CC-HH" & jc_rec$myco == "EcM"]^2 + jc_rec$SE[jc_rec$code == "HC-HH" & jc_rec$myco == "EcM"]^2)
  )
)
cat("\n(4) Full-covariance SE for C-H vs. naive independent-SE quadrature sum\n")
cat("    (a difference here confirms the full covariance matrix -- not just\n")
cat("    the diagonal -- was used, since C and H share the same joint model):\n")
print(cov_check, digits = 6)

cat("\n(5) Subtraction order: weight vectors give H a +1 weight and C a 0 weight\n")
cat("    for 'HC-HH' (D/HH is the omitted 0-weight reference), C a +1/H a -1 weight\n")
cat("    for 'CC-HC' -- i.e. first-named category always carries the positive\n")
cat("    weight, exactly matching each label's 'first minus second' order.\n")
cat("    Checks (1)-(3) above, which pass only under this exact sign\n")
cat("    convention, jointly confirm the order is correct.\n")

cat("\nAll verification checks passed (max abs diff < 1e-8).\n")

## ---- 3 panels: growth / survival / recruitment ----

jc_panel_theme <- presentation_theme + compact_theme + theme(legend.position = "top")

p_jc_growth <- ggplot(jc_growth, aes(x = estimate_displayed, y = code, colour = myco)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lwr_displayed, xmax = upr_displayed), position = position_dodge(width = 0.4), linewidth = 0.9, size = 0.7) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") +
  scale_y_discrete(labels = contrast_axis_labels) +
  labs(x = "Difference in RGR effect per 1 percentage point", y = NULL) +
  jc_panel_theme

p_jc_surv <- ggplot(jc_surv, aes(x = estimate_displayed, y = code, colour = myco)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lwr_displayed, xmax = upr_displayed), position = position_dodge(width = 0.4), linewidth = 0.9, size = 0.7) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "Difference in survival odds (%) per 1 percentage point", y = NULL) +
  jc_panel_theme + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

p_jc_rec <- ggplot(jc_rec, aes(x = estimate_displayed, y = code, colour = myco)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lwr_displayed, xmax = upr_displayed), position = position_dodge(width = 0.4), linewidth = 0.9, size = 0.7) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "Difference in recruitment odds (%) per 1 percentage point", y = NULL) +
  jc_panel_theme + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

Fig_JointComponentContrasts_AllDemography_MAIN_v2 <- p_jc_growth + p_jc_surv + p_jc_rec +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") &
  compact_theme &
  theme(
    axis.title.x = element_text(size = 8),
    plot.margin = margin(5.5, 10, 5.5, 5.5)
  )

Fig_JointComponentContrasts_AllDemography_MAIN_v2 <- Fig_JointComponentContrasts_AllDemography_MAIN_v2 +
  plot_annotation(tag_levels = "a")

ggsave("Fig_JointComponentContrasts_AllDemography_MAIN_v2_10_01_26.pdf", Fig_JointComponentContrasts_AllDemography_MAIN_v2, width = 400/25.4, height = 130/25.4, units = "in")
ggsave("Fig_JointComponentContrasts_AllDemography_MAIN_v2_10_01_26.png", Fig_JointComponentContrasts_AllDemography_MAIN_v2, width = 400/25.4, height = 130/25.4, units = "in", dpi = 600)
cat("\nSaved Fig_JointComponentContrasts_AllDemography_MAIN_v2.png/pdf\n")

# Presentation version -- same data/geoms, rebuilt with presentation_theme's
# own larger defaults instead of the manuscript's compact_theme (which was
# baked into p_jc_growth/p_jc_surv/p_jc_rec directly via jc_panel_theme, so
# it can't just be dropped from the combine step the way it can for figures
# where compact_theme is only applied at the end).
jc_panel_theme_presentation <- presentation_theme + theme(legend.position = "top")

# Axis titles wrapped onto 2 lines here (manuscript version keeps them on one
# line, since compact_theme's tiny font fits fine) -- at presentation_theme's
# much larger font, these long titles need either a much wider canvas or a
# line break; a line break keeps the canvas size (and therefore the actual
# font-to-canvas ratio that makes this version look bigger once scaled to
# any fixed width) from being cancelled out by inflating the canvas to match.
p_jc_growth_presentation <- ggplot(jc_growth, aes(x = estimate_displayed, y = code, colour = myco)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lwr_displayed, xmax = upr_displayed), position = position_dodge(width = 0.4), linewidth = 0.9, size = 0.7) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") +
  scale_y_discrete(labels = contrast_axis_labels) +
  labs(x = "Difference in RGR effect\nper 1 percentage point", y = NULL) +
  jc_panel_theme_presentation

p_jc_surv_presentation <- ggplot(jc_surv, aes(x = estimate_displayed, y = code, colour = myco)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lwr_displayed, xmax = upr_displayed), position = position_dodge(width = 0.4), linewidth = 0.9, size = 0.7) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "Difference in survival odds (%)\nper 1 percentage point", y = NULL) +
  jc_panel_theme_presentation + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

p_jc_rec_presentation <- ggplot(jc_rec, aes(x = estimate_displayed, y = code, colour = myco)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lwr_displayed, xmax = upr_displayed), position = position_dodge(width = 0.4), linewidth = 0.9, size = 0.7) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "Difference in recruitment odds (%)\nper 1 percentage point", y = NULL) +
  jc_panel_theme_presentation + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

Fig_JointComponentContrasts_AllDemography_MAIN_v2_presentation <- p_jc_growth_presentation + p_jc_surv_presentation + p_jc_rec_presentation +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top")

Fig_JointComponentContrasts_AllDemography_MAIN_v2_presentation <- Fig_JointComponentContrasts_AllDemography_MAIN_v2_presentation +
  plot_annotation(tag_levels = "a")

ggsave("Fig_JointComponentContrasts_AllDemography_MAIN_v2_10_01_26_presentation.pdf", Fig_JointComponentContrasts_AllDemography_MAIN_v2_presentation, width = 540/25.4, height = 190/25.4, units = "in")
ggsave("Fig_JointComponentContrasts_AllDemography_MAIN_v2_10_01_26_presentation.png", Fig_JointComponentContrasts_AllDemography_MAIN_v2_presentation, width = 540/25.4, height = 190/25.4, units = "in", dpi = 600)
cat("Saved Fig_JointComponentContrasts_AllDemography_MAIN_v2_10_01_26_presentation.png/pdf\n")
cat("Saved Table_JointComponentContrasts_AllDemography_MAIN_v2.csv\n")
