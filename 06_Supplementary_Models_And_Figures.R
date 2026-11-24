################################################################################
##################### TRUE SUPPLEMENTARY FIGS / MODELS / TABLES ##############
################################################################################
# Author: Carina Berlingeri
# Purpose: all the supplementary robustness checks -- total NCI (growth/
# survival/recruitment), quadrat-level recruitment counts, recruit-NCI
# descriptives, 7 additional environmental-moderation variables not in the
# main figure, angiosperm/gymnosperm clade robustness, radius sensitivity
# (5/10/15/20m), and the BH-corrected environmental-moderator screen.
# everything for one supplement result -- data prep, model fit, diagnostics,
# table, figure -- lives together here, start to finish, section by section.
# no model-fitting code lives in any other script; no table-building code
# lives in a separate throwaway script either.

# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
dir.create(file.path(project_root, "data", "pipeline_outputs", "05_Supplements"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(project_root, "data", "pipeline_outputs", "05_Supplements"))
cleaning_output_dir <- file.path(project_root, "data", "pipeline_outputs", "03_Individual_cleaning")

library(dplyr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(survival)
library(emmeans)
library(patchwork)
library(broom.mixed)
library(broom)
library(performance)
library(tibble)
library(writexl)
library(glmmTMB)
library(tidyr)
library(spatstat.geom)
library(data.table)

fit_or_load <- function(path, fit_expr) {
  if (file.exists(path)) readRDS(path)
  else { m <- fit_expr; saveRDS(m, path); m }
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
fmt_p <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", formatC(round(p, 3), format = "f", digits = 3)))

myco_colors <- c("AM" = "dodgerblue", "EcM" = "goldenrod")
presentation_theme <- theme_minimal(base_family = "Helvetica", base_size = 18) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.title = element_text(size = 18), axis.text = element_text(size = 16),
    legend.title = element_text(size = 16), legend.text = element_text(size = 14),
    strip.text = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    legend.position = "top"
  )
compact_theme <- theme(
  axis.title = element_text(size = 10), axis.text = element_text(size = 9),
  plot.margin = margin(5.5, 8, 14, 5.5)
)

all_tree_env <- read.csv(file.path(cleaning_output_dir, "all_tree_env_FINAL.csv"))

################################################################################
# SHARED HELPERS -- copied verbatim from 05_Main_Models_And_Figures.R,
# just applied to new predictors (total NCI, env-mod additional variables)
# rather than composition%
################################################################################

fit_rec_clogit <- function(x_col, data) {
  form <- as.formula(paste0("used ~ l_source + ", x_col, " + focal_myco:", x_col, " + strata(match_id)"))
  clogit(form, data = data, method = "efron")
}

find_interaction_term <- function(names_vec, x_col) {
  it <- names_vec[grepl(x_col, names_vec, fixed = TRUE) & grepl("focal_mycoEcM", names_vec, fixed = TRUE)]
  if (length(it) == 1) it else NA_character_
}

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

compute_centered <- function(model, data, comp_var, grid_x, meds) {
  at_list <- c(setNames(list(grid_x), comp_var), meds)
  form <- as.formula(paste0("~ ", comp_var, " | myco"))
  emm <- emmeans(model, form, at = at_list, by = "myco", data = data)
  med_val <- median(data[[comp_var]], na.rm = TRUE)
  med_idx <- which.min(abs(grid_x - med_val))
  contr <- contrast(emm, method = "trt.vs.ctrl", ref = med_idx, by = "myco", adjust = "none")
  df <- as.data.frame(confint(contr))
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

################################################################################
############################### TOTAL NCI -- GROWTH #############################
################################################################################

rgr_all_totalnci <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    myco = factor(myco, levels = c("AM", "EcM")), site = factor(site), spp = factor(spp),
    latin = factor(latin), major_clade = factor(major_clade),
    log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"), alive1 == 1, alive2 == 1, !is.na(rgr), rgr >= 0,
    !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
    !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
    !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade)
  )

m_rgr_totalNCI <- fit_or_load("m_rgr_totalNCI_SUPP_10_05_26.rds", lmer(
  rgr ~ scale(log_NCI10) * myco + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = rgr_all_totalnci, REML = TRUE
))

summary(m_rgr_totalNCI)
r2_nakagawa(m_rgr_totalNCI)
check_collinearity(m_rgr_totalNCI)

pw_rgr_totalNCI <- emtrends(m_rgr_totalNCI, pairwise ~ myco, var = "log_NCI10", data = rgr_all_totalnci)
pw_rgr_totalNCI

grid_g <- seq(quantile(rgr_all_totalnci$log_NCI10, 0.02, na.rm = TRUE), quantile(rgr_all_totalnci$log_NCI10, 0.98, na.rm = TRUE), length.out = 200)
meds_g <- list(
  log_dbh1 = median(rgr_all_totalnci$log_dbh1, na.rm = TRUE),
  env_pH = median(rgr_all_totalnci$env_pH, na.rm = TRUE),
  env_elevation = median(rgr_all_totalnci$env_elevation, na.rm = TRUE),
  env_slope = median(rgr_all_totalnci$env_slope, na.rm = TRUE)
)
pred_rgr_totalNCI <- as.data.frame(
  emmeans(m_rgr_totalNCI, ~ log_NCI10 | myco, at = c(list(log_NCI10 = grid_g), meds_g), by = "myco", type = "response", data = rgr_all_totalnci)
)

AM_low_g <- pred_rgr_totalNCI %>% filter(myco == "AM") %>% slice_min(log_NCI10, n = 1)
AM_high_g <- pred_rgr_totalNCI %>% filter(myco == "AM") %>% slice_max(log_NCI10, n = 1)
EcM_low_g <- pred_rgr_totalNCI %>% filter(myco == "EcM") %>% slice_min(log_NCI10, n = 1)
EcM_high_g <- pred_rgr_totalNCI %>% filter(myco == "EcM") %>% slice_max(log_NCI10, n = 1)

effect_rgr_totalNCI <- tibble(
  myco = c("AM", "EcM"),
  rgr_low = c(AM_low_g$emmean, EcM_low_g$emmean),
  rgr_high = c(AM_high_g$emmean, EcM_high_g$emmean),
  abs_change = rgr_high - rgr_low,
  rel_change_pct = 100 * abs_change / rgr_low
)
effect_rgr_totalNCI

tab_rgr_totalNCI <- tidy(m_rgr_totalNCI, effects = "fixed", conf.int = TRUE, conf.method = "Wald") %>%
  select(term, estimate, conf.low, conf.high, df, statistic, p.value) %>%
  rename(Term = term, Estimate = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         DF = df, `t value` = statistic, `P-value` = p.value) %>%
  mutate(across(c(Estimate, `Lower 95% CI`, `Upper 95% CI`), ~ signif(.x, 3)),
         `P-value` = fmt_p(`P-value`))

r2_rgr_totalNCI <- r2_nakagawa(m_rgr_totalNCI)
tab_rgr_totalNCI <- bind_rows(tab_rgr_totalNCI, tibble(
  Term = c("Marginal R2", "Conditional R2"),
  Estimate = c(signif(r2_rgr_totalNCI$R2_marginal, 3), signif(r2_rgr_totalNCI$R2_conditional, 3))
))

tab_rgr_totalNCI

################################################################################
############################## TOTAL NCI -- SURVIVAL #############################
################################################################################

surv_all_totalnci <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    myco = factor(myco, levels = c("AM", "EcM")), site = factor(site), spp = factor(spp),
    latin = factor(latin), major_clade = factor(major_clade),
    surv = ifelse(mort == 1, 0, 1), log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(
    myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
    !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
    !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
    !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade)
  )

m_surv_totalNCI <- fit_or_load("m_surv_totalNCI_SUPP_10_05_26.rds", glmer(
  surv ~ scale(log_NCI10) * myco + scale(log_dbh1) + major_clade +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = surv_all_totalnci, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))
))

isSingular(m_surv_totalNCI)
summary(m_surv_totalNCI)
r2_nakagawa(m_surv_totalNCI)
check_collinearity(m_surv_totalNCI)
check_overdispersion(m_surv_totalNCI)

pw_surv_totalNCI <- emtrends(m_surv_totalNCI, pairwise ~ myco, var = "log_NCI10", data = surv_all_totalnci)
pw_surv_totalNCI

grid_s <- seq(quantile(surv_all_totalnci$log_NCI10, 0.02, na.rm = TRUE), quantile(surv_all_totalnci$log_NCI10, 0.98, na.rm = TRUE), length.out = 200)
meds_s <- list(
  log_dbh1 = median(surv_all_totalnci$log_dbh1, na.rm = TRUE),
  env_pH = median(surv_all_totalnci$env_pH, na.rm = TRUE),
  env_elevation = median(surv_all_totalnci$env_elevation, na.rm = TRUE),
  env_slope = median(surv_all_totalnci$env_slope, na.rm = TRUE)
)
pred_surv_totalNCI <- as.data.frame(
  emmeans(m_surv_totalNCI, ~ log_NCI10 | myco, at = c(list(log_NCI10 = grid_s), meds_s), by = "myco", type = "response", data = surv_all_totalnci)
)

AM_low_s <- pred_surv_totalNCI %>% filter(myco == "AM") %>% slice_min(log_NCI10, n = 1)
AM_high_s <- pred_surv_totalNCI %>% filter(myco == "AM") %>% slice_max(log_NCI10, n = 1)
EcM_low_s <- pred_surv_totalNCI %>% filter(myco == "EcM") %>% slice_min(log_NCI10, n = 1)
EcM_high_s <- pred_surv_totalNCI %>% filter(myco == "EcM") %>% slice_max(log_NCI10, n = 1)

effect_surv_totalNCI <- tibble(
  myco = c("AM", "EcM"),
  surv_low = c(AM_low_s$prob, EcM_low_s$prob),
  surv_high = c(AM_high_s$prob, EcM_high_s$prob),
  abs_change = surv_high - surv_low,
  rel_change_pct = 100 * abs_change / surv_low
)
effect_surv_totalNCI

tab_surv_totalNCI <- tidy(m_surv_totalNCI, effects = "fixed", exponentiate = TRUE, conf.int = TRUE, conf.method = "Wald") %>%
  select(term, estimate, conf.low, conf.high, statistic, p.value) %>%
  rename(Term = term, OR = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         `z value` = statistic, `P-value` = p.value) %>%
  mutate(across(c(OR, `Lower 95% CI`, `Upper 95% CI`), ~ signif(.x, 3)),
         `P-value` = fmt_p(`P-value`))

r2_surv_totalNCI <- r2_nakagawa(m_surv_totalNCI)
tab_surv_totalNCI <- bind_rows(tab_surv_totalNCI, tibble(
  Term = c("Marginal R2", "Conditional R2"),
  OR = c(signif(r2_surv_totalNCI$R2_marginal, 3), signif(r2_surv_totalNCI$R2_conditional, 3))
))

tab_surv_totalNCI

################################################################################
############################# TOTAL NCI -- RECRUITMENT ###########################
################################################################################

used_available_dat <- read.csv(file.path(cleaning_output_dir, "recruit_used_available_NCI_source_env.csv"))
dat_rec <- used_available_dat %>%
  mutate(
    focal_myco = case_when(candidate_myco == "ECM" ~ "EcM", candidate_myco == "AM" ~ "AM", TRUE ~ NA_character_),
    focal_myco = factor(focal_myco, levels = c("AM", "EcM")),
    l_source = log1p(source_consp_stems_10_30), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(!is.na(focal_myco), !is.na(NCI.10))

m_rec_totalNCI <- fit_or_load("m_rec_totalNCI_SUPP_10_05_26.rds", fit_rec_clogit("log_NCI10", dat_rec))

summary(m_rec_totalNCI)
check_collinearity(m_rec_totalNCI)
m_rec_totalNCI$concordance["concordance"]

# clogit can't take a myco main effect (constant within each matched stratum,
# absorbed by strata()) -- only the log_NCI10:myco interaction is estimable.
# emmeans can't build a valid reference grid for this design, so per-guild
# slopes use the same manual delta-method approach as partial_pred_clogit_single.
b_rec <- coef(m_rec_totalNCI); V_rec <- as.matrix(vcov(m_rec_totalNCI)); nm_rec <- names(b_rec)
est_am_rec <- b_rec["log_NCI10"]; se_am_rec <- sqrt(V_rec["log_NCI10", "log_NCI10"])
w_ec <- setNames(numeric(length(b_rec)), nm_rec)
w_ec["log_NCI10"] <- 1; w_ec["log_NCI10:focal_mycoEcM"] <- 1
est_ec_rec <- sum(w_ec * b_rec); se_ec_rec <- sqrt(as.numeric(t(w_ec) %*% V_rec %*% w_ec))

rec_slopes <- tibble(
  myco = c("AM", "EcM"),
  log_NCI10.trend = c(est_am_rec, est_ec_rec),
  SE = c(se_am_rec, se_ec_rec)
) %>% mutate(z.ratio = log_NCI10.trend / SE, p.value = 2 * pnorm(-abs(z.ratio)))
rec_slopes
# AM vs. EcM difference = the log_NCI10:focal_mycoEcM term itself, in tab_rec_totalNCI below.

pred_rec_totalNCI <- partial_pred_clogit_single(m_rec_totalNCI, dat_rec, "log_NCI10", n_grid = 200)

AM_low_r <- pred_rec_totalNCI %>% filter(myco == "AM") %>% slice_min(x, n = 1)
AM_high_r <- pred_rec_totalNCI %>% filter(myco == "AM") %>% slice_max(x, n = 1)
EcM_low_r <- pred_rec_totalNCI %>% filter(myco == "EcM") %>% slice_min(x, n = 1)
EcM_high_r <- pred_rec_totalNCI %>% filter(myco == "EcM") %>% slice_max(x, n = 1)

effect_rec_totalNCI <- tibble(
  myco = c("AM", "EcM"),
  prob_low = c(AM_low_r$prob, EcM_low_r$prob),
  prob_high = c(AM_high_r$prob, EcM_high_r$prob),
  abs_change = prob_high - prob_low,
  rel_change_pct = 100 * abs_change / prob_low
)
effect_rec_totalNCI

tab_rec_totalNCI <- tidy(m_rec_totalNCI, exponentiate = TRUE, conf.int = TRUE) %>%
  select(term, estimate, conf.low, conf.high, statistic, p.value) %>%
  rename(Term = term, OR = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         `z value` = statistic, `P-value` = p.value) %>%
  mutate(across(c(OR, `Lower 95% CI`, `Upper 95% CI`), ~ round(.x, 4)),
         `P-value` = fmt_p(`P-value`))

tab_rec_totalNCI <- bind_rows(tab_rec_totalNCI, tibble(
  Term = "Concordance", OR = unname(signif(m_rec_totalNCI$concordance["concordance"], 4))
))

tab_rec_totalNCI

################################################################################
####### TOTAL NCI -- COMBINED SUMMARY TABLE (ALL 3 VITAL RATES) ###############
################################################################################

# NOTE: as.data.frame() on the raw emtrends object does NOT carry a p-value
# column (that only exists on the $contrasts side) -- AM/EcM's own p-values
# were silently NA until fixed here. summary(..., infer=c(FALSE,TRUE)) is the
# correct way to get them (same pattern as make_slope_table() and
# make_clade_slope_summary() elsewhere in this project).
rgr_emtrends_df <- as.data.frame(summary(pw_rgr_totalNCI$emtrends, infer = c(FALSE, TRUE)))
rgr_contrast_df <- as.data.frame(pw_rgr_totalNCI$contrasts)
surv_emtrends_df <- as.data.frame(summary(pw_surv_totalNCI$emtrends, infer = c(FALSE, TRUE)))
surv_contrast_df <- as.data.frame(pw_surv_totalNCI$contrasts)

Table_TotalNCI_Summary <- bind_rows(
  tibble(vital_rate = "growth", myco = rgr_emtrends_df$myco, estimate = rgr_emtrends_df$log_NCI10.trend,
         SE = rgr_emtrends_df$SE, p_value = rgr_emtrends_df$p.value),
  tibble(vital_rate = "growth", myco = "AM-EcM contrast", estimate = rgr_contrast_df$estimate,
         SE = rgr_contrast_df$SE, p_value = rgr_contrast_df$p.value),
  tibble(vital_rate = "survival", myco = surv_emtrends_df$myco, estimate = surv_emtrends_df$log_NCI10.trend,
         SE = surv_emtrends_df$SE, p_value = surv_emtrends_df$p.value),
  tibble(vital_rate = "survival", myco = "AM-EcM contrast", estimate = surv_contrast_df$estimate,
         SE = surv_contrast_df$SE, p_value = surv_contrast_df$p.value),
  tibble(vital_rate = "recruitment", myco = rec_slopes$myco, estimate = rec_slopes$log_NCI10.trend,
         SE = rec_slopes$SE, p_value = rec_slopes$p.value),
  tibble(vital_rate = "recruitment", myco = "AM-EcM contrast",
         estimate = -b_rec["log_NCI10:focal_mycoEcM"],
         SE = sqrt(V_rec["log_NCI10:focal_mycoEcM", "log_NCI10:focal_mycoEcM"]),
         p_value = 2 * pnorm(-abs(b_rec["log_NCI10:focal_mycoEcM"] / sqrt(V_rec["log_NCI10:focal_mycoEcM", "log_NCI10:focal_mycoEcM"]))))
)
Table_TotalNCI_Summary

write_xlsx(
  list(
    Summary = Table_TotalNCI_Summary,
    Growth_FullModel = tab_rgr_totalNCI,
    Survival_FullModel = tab_surv_totalNCI,
    Recruitment_FullModel = tab_rec_totalNCI
  ),
  path = "Table_TotalNCI_SUPP_10_05_26.xlsx"
)
cat("Saved Table_TotalNCI_SUPP_10_05_26.xlsx (4 sheets, R2/concordance included in each full-model sheet)\n")

################################################################################
####### TOTAL NCI -- CENTERED FIGURE (vs. median), 3-panel #####################
################################################################################

grid_r <- seq(quantile(dat_rec$log_NCI10[dat_rec$used == 1], 0.02, na.rm = TRUE), quantile(dat_rec$log_NCI10[dat_rec$used == 1], 0.98, na.rm = TRUE), length.out = 200)

centered_totalnci_g <- compute_centered(m_rgr_totalNCI, rgr_all_totalnci, "log_NCI10", grid_g, meds_g)
centered_totalnci_s <- compute_centered(m_surv_totalNCI, surv_all_totalnci, "log_NCI10", grid_s, meds_s)
centered_totalnci_r <- compute_centered_clogit(m_rec_totalNCI, dat_rec, "log_NCI10", grid_r)

p_cen_totalnci_g <- ggplot(centered_totalnci_g, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "log(NCI)", y = "Relative growth rate") +
  presentation_theme

p_cen_totalnci_s <- ggplot(centered_totalnci_s, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "log(NCI)", y = expression(atop("Relative log-odds", "of survival (vs. median)"))) +
  presentation_theme

p_cen_totalnci_r <- ggplot(centered_totalnci_r, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "log(NCI)", y = expression(atop("Relative log-odds", "of recruitment (vs. median)"))) +
  presentation_theme

Fig_Supp_TotalNCI_AllDemography <- p_cen_totalnci_g + p_cen_totalnci_s + p_cen_totalnci_r +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") & compact_theme

ggsave("Fig_Supp_TotalNCI_AllDemography_10_05_26.pdf", Fig_Supp_TotalNCI_AllDemography, width = 270/25.4, height = 90/25.4, units = "in")
ggsave("Fig_Supp_TotalNCI_AllDemography_10_05_26.png", Fig_Supp_TotalNCI_AllDemography, width = 270/25.4, height = 90/25.4, units = "in", dpi = 600)
cat("Saved Fig_Supp_TotalNCI_AllDemography_10_05_26.png/pdf\n")

################################################################################
####### TOTAL NCI -- ABSOLUTE FIGURE, 3-panel ###################################
################################################################################

p_abs_totalnci_g <- ggplot(pred_rgr_totalNCI, aes(x = log_NCI10, y = emmean, colour = myco, fill = myco)) +
  geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "log(NCI)", y = expression("Relative growth rate (" * yr^{-1} * ")")) +
  presentation_theme

p_abs_totalnci_s <- ggplot(pred_surv_totalNCI, aes(x = log_NCI10, y = prob, colour = myco, fill = myco)) +
  geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "log(NCI)", y = "Survival probability") +
  presentation_theme

p_abs_totalnci_r <- ggplot(pred_rec_totalNCI, aes(x = x, y = prob, colour = myco, fill = myco)) +
  geom_ribbon(aes(ymin = prob_lci, ymax = prob_uci), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "log(NCI)", y = "Recruitment probability") +
  presentation_theme

Fig_Supp_TotalNCI_AllDemography_Absolute <- p_abs_totalnci_g + p_abs_totalnci_s + p_abs_totalnci_r +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "top") & compact_theme

ggsave("Fig_Supp_TotalNCI_AllDemography_Absolute_10_05_26.pdf", Fig_Supp_TotalNCI_AllDemography_Absolute, width = 270/25.4, height = 90/25.4, units = "in")
ggsave("Fig_Supp_TotalNCI_AllDemography_Absolute_10_05_26.png", Fig_Supp_TotalNCI_AllDemography_Absolute, width = 270/25.4, height = 90/25.4, units = "in", dpi = 600)
cat("Saved Fig_Supp_TotalNCI_AllDemography_Absolute_10_05_26.png/pdf\n")

################################################################################
####### QUADRAT-LEVEL RECRUITMENT COUNT MODEL (ROBUSTNESS) ####################
################################################################################
# coauthor-requested grid-cell robustness check for the main recruitment
# design -- not the primary analysis (that's the individual-level used-
# available clogit design in 05_Main_Models_And_Figures.R).
# coarser alternative: does recruit COUNT per quadrat track adult AM/EcM
# dominance in that quadrat, same direction as the main design predicts?

recruit_grid_env <- read.csv(file.path(cleaning_output_dir, "recruit_grid_env_FINAL.csv"))

adult_ba_myco <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    site = as.character(site), quadrat = as.character(quadrat)
  ) %>%
  filter(alive1 == 1, myco %in% c("AM", "EcM"), !is.na(site), !is.na(quadrat), !is.na(ba1)) %>%
  group_by(site, quadrat) %>%
  summarise(
    adult_AM_ba = sum(ba1[myco == "AM"], na.rm = TRUE),
    adult_EcM_ba = sum(ba1[myco == "EcM"], na.rm = TRUE),
    adult_total_ba_myco = adult_AM_ba + adult_EcM_ba,
    adult_AM_ba_pct = 100 * adult_AM_ba / adult_total_ba_myco,
    adult_EcM_ba_pct = 100 * adult_EcM_ba / adult_total_ba_myco,
    .groups = "drop"
  )

recruit_grid_env2 <- recruit_grid_env %>%
  mutate(site = as.character(site), quadrat = as.character(quadrat)) %>%
  left_join(adult_ba_myco, by = c("site", "quadrat"))

rec_all <- recruit_grid_env2 %>%
  mutate(
    site = factor(site),
    log_adult_total_ba = log1p(adult_total_ba_myco),
    log_adult_total_stems = log1p(adult_total_grid)
  ) %>%
  filter(
    !is.na(site), !is.na(adult_total_ba_myco), adult_total_ba_myco > 0,
    !is.na(adult_AM_ba_pct), !is.na(recruit_AM_grid), !is.na(recruit_ECM_grid),
    !is.na(log_adult_total_ba), !is.na(log_adult_total_stems),
    !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope)
  )

rec_long <- rec_all %>%
  select(site, quadrat, recruit_AM_grid, recruit_ECM_grid,
         adult_AM_ba_pct, adult_EcM_ba_pct, adult_total_ba_myco,
         log_adult_total_ba, log_adult_total_stems,
         env_pH, env_elevation, env_slope) %>%
  pivot_longer(cols = c(recruit_AM_grid, recruit_ECM_grid), names_to = "recruit_type", values_to = "recruit_count") %>%
  mutate(
    recruit_type = case_when(recruit_type == "recruit_AM_grid" ~ "AM", recruit_type == "recruit_ECM_grid" ~ "EcM"),
    recruit_type = factor(recruit_type, levels = c("AM", "EcM"))
  )

m_rec_quadrat <- fit_or_load("m_rec_quadrat_AM_gradient.rds", glmmTMB(
  recruit_count ~ scale(adult_AM_ba_pct) * recruit_type +
    scale(log_adult_total_ba) + scale(log_adult_total_stems) +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site),
  data = rec_long, family = nbinom2()
))

summary(m_rec_quadrat)
r2_nakagawa(m_rec_quadrat)
check_overdispersion(m_rec_quadrat)
check_collinearity(m_rec_quadrat)

pw_rec_quadrat <- emtrends(m_rec_quadrat, pairwise ~ recruit_type, var = "adult_AM_ba_pct", data = rec_long)
pw_rec_quadrat
# AM's and EcM's own slope + p-value (previously computed only as a bare printed
# statement, never captured/saved -- fixed here) + the AM-EcM contrast.
rq_trend_df <- as.data.frame(confint(pw_rec_quadrat$emtrends))
rq_p_df <- as.data.frame(summary(pw_rec_quadrat$emtrends, infer = c(FALSE, TRUE)))
rq_contrast_df <- as.data.frame(confint(pw_rec_quadrat$contrasts))
Table_QuadratRecruitment_Summary <- rbind(
  data.frame(recruit_type = rq_trend_df$recruit_type, estimate = rq_trend_df$adult_AM_ba_pct.trend,
             SE = rq_trend_df$SE, lwr = rq_trend_df$asymp.LCL, upr = rq_trend_df$asymp.UCL, p_value = rq_p_df$p.value),
  data.frame(recruit_type = "AM-EcM contrast", estimate = rq_contrast_df$estimate, SE = rq_contrast_df$SE,
             lwr = rq_contrast_df$asymp.LCL, upr = rq_contrast_df$asymp.UCL,
             p_value = as.data.frame(pw_rec_quadrat$contrasts)$p.value)
)
Table_QuadratRecruitment_Summary
write.csv(Table_QuadratRecruitment_Summary, "Table_QuadratRecruitment_Summary_SUPP.csv", row.names = FALSE)

grid_rq <- seq(0, 100, length.out = 200)
meds_rq <- list(
  log_adult_total_ba = median(rec_long$log_adult_total_ba, na.rm = TRUE),
  log_adult_total_stems = median(rec_long$log_adult_total_stems, na.rm = TRUE),
  env_pH = median(rec_long$env_pH, na.rm = TRUE),
  env_elevation = median(rec_long$env_elevation, na.rm = TRUE),
  env_slope = median(rec_long$env_slope, na.rm = TRUE)
)
pred_rec_quadrat <- as.data.frame(
  emmeans(m_rec_quadrat, ~ adult_AM_ba_pct | recruit_type, at = c(list(adult_AM_ba_pct = grid_rq), meds_rq),
          by = "recruit_type", type = "response", data = rec_long)
)

AM_low_rq <- pred_rec_quadrat %>% filter(recruit_type == "AM") %>% slice_min(abs(adult_AM_ba_pct - 0), n = 1)
AM_high_rq <- pred_rec_quadrat %>% filter(recruit_type == "AM") %>% slice_min(abs(adult_AM_ba_pct - 100), n = 1)
EcM_low_rq <- pred_rec_quadrat %>% filter(recruit_type == "EcM") %>% slice_min(abs(adult_AM_ba_pct - 0), n = 1)
EcM_high_rq <- pred_rec_quadrat %>% filter(recruit_type == "EcM") %>% slice_min(abs(adult_AM_ba_pct - 100), n = 1)

effect_rec_quadrat <- tibble(
  recruit_type = c("AM", "EcM"),
  recruits_low_AM_BA = c(AM_low_rq$response, EcM_low_rq$response),
  recruits_high_AM_BA = c(AM_high_rq$response, EcM_high_rq$response),
  abs_change = recruits_high_AM_BA - recruits_low_AM_BA,
  rel_change_pct = 100 * abs_change / recruits_low_AM_BA
)
effect_rec_quadrat

tab_rec_quadrat <- tidy(m_rec_quadrat, effects = "fixed", conf.int = TRUE, conf.method = "Wald", exponentiate = TRUE) %>%
  select(term, estimate, conf.low, conf.high, statistic, p.value) %>%
  rename(Term = term, IRR = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         `z value` = statistic, `P-value` = p.value) %>%
  mutate(across(c(IRR, `Lower 95% CI`, `Upper 95% CI`), ~ round(.x, 3)),
         `P-value` = fmt_p(`P-value`))

r2_rec_quadrat <- r2_nakagawa(m_rec_quadrat)
tab_rec_quadrat <- bind_rows(tab_rec_quadrat, tibble(
  Term = c("Marginal R2", "Conditional R2"),
  IRR = c(signif(r2_rec_quadrat$R2_marginal, 3), signif(r2_rec_quadrat$R2_conditional, 3))
))

tab_rec_quadrat

write_xlsx(list(Summary = Table_QuadratRecruitment_Summary, Recruitment_QuadratLevel = tab_rec_quadrat), path = "Table_Recruitment_QuadratLevel_SUPP_10_07_26.xlsx")
cat("Saved Table_Recruitment_QuadratLevel_SUPP_10_07_26.xlsx (2 sheets: Summary [AM/EcM own-slope significance] + full model, R2 included)\n")

rec_quadrat_ymax <- quantile(c(pred_rec_quadrat$response, pred_rec_quadrat$asymp.UCL), 0.99, na.rm = TRUE)

fig_rec_quadrat <- ggplot() +
  geom_ribbon(data = pred_rec_quadrat, aes(x = adult_AM_ba_pct, ymin = asymp.LCL, ymax = asymp.UCL, fill = recruit_type), alpha = 0.10, colour = NA) +
  geom_line(data = pred_rec_quadrat, aes(x = adult_AM_ba_pct, y = response, colour = recruit_type), linewidth = 1.4) +
  coord_cartesian(ylim = c(0, rec_quadrat_ymax)) +
  scale_colour_manual(values = c("AM" = "dodgerblue", "EcM" = "goldenrod")) +
  scale_fill_manual(values = c("AM" = "dodgerblue", "EcM" = "goldenrod")) +
  labs(x = "% adult basal area that is AM", y = "Recruit count per quadrat", colour = "Recruit type", fill = "Recruit type") +
  theme_minimal(base_size = 15) + theme(legend.position = "top")

ggsave("Fig_Supp_Recruitment_QuadratLevel_10_07_26.pdf", fig_rec_quadrat, width = 180/25.4, height = 90/25.4, units = "in")
ggsave("Fig_Supp_Recruitment_QuadratLevel_10_07_26.png", fig_rec_quadrat, width = 180/25.4, height = 90/25.4, units = "in", dpi = 600)
cat("Saved Fig_Supp_Recruitment_QuadratLevel_10_07_26.png/pdf\n")

################################################################################
####### RECRUITMENT -- DESCRIPTIVE (NO COMPARISON BASELINE) ####################
################################################################################
# what neighborhood do real recruits actually sit in? real recruits only, no
# used-available comparison -- deliberately descriptive, not inferential
# (that's the primary design, in 05_Main_Models_And_Figures.R).

recruit_NCI <- read.csv(file.path(cleaning_output_dir, "all_recruits_adult_nci_10m_BUFFERED20_env_analysis.csv"))

recruit_NCI_clean <- recruit_NCI %>%
  mutate(
    recruit_myco = case_when(recruit_myco == "AM" ~ "AM", recruit_myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    recruit_myco = factor(recruit_myco, levels = c("AM", "EcM"))
  ) %>%
  filter(recruit_myco %in% c("AM", "EcM"))

tab_recruit_NCI_summary <- recruit_NCI_clean %>%
  group_by(recruit_myco) %>%
  summarise(
    n = n(),
    median_NCI10 = median(NCI.10, na.rm = TRUE),
    median_conmycNCI10 = median(conmycNCI.10, na.rm = TRUE),
    median_conspNCI10 = median(conspNCI.10, na.rm = TRUE),
    median_cmhsNCI10 = median(cmhsNCI.10, na.rm = TRUE),
    median_heteromycoNCI10 = median(heteromycoNCI.10, na.rm = TRUE),
    n_no_adult_neighbors = sum(n_adult_neighbors_10 == 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 4)))

tab_recruit_NCI_summary
write.csv(tab_recruit_NCI_summary, "Table_Recruit_NCI_Descriptive.csv", row.names = FALSE)

recruit_NCI_long <- recruit_NCI_clean %>%
  select(recruit_myco, conmycNCI.10, conspNCI.10, cmhsNCI.10, heteromycoNCI.10) %>%
  pivot_longer(cols = -recruit_myco, names_to = "nci_component", values_to = "value") %>%
  mutate(
    nci_component = case_when(
      nci_component == "conmycNCI.10" ~ "Conmycorrhizal",
      nci_component == "conspNCI.10" ~ "Conspecific",
      nci_component == "cmhsNCI.10" ~ "Conmyc. Heterospecific",
      nci_component == "heteromycoNCI.10" ~ "Heteromycorrhizal"
    ),
    nci_component = factor(nci_component, levels = c("Conmycorrhizal", "Conmyc. Heterospecific", "Conspecific", "Heteromycorrhizal"))
  )

recruit_NCI_dist_plot <- ggplot(recruit_NCI_long, aes(x = recruit_myco, y = log1p(value), fill = recruit_myco)) +
  geom_violin(alpha = 0.6, colour = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
  facet_wrap(~ nci_component, nrow = 1) +
  scale_fill_manual(values = c("AM" = "dodgerblue", "EcM" = "goldenrod"), name = "Recruit mycorrhizal type") +
  labs(x = "Recruit mycorrhizal type", y = "log1p(NCI component, 10 m)") +
  theme_minimal(base_size = 15) + theme(legend.position = "top")

recruit_NCI_dist_plot

ggsave("Fig_Supp_Recruit_NCI_Descriptive_10_07_26.pdf", recruit_NCI_dist_plot, width = 300/25.4, height = 100/25.4, units = "in")
ggsave("Fig_Supp_Recruit_NCI_Descriptive_10_07_26.png", recruit_NCI_dist_plot, width = 300/25.4, height = 100/25.4, units = "in", dpi = 600)
cat("Saved Fig_Supp_Recruit_NCI_Descriptive_10_07_26.png/pdf\n")

################################################################################
####### ENVIRONMENTAL MODULATION -- ADDITIONAL VARIABLES (NOT IN MAIN FIG) #####
################################################################################
# Same cmhs*myco*env_var model as the main 4 env-mod variables (in
# 05_Main_Models_And_Figures.R), applied to the 7 additional
# variables screened but not carried into the main figure: env_NO3 (moved
# here from main), env_pH (within-site, HF excluded -- no real within-site
# variation there), env_NH4, env_TIN, site_phh2o_0_5 (between-site), env_ECEC,
# env_NO3_min. Each variable is its own explicit block (growth/survival/
# recruitment), not a loop -- recruitment is skipped for the one between-site
# variable (site_phh2o_0_5): strata(match_id) is site-bound, so a between-
# site covariate's main effect is structurally unidentifiable in clogit.

envmod_growth_form2 <- function(env_var) as.formula(paste0(
  "rgr ~ scale(nci.conmycdiffspp.10) * myco * scale(", env_var, ") + scale(log_NCI10) + scale(log_dbh1) + major_clade + (1 | site) + (1 | latin)"
))
envmod_surv_form2 <- function(env_var) as.formula(paste0(
  "surv ~ scale(nci.conmycdiffspp.10) * myco * scale(", env_var, ") + scale(log_NCI10) + scale(log_dbh1) + major_clade + (1 | site) + (1 | latin)"
))
envmod_rec_form2 <- function(env_var) as.formula(paste0(
  "used ~ l_source + hetperc_equiv * focal_myco * ", env_var, " + strata(match_id)"
))

get_envmod_triple_p <- function(model) {
  s <- summary(model)$coefficients
  nm <- rownames(s)
  triple <- nm[grepl(":", nm) & lengths(regmatches(nm, gregexpr(":", nm))) >= 2]
  list(term = triple[1], estimate = s[triple[1], 1], p = s[triple[1], ncol(s)])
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

rgr_all_envmod2 <- rgr_all_totalnci %>% filter(!is.na(nci.conmycdiffspp.10))
surv_all_envmod2 <- surv_all_totalnci %>% filter(!is.na(nci.conmycdiffspp.10))
rec_all_envmod2 <- dat_rec %>%
  mutate(hetperc_equiv = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (cmhsNCI.10 / NCI.10) * 100)) %>%
  filter(!is.na(hetperc_equiv))

envmod_triple_rows <- list()

####################
## env_NO3 (within-site)
####################
g_no3 <- rgr_all_envmod2 %>% filter(!is.na(env_NO3))
s_no3 <- surv_all_envmod2 %>% filter(!is.na(env_NO3))
r_no3 <- rec_all_envmod2 %>% filter(!is.na(env_NO3))

m_envmod_no3_g <- fit_or_load("m_envmod_within_NO3.rds", lmer(envmod_growth_form2("env_NO3"), data = g_no3, REML = TRUE))
m_envmod_no3_s <- fit_or_load("m_envmod_surv_within_env_NO3.rds", glmer(envmod_surv_form2("env_NO3"), data = s_no3, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
m_envmod_no3_r <- fit_or_load("m_envmod_recruit_within_env_NO3.rds", clogit(envmod_rec_form2("env_NO3"), data = r_no3, method = "efron"))

summary(m_envmod_no3_g)
summary(m_envmod_no3_s)
summary(m_envmod_no3_r)
check_collinearity(m_envmod_no3_g)
check_collinearity(m_envmod_no3_s); check_overdispersion(m_envmod_no3_s)
check_collinearity_safe(m_envmod_no3_r, "env_NO3 recruitment")

tp_no3_g <- get_envmod_triple_p(m_envmod_no3_g)
tp_no3_s <- get_envmod_triple_p(m_envmod_no3_s)
tp_no3_r <- get_envmod_triple_p(m_envmod_no3_r)
rate_no3_g <- get_envmod_rate_of_change(m_envmod_no3_g, "env_NO3")
rate_no3_s <- get_envmod_rate_of_change(m_envmod_no3_s, "env_NO3")
rate_no3_r <- get_envmod_rate_of_change(m_envmod_no3_r, "env_NO3", is_clogit = TRUE)
envmod_triple_rows[["no3_g"]] <- data.frame(variable = "env_NO3", scale_type = "within", vital_rate = "growth", triple_estimate = signif(tp_no3_g$estimate, 3), triple_p = fmt_p(tp_no3_g$p), AM_rate_of_change = signif(rate_no3_g$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_no3_g$AM_p), EcM_rate_of_change = signif(rate_no3_g$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_no3_g$EcM_p))
envmod_triple_rows[["no3_s"]] <- data.frame(variable = "env_NO3", scale_type = "within", vital_rate = "survival", triple_estimate = signif(tp_no3_s$estimate, 3), triple_p = fmt_p(tp_no3_s$p), AM_rate_of_change = signif(rate_no3_s$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_no3_s$AM_p), EcM_rate_of_change = signif(rate_no3_s$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_no3_s$EcM_p))
envmod_triple_rows[["no3_r"]] <- data.frame(variable = "env_NO3", scale_type = "within", vital_rate = "recruitment", triple_estimate = signif(tp_no3_r$estimate, 3), triple_p = fmt_p(tp_no3_r$p), AM_rate_of_change = signif(rate_no3_r$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_no3_r$AM_p), EcM_rate_of_change = signif(rate_no3_r$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_no3_r$EcM_p))

####################
## env_pH (within-site, HF excluded -- no real within-site variation at HF)
####################
rgr_noHF <- rgr_all_envmod2 %>% filter(tolower(as.character(site)) != "hf")
surv_noHF <- surv_all_envmod2 %>% filter(tolower(as.character(site)) != "hf")
rec_noHF <- rec_all_envmod2 %>% filter(tolower(as.character(site)) != "hf")

g_pH <- rgr_noHF %>% filter(!is.na(env_pH))
s_pH <- surv_noHF %>% filter(!is.na(env_pH))
r_pH <- rec_noHF %>% filter(!is.na(env_pH))

m_envmod_pH_g <- fit_or_load("m_envmod_within_pH_noHF.rds", lmer(envmod_growth_form2("env_pH"), data = g_pH, REML = TRUE))
m_envmod_pH_s <- fit_or_load("m_envmod_surv_within_env_pH_noHF.rds", glmer(envmod_surv_form2("env_pH"), data = s_pH, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
m_envmod_pH_r <- fit_or_load("m_envmod_recruit_within_env_pH_noHF.rds", clogit(envmod_rec_form2("env_pH"), data = r_pH, method = "efron"))

summary(m_envmod_pH_g)
summary(m_envmod_pH_s)
summary(m_envmod_pH_r)
check_collinearity(m_envmod_pH_g)
check_collinearity(m_envmod_pH_s); check_overdispersion(m_envmod_pH_s)
check_collinearity_safe(m_envmod_pH_r, "env_pH recruitment")

tp_pH_g <- get_envmod_triple_p(m_envmod_pH_g)
tp_pH_s <- get_envmod_triple_p(m_envmod_pH_s)
tp_pH_r <- get_envmod_triple_p(m_envmod_pH_r)
rate_pH_g <- get_envmod_rate_of_change(m_envmod_pH_g, "env_pH")
rate_pH_s <- get_envmod_rate_of_change(m_envmod_pH_s, "env_pH")
rate_pH_r <- get_envmod_rate_of_change(m_envmod_pH_r, "env_pH", is_clogit = TRUE)
envmod_triple_rows[["pH_g"]] <- data.frame(variable = "env_pH", scale_type = "within", vital_rate = "growth", triple_estimate = signif(tp_pH_g$estimate, 3), triple_p = fmt_p(tp_pH_g$p), AM_rate_of_change = signif(rate_pH_g$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_pH_g$AM_p), EcM_rate_of_change = signif(rate_pH_g$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_pH_g$EcM_p))
envmod_triple_rows[["pH_s"]] <- data.frame(variable = "env_pH", scale_type = "within", vital_rate = "survival", triple_estimate = signif(tp_pH_s$estimate, 3), triple_p = fmt_p(tp_pH_s$p), AM_rate_of_change = signif(rate_pH_s$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_pH_s$AM_p), EcM_rate_of_change = signif(rate_pH_s$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_pH_s$EcM_p))
envmod_triple_rows[["pH_r"]] <- data.frame(variable = "env_pH", scale_type = "within", vital_rate = "recruitment", triple_estimate = signif(tp_pH_r$estimate, 3), triple_p = fmt_p(tp_pH_r$p), AM_rate_of_change = signif(rate_pH_r$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_pH_r$AM_p), EcM_rate_of_change = signif(rate_pH_r$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_pH_r$EcM_p))

####################
## env_NH4 (within-site)
####################
g_nh4 <- rgr_all_envmod2 %>% filter(!is.na(env_NH4))
s_nh4 <- surv_all_envmod2 %>% filter(!is.na(env_NH4))
r_nh4 <- rec_all_envmod2 %>% filter(!is.na(env_NH4))

m_envmod_nh4_g <- fit_or_load("m_envmod_within_NH4.rds", lmer(envmod_growth_form2("env_NH4"), data = g_nh4, REML = TRUE))
m_envmod_nh4_s <- fit_or_load("m_envmod_surv_within_env_NH4.rds", glmer(envmod_surv_form2("env_NH4"), data = s_nh4, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
m_envmod_nh4_r <- fit_or_load("m_envmod_recruit_within_env_NH4.rds", clogit(envmod_rec_form2("env_NH4"), data = r_nh4, method = "efron"))

summary(m_envmod_nh4_g)
summary(m_envmod_nh4_s)
summary(m_envmod_nh4_r)
check_collinearity(m_envmod_nh4_g)
check_collinearity(m_envmod_nh4_s); check_overdispersion(m_envmod_nh4_s)
check_collinearity_safe(m_envmod_nh4_r, "env_NH4 recruitment")

tp_nh4_g <- get_envmod_triple_p(m_envmod_nh4_g)
tp_nh4_s <- get_envmod_triple_p(m_envmod_nh4_s)
tp_nh4_r <- get_envmod_triple_p(m_envmod_nh4_r)
rate_nh4_g <- get_envmod_rate_of_change(m_envmod_nh4_g, "env_NH4")
rate_nh4_s <- get_envmod_rate_of_change(m_envmod_nh4_s, "env_NH4")
rate_nh4_r <- get_envmod_rate_of_change(m_envmod_nh4_r, "env_NH4", is_clogit = TRUE)
envmod_triple_rows[["nh4_g"]] <- data.frame(variable = "env_NH4", scale_type = "within", vital_rate = "growth", triple_estimate = signif(tp_nh4_g$estimate, 3), triple_p = fmt_p(tp_nh4_g$p), AM_rate_of_change = signif(rate_nh4_g$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_nh4_g$AM_p), EcM_rate_of_change = signif(rate_nh4_g$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_nh4_g$EcM_p))
envmod_triple_rows[["nh4_s"]] <- data.frame(variable = "env_NH4", scale_type = "within", vital_rate = "survival", triple_estimate = signif(tp_nh4_s$estimate, 3), triple_p = fmt_p(tp_nh4_s$p), AM_rate_of_change = signif(rate_nh4_s$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_nh4_s$AM_p), EcM_rate_of_change = signif(rate_nh4_s$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_nh4_s$EcM_p))
envmod_triple_rows[["nh4_r"]] <- data.frame(variable = "env_NH4", scale_type = "within", vital_rate = "recruitment", triple_estimate = signif(tp_nh4_r$estimate, 3), triple_p = fmt_p(tp_nh4_r$p), AM_rate_of_change = signif(rate_nh4_r$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_nh4_r$AM_p), EcM_rate_of_change = signif(rate_nh4_r$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_nh4_r$EcM_p))

####################
## env_TIN (within-site)
####################
g_tin <- rgr_all_envmod2 %>% filter(!is.na(env_TIN))
s_tin <- surv_all_envmod2 %>% filter(!is.na(env_TIN))
r_tin <- rec_all_envmod2 %>% filter(!is.na(env_TIN))

m_envmod_tin_g <- fit_or_load("m_envmod_within_TIN.rds", lmer(envmod_growth_form2("env_TIN"), data = g_tin, REML = TRUE))
m_envmod_tin_s <- fit_or_load("m_envmod_surv_within_env_TIN.rds", glmer(envmod_surv_form2("env_TIN"), data = s_tin, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
m_envmod_tin_r <- fit_or_load("m_envmod_recruit_within_env_TIN.rds", clogit(envmod_rec_form2("env_TIN"), data = r_tin, method = "efron"))

summary(m_envmod_tin_g)
summary(m_envmod_tin_s)
summary(m_envmod_tin_r)
check_collinearity(m_envmod_tin_g)
check_collinearity(m_envmod_tin_s); check_overdispersion(m_envmod_tin_s)
check_collinearity_safe(m_envmod_tin_r, "env_TIN recruitment")

tp_tin_g <- get_envmod_triple_p(m_envmod_tin_g)
tp_tin_s <- get_envmod_triple_p(m_envmod_tin_s)
tp_tin_r <- get_envmod_triple_p(m_envmod_tin_r)
rate_tin_g <- get_envmod_rate_of_change(m_envmod_tin_g, "env_TIN")
rate_tin_s <- get_envmod_rate_of_change(m_envmod_tin_s, "env_TIN")
rate_tin_r <- get_envmod_rate_of_change(m_envmod_tin_r, "env_TIN", is_clogit = TRUE)
envmod_triple_rows[["tin_g"]] <- data.frame(variable = "env_TIN", scale_type = "within", vital_rate = "growth", triple_estimate = signif(tp_tin_g$estimate, 3), triple_p = fmt_p(tp_tin_g$p), AM_rate_of_change = signif(rate_tin_g$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_tin_g$AM_p), EcM_rate_of_change = signif(rate_tin_g$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_tin_g$EcM_p))
envmod_triple_rows[["tin_s"]] <- data.frame(variable = "env_TIN", scale_type = "within", vital_rate = "survival", triple_estimate = signif(tp_tin_s$estimate, 3), triple_p = fmt_p(tp_tin_s$p), AM_rate_of_change = signif(rate_tin_s$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_tin_s$AM_p), EcM_rate_of_change = signif(rate_tin_s$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_tin_s$EcM_p))
envmod_triple_rows[["tin_r"]] <- data.frame(variable = "env_TIN", scale_type = "within", vital_rate = "recruitment", triple_estimate = signif(tp_tin_r$estimate, 3), triple_p = fmt_p(tp_tin_r$p), AM_rate_of_change = signif(rate_tin_r$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_tin_r$AM_p), EcM_rate_of_change = signif(rate_tin_r$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_tin_r$EcM_p))

####################
## site_phh2o_0_5 (between-site -- growth/survival only, recruitment not
## identifiable: strata(match_id) is site-bound, so a between-site
## covariate's main effect is structurally aliased out in clogit)
####################
g_siteph <- rgr_all_envmod2 %>% filter(!is.na(site_phh2o_0_5))
s_siteph <- surv_all_envmod2 %>% filter(!is.na(site_phh2o_0_5))

m_envmod_siteph_g <- fit_or_load("m_envmod_between_pH.rds", lmer(envmod_growth_form2("site_phh2o_0_5"), data = g_siteph, REML = TRUE))
m_envmod_siteph_s <- fit_or_load("m_envmod_surv_between_site_phh2o_0_5.rds", glmer(envmod_surv_form2("site_phh2o_0_5"), data = s_siteph, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))

summary(m_envmod_siteph_g)
summary(m_envmod_siteph_s)
check_collinearity(m_envmod_siteph_g)
check_collinearity(m_envmod_siteph_s); check_overdispersion(m_envmod_siteph_s)

tp_siteph_g <- get_envmod_triple_p(m_envmod_siteph_g)
tp_siteph_s <- get_envmod_triple_p(m_envmod_siteph_s)
rate_siteph_g <- get_envmod_rate_of_change(m_envmod_siteph_g, "site_phh2o_0_5")
rate_siteph_s <- get_envmod_rate_of_change(m_envmod_siteph_s, "site_phh2o_0_5")
envmod_triple_rows[["siteph_g"]] <- data.frame(variable = "site_phh2o_0_5", scale_type = "between", vital_rate = "growth", triple_estimate = signif(tp_siteph_g$estimate, 3), triple_p = fmt_p(tp_siteph_g$p), AM_rate_of_change = signif(rate_siteph_g$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_siteph_g$AM_p), EcM_rate_of_change = signif(rate_siteph_g$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_siteph_g$EcM_p))
envmod_triple_rows[["siteph_s"]] <- data.frame(variable = "site_phh2o_0_5", scale_type = "between", vital_rate = "survival", triple_estimate = signif(tp_siteph_s$estimate, 3), triple_p = fmt_p(tp_siteph_s$p), AM_rate_of_change = signif(rate_siteph_s$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_siteph_s$AM_p), EcM_rate_of_change = signif(rate_siteph_s$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_siteph_s$EcM_p))

####################
## env_ECEC (within-site)
####################
g_ecec <- rgr_all_envmod2 %>% filter(!is.na(env_ECEC))
s_ecec <- surv_all_envmod2 %>% filter(!is.na(env_ECEC))
r_ecec <- rec_all_envmod2 %>% filter(!is.na(env_ECEC))

m_envmod_ecec_g <- fit_or_load("m_envmod_within_ECEC_SUPP_10_05_26.rds", lmer(envmod_growth_form2("env_ECEC"), data = g_ecec, REML = TRUE))
m_envmod_ecec_s <- fit_or_load("m_envmod_within_surv_ECEC_SUPP_10_05_26.rds", glmer(envmod_surv_form2("env_ECEC"), data = s_ecec, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
m_envmod_ecec_r <- fit_or_load("m_envmod_within_rec_ECEC_SUPP_10_05_26.rds", clogit(envmod_rec_form2("env_ECEC"), data = r_ecec, method = "efron"))

summary(m_envmod_ecec_g)
summary(m_envmod_ecec_s)
summary(m_envmod_ecec_r)
check_collinearity(m_envmod_ecec_g)
check_collinearity(m_envmod_ecec_s); check_overdispersion(m_envmod_ecec_s)
check_collinearity_safe(m_envmod_ecec_r, "env_ECEC recruitment")

tp_ecec_g <- get_envmod_triple_p(m_envmod_ecec_g)
tp_ecec_s <- get_envmod_triple_p(m_envmod_ecec_s)
tp_ecec_r <- get_envmod_triple_p(m_envmod_ecec_r)
rate_ecec_g <- get_envmod_rate_of_change(m_envmod_ecec_g, "env_ECEC")
rate_ecec_s <- get_envmod_rate_of_change(m_envmod_ecec_s, "env_ECEC")
rate_ecec_r <- get_envmod_rate_of_change(m_envmod_ecec_r, "env_ECEC", is_clogit = TRUE)
envmod_triple_rows[["ecec_g"]] <- data.frame(variable = "env_ECEC", scale_type = "within", vital_rate = "growth", triple_estimate = signif(tp_ecec_g$estimate, 3), triple_p = fmt_p(tp_ecec_g$p), AM_rate_of_change = signif(rate_ecec_g$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_ecec_g$AM_p), EcM_rate_of_change = signif(rate_ecec_g$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_ecec_g$EcM_p))
envmod_triple_rows[["ecec_s"]] <- data.frame(variable = "env_ECEC", scale_type = "within", vital_rate = "survival", triple_estimate = signif(tp_ecec_s$estimate, 3), triple_p = fmt_p(tp_ecec_s$p), AM_rate_of_change = signif(rate_ecec_s$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_ecec_s$AM_p), EcM_rate_of_change = signif(rate_ecec_s$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_ecec_s$EcM_p))
envmod_triple_rows[["ecec_r"]] <- data.frame(variable = "env_ECEC", scale_type = "within", vital_rate = "recruitment", triple_estimate = signif(tp_ecec_r$estimate, 3), triple_p = fmt_p(tp_ecec_r$p), AM_rate_of_change = signif(rate_ecec_r$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_ecec_r$AM_p), EcM_rate_of_change = signif(rate_ecec_r$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_ecec_r$EcM_p))

####################
## env_NO3_min (nitrification rate, within-site)
####################
g_no3min <- rgr_all_envmod2 %>% filter(!is.na(env_NO3_min))
s_no3min <- surv_all_envmod2 %>% filter(!is.na(env_NO3_min))
r_no3min <- rec_all_envmod2 %>% filter(!is.na(env_NO3_min))

m_envmod_no3min_g <- fit_or_load("m_envmod_within_NO3min_SUPP_10_05_26.rds", lmer(envmod_growth_form2("env_NO3_min"), data = g_no3min, REML = TRUE))
m_envmod_no3min_s <- fit_or_load("m_envmod_within_surv_NO3min_SUPP_10_05_26.rds", glmer(envmod_surv_form2("env_NO3_min"), data = s_no3min, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
m_envmod_no3min_r <- fit_or_load("m_envmod_within_rec_NO3min_SUPP_10_05_26.rds", clogit(envmod_rec_form2("env_NO3_min"), data = r_no3min, method = "efron"))

summary(m_envmod_no3min_g)
summary(m_envmod_no3min_s)
summary(m_envmod_no3min_r)
check_collinearity(m_envmod_no3min_g)
check_collinearity(m_envmod_no3min_s); check_overdispersion(m_envmod_no3min_s)
check_collinearity_safe(m_envmod_no3min_r, "env_NO3_min recruitment")

tp_no3min_g <- get_envmod_triple_p(m_envmod_no3min_g)
tp_no3min_s <- get_envmod_triple_p(m_envmod_no3min_s)
tp_no3min_r <- get_envmod_triple_p(m_envmod_no3min_r)
rate_no3min_g <- get_envmod_rate_of_change(m_envmod_no3min_g, "env_NO3_min")
rate_no3min_s <- get_envmod_rate_of_change(m_envmod_no3min_s, "env_NO3_min")
rate_no3min_r <- get_envmod_rate_of_change(m_envmod_no3min_r, "env_NO3_min", is_clogit = TRUE)
envmod_triple_rows[["no3min_g"]] <- data.frame(variable = "env_NO3_min", scale_type = "within", vital_rate = "growth", triple_estimate = signif(tp_no3min_g$estimate, 3), triple_p = fmt_p(tp_no3min_g$p), AM_rate_of_change = signif(rate_no3min_g$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_no3min_g$AM_p), EcM_rate_of_change = signif(rate_no3min_g$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_no3min_g$EcM_p))
envmod_triple_rows[["no3min_s"]] <- data.frame(variable = "env_NO3_min", scale_type = "within", vital_rate = "survival", triple_estimate = signif(tp_no3min_s$estimate, 3), triple_p = fmt_p(tp_no3min_s$p), AM_rate_of_change = signif(rate_no3min_s$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_no3min_s$AM_p), EcM_rate_of_change = signif(rate_no3min_s$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_no3min_s$EcM_p))
envmod_triple_rows[["no3min_r"]] <- data.frame(variable = "env_NO3_min", scale_type = "within", vital_rate = "recruitment", triple_estimate = signif(tp_no3min_r$estimate, 3), triple_p = fmt_p(tp_no3min_r$p), AM_rate_of_change = signif(rate_no3min_r$AM_rate, 3), AM_rate_of_change_p = fmt_p(rate_no3min_r$AM_p), EcM_rate_of_change = signif(rate_no3min_r$EcM_rate, 3), EcM_rate_of_change_p = fmt_p(rate_no3min_r$EcM_p))

####################
## consolidated short summary table (triple interaction only, all 7 variables)
####################
Table_EnvMod_Additional <- do.call(rbind, envmod_triple_rows)
rownames(Table_EnvMod_Additional) <- NULL
Table_EnvMod_Additional
write_xlsx(list(TripleInteraction_Additional = Table_EnvMod_Additional), path = "Table_EnvMod_TripleInteraction_Additional_SUPP.xlsx")
cat("Saved Table_EnvMod_TripleInteraction_Additional_SUPP.xlsx\n")

####################
## figures: within-site (6 vars x g/s/r) + between-site (1 var x g/s)
####################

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
get_envmod_site_dots <- function(data, env_var, slope_fun, model) {
  site_meds <- data %>% group_by(site) %>% summarise(med = median(.data[[env_var]], na.rm = TRUE), .groups = "drop")
  dots <- slope_fun(model, data, env_var, grid = unique(site_meds$med))
  dots %>% left_join(site_meds %>% rename(env_raw = med), by = "env_raw", relationship = "many-to-many")
}
make_envmod_panel <- function(df, x_lab, y_lab, dots = NULL) {
  p <- ggplot(df, aes(x = env_raw, y = slope, colour = myco, fill = myco)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 1.1) +
    scale_colour_manual(values = c("AM" = "dodgerblue", "EcM" = "goldenrod"), name = "myco") +
    scale_fill_manual(values = c("AM" = "dodgerblue", "EcM" = "goldenrod"), name = "myco") +
    labs(x = x_lab, y = y_lab) + theme_minimal(base_size = 14)
  if (!is.null(dots)) {
    dots <- dots %>% mutate(site_label = toupper(as.character(site)))
    p <- p + geom_point(data = dots, aes(x = env_raw, y = slope, colour = myco), size = 1.8) +
      ggrepel::geom_text_repel(data = dots, aes(x = env_raw, y = slope, label = site_label, colour = myco),
                                size = 2.8, fontface = "bold", show.legend = FALSE,
                                segment.size = 0.3, min.segment.length = 0, max.overlaps = Inf, seed = 1)
  }
  p
}

within_specs <- list(
  env_NO3     = list(g = m_envmod_no3_g,    s = m_envmod_no3_s,    r = m_envmod_no3_r,    gd = g_no3,    sd = s_no3,    rd = r_no3,    label = "Soil NO3-N (mg N/kg)"),
  env_pH      = list(g = m_envmod_pH_g,     s = m_envmod_pH_s,     r = m_envmod_pH_r,     gd = g_pH,     sd = s_pH,     rd = r_pH,     label = "Soil pH (within-site, HF excluded)"),
  env_NH4     = list(g = m_envmod_nh4_g,    s = m_envmod_nh4_s,    r = m_envmod_nh4_r,    gd = g_nh4,    sd = s_nh4,    rd = r_nh4,    label = "Soil NH4-N (mg N/kg)"),
  env_TIN     = list(g = m_envmod_tin_g,    s = m_envmod_tin_s,    r = m_envmod_tin_r,    gd = g_tin,    sd = s_tin,    rd = r_tin,    label = "Total inorganic N (mg N/kg)"),
  env_ECEC    = list(g = m_envmod_ecec_g,   s = m_envmod_ecec_s,   r = m_envmod_ecec_r,   gd = g_ecec,   sd = s_ecec,   rd = r_ecec,   label = "ECEC (cmol/kg)"),
  env_NO3_min = list(g = m_envmod_no3min_g, s = m_envmod_no3min_s, r = m_envmod_no3min_r, gd = g_no3min, sd = s_no3min, rd = r_no3min, label = "Nitrification rate")
)

within_rows <- list()
for (vname in names(within_specs)) {
  v <- within_specs[[vname]]
  g_curve <- get_envmod_slope_lmer(v$g, v$gd, vname); g_dots <- get_envmod_site_dots(v$gd, vname, get_envmod_slope_lmer, v$g)
  s_curve <- get_envmod_slope_lmer(v$s, v$sd, vname); s_dots <- get_envmod_site_dots(v$sd, vname, get_envmod_slope_lmer, v$s)
  r_curve <- get_envmod_slope_clogit(v$r, v$rd, vname); r_dots <- get_envmod_site_dots(v$rd, vname, get_envmod_slope_clogit, v$r)
  p_g <- make_envmod_panel(g_curve, v$label, "Growth: cmhs slope", dots = g_dots)
  p_s <- make_envmod_panel(s_curve, v$label, "Survival: cmhs slope", dots = s_dots)
  p_r <- make_envmod_panel(r_curve, v$label, "Recruitment: cmhs slope", dots = r_dots)
  within_rows[[vname]] <- p_g + p_s + p_r + plot_layout(ncol = 3)
}
Fig_Supp_EnvMod_Within_Additional <- Reduce(`/`, within_rows) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "top")
ggsave("Fig_Supp_EnvMod_Within_Additional_10_06_26.pdf", Fig_Supp_EnvMod_Within_Additional, width = 270/25.4, height = 520/25.4, units = "in", limitsize = FALSE)
ggsave("Fig_Supp_EnvMod_Within_Additional_10_06_26.png", Fig_Supp_EnvMod_Within_Additional, width = 270/25.4, height = 520/25.4, units = "in", dpi = 600, limitsize = FALSE)
cat("Saved Fig_Supp_EnvMod_Within_Additional_10_06_26.png/pdf\n")

g_siteph_curve <- get_envmod_slope_lmer(m_envmod_siteph_g, g_siteph, "site_phh2o_0_5"); g_siteph_dots <- get_envmod_site_dots(g_siteph, "site_phh2o_0_5", get_envmod_slope_lmer, m_envmod_siteph_g)
s_siteph_curve <- get_envmod_slope_lmer(m_envmod_siteph_s, s_siteph, "site_phh2o_0_5"); s_siteph_dots <- get_envmod_site_dots(s_siteph, "site_phh2o_0_5", get_envmod_slope_lmer, m_envmod_siteph_s)
p_siteph_g <- make_envmod_panel(g_siteph_curve, "Soil pH (between-site, 0-5cm)", "Growth: cmhs slope", dots = g_siteph_dots)
p_siteph_s <- make_envmod_panel(s_siteph_curve, "Soil pH (between-site, 0-5cm)", "Survival: cmhs slope", dots = s_siteph_dots)
Fig_Supp_EnvMod_Between_Additional <- (p_siteph_g + p_siteph_s + plot_layout(ncol = 2)) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "top")
ggsave("Fig_Supp_EnvMod_Between_Additional_10_06_26.pdf", Fig_Supp_EnvMod_Between_Additional, width = 180/25.4, height = 90/25.4, units = "in")
ggsave("Fig_Supp_EnvMod_Between_Additional_10_06_26.png", Fig_Supp_EnvMod_Between_Additional, width = 180/25.4, height = 90/25.4, units = "in", dpi = 600)
cat("Saved Fig_Supp_EnvMod_Between_Additional_10_06_26.png/pdf\n")

################################################################################
############# ANGIOSPERM/GYMNOSPERM (CLADE) ROBUSTNESS CHECKS #################
################################################################################
# Response to the conifer/angiosperm confound concern (most gymnosperms are
# EcM, most angiosperms are AM -- could the growth divergence just be
# taxonomy wearing a mycorrhizal costume?). Two checks only -- the
# same-clade-composition test (Test B) explored alongside this was dropped:
# gymnosperm and EcM overlap too heavily in this dataset to tell the two
# apart, so it doesn't cleanly answer anything beyond what these two give.

rgr_all_clade <- all_tree_env %>%
  mutate(
    myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
    myco = factor(myco, levels = c("AM", "EcM")), site = factor(site), spp = factor(spp),
    latin = factor(latin), major_clade = factor(major_clade),
    log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
  ) %>%
  filter(myco %in% c("AM", "EcM"), alive1 == 1, alive2 == 1, !is.na(rgr), rgr >= 0,
         !is.na(mycpercnci.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
         !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
         !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade))

####################
## CHECK 1: angiosperm/gymnosperm neighbor crowding added as a covariate,
## right alongside the mycorrhizal composition term -- does the mycorrhizal
## interaction survive when clade crowding is literally competing for the
## same variance in the same equation?
####################

rgr_angio_gymno <- rgr_all_clade %>% filter(!is.na(angioNCI.10), !is.na(gymnoNCI.10))

m_rgr_angio_gymno <- fit_or_load("m_rgr_angio_gymno_neighbor_SUPP_10_05_26.rds", lmer(
  rgr ~ scale(mycpercnci.10) * myco + scale(log_dbh1) + major_clade +
    scale(angioNCI.10) + scale(gymnoNCI.10) +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = rgr_angio_gymno, REML = TRUE
))

summary(m_rgr_angio_gymno)
r2_nakagawa(m_rgr_angio_gymno)
check_collinearity(m_rgr_angio_gymno)

####################
## CHECK 2: angiosperm-only subset -- remove every gymnosperm from the
## dataset entirely (and the taxonomic confound they carry), refit the same
## mycorrhizal model. major_clade dropped from the formula -- constant now.
####################

rgr_angio_only <- rgr_all_clade %>%
  filter(major_clade == "angiosperm") %>%
  mutate(major_clade = droplevels(major_clade), myco = droplevels(myco), site = droplevels(site), spp = droplevels(spp))

m_rgr_angio_only <- fit_or_load("m_rgr_angiosperm_only_SUPP_10_05_26.rds", lmer(
  rgr ~ scale(mycpercnci.10) * myco + scale(log_NCI10) + scale(log_dbh1) +
    scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin),
  data = rgr_angio_only, REML = TRUE
))

summary(m_rgr_angio_only)
r2_nakagawa(m_rgr_angio_only)
check_collinearity(m_rgr_angio_only)

emtrends(m_rgr_angio_only, pairwise ~ myco, var = "mycpercnci.10", data = rgr_angio_only)

####################
## tables (2 sheets, R2 appended)
####################

add_r2 <- function(tab, model) {
  r2 <- r2_nakagawa(model)
  extra <- tab[1:2, ]; extra[] <- NA
  extra$Term <- c("Marginal R2", "Conditional R2")
  extra$Estimate <- c(signif(r2$R2_marginal, 3), signif(r2$R2_conditional, 3))
  bind_rows(tab, extra)
}

####################
## Summary table: AM's own mycpercnci.10 slope, EcM's own slope, AM-EcM
## contrast -- all with p-values -- for both clade-robustness models. Same
## pattern as make_slope_table() in 05_Main_Models_And_Figures.R
## (AM/EcM significance wasn't previously surfaced here, only the raw
## coefficient table, which gives AM directly but not EcM's own value).
####################

make_clade_slope_summary <- function(model, data, model_label) {
  tr <- emtrends(model, ~ myco, var = "mycpercnci.10", data = data)
  tr_df <- as.data.frame(confint(tr))
  p_df <- as.data.frame(summary(tr, infer = c(FALSE, TRUE)))
  slopes <- data.frame(model = model_label, myco = tr_df$myco, estimate = tr_df$mycpercnci.10.trend,
                        SE = tr_df$SE, lwr = tr_df$asymp.LCL, upr = tr_df$asymp.UCL, p_value = p_df$p.value)
  pw <- emtrends(model, pairwise ~ myco, var = "mycpercnci.10", data = data)
  pw_df <- as.data.frame(confint(pw$contrasts))
  contrast_row <- data.frame(model = model_label, myco = "AM-EcM contrast", estimate = pw_df$estimate,
                              SE = pw_df$SE, lwr = pw_df$asymp.LCL, upr = pw_df$asymp.UCL,
                              p_value = as.data.frame(pw$contrasts)$p.value)
  rbind(slopes, contrast_row)
}

Table_CladeRobustness_Summary <- rbind(
  make_clade_slope_summary(m_rgr_angio_gymno, rgr_angio_gymno, "Angio_Gymno_Neighbor"),
  make_clade_slope_summary(m_rgr_angio_only, rgr_angio_only, "Angiosperm_Only_Subset")
)
Table_CladeRobustness_Summary
write.csv(Table_CladeRobustness_Summary, "Table_CladeRobustness_Summary_SUPP.csv", row.names = FALSE)

tab_angio_gymno <- tidy(m_rgr_angio_gymno, effects = "fixed", conf.int = TRUE, conf.method = "Wald") %>%
  select(term, estimate, conf.low, conf.high, df, statistic, p.value) %>%
  rename(Term = term, Estimate = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         DF = df, `t value` = statistic, `P-value` = p.value) %>%
  add_r2(m_rgr_angio_gymno)

tab_angio_only <- tidy(m_rgr_angio_only, effects = "fixed", conf.int = TRUE, conf.method = "Wald") %>%
  select(term, estimate, conf.low, conf.high, df, statistic, p.value) %>%
  rename(Term = term, Estimate = estimate, `Lower 95% CI` = conf.low, `Upper 95% CI` = conf.high,
         DF = df, `t value` = statistic, `P-value` = p.value) %>%
  add_r2(m_rgr_angio_only)

write_xlsx(list(Summary = Table_CladeRobustness_Summary, Angio_Gymno_Neighbor = tab_angio_gymno, Angiosperm_Only_Subset = tab_angio_only),
           path = "Table_CladeRobustness_SUPP_10_05_26.xlsx")
cat("Saved Table_CladeRobustness_SUPP_10_05_26.xlsx (3 sheets: Summary [AM/EcM own-slope significance] + 2 full models, R2 included)\n")

####################
## forest plot -- all 3 terms from ONE model (m_rgr_angio_gymno), so the
## clade-crowding covariates and the mycorrhizal interaction are directly
## comparable: literally estimated together in the same equation
####################

grab <- function(model, term, label, group) {
  ci <- confint(model, parm = term, method = "Wald")
  est <- fixef(model)[term]
  data.frame(label = label, group = group, estimate = unname(est), lwr = ci[1,1], upr = ci[1,2])
}
forest_df <- bind_rows(
  grab(m_rgr_angio_gymno, "scale(angioNCI.10)", "Angiosperm-neighbor crowding", "Clade-crowding covariate"),
  grab(m_rgr_angio_gymno, "scale(gymnoNCI.10)", "Gymnosperm-neighbor crowding", "Clade-crowding covariate"),
  grab(m_rgr_angio_gymno, "scale(mycpercnci.10):mycoEcM", "Mycorrhizal guild x NCI\n(same model, controlling for clade crowding)", "Mycorrhizal guild")
)
forest_df$label <- factor(forest_df$label, levels = rev(forest_df$label))

p_clade_forest <- ggplot(forest_df, aes(x = estimate, y = label, colour = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lwr, xmax = upr), width = 0.15, linewidth = 0.8, orientation = "y") +
  geom_point(size = 2.8) +
  scale_colour_manual(values = c("Clade-crowding covariate" = "grey40", "Mycorrhizal guild" = "firebrick")) +
  labs(x = "Estimate (95% CI), all terms from one model", y = NULL, colour = NULL,
       title = "Within one model, clade crowding has no effect\nbut the mycorrhizal interaction does") +
  theme_minimal(base_size = 18) + theme(legend.position = "top", plot.title = element_text(size = 15, hjust = 0.5))

ggsave("Fig_Supp_CladeRobustness_Forest_10_07_26.pdf", p_clade_forest, width = 260/25.4, height = 110/25.4, units = "in")
ggsave("Fig_Supp_CladeRobustness_Forest_10_07_26.png", p_clade_forest, width = 260/25.4, height = 110/25.4, units = "in", dpi = 600)
cat("Saved Fig_Supp_CladeRobustness_Forest_10_07_26.png/pdf\n")

####################
## angiosperm-only predicted growth curve (same style as main Fig 1's
## "overall" panel, restricted to the angiosperm-only subset)
####################

compute_centered_myco <- function(model, data, comp_var, grid_x, meds) {
  at_list <- c(setNames(list(grid_x), comp_var), meds)
  form <- as.formula(paste0("~ ", comp_var, " | myco"))
  emm <- emmeans(model, form, at = at_list, by = "myco", data = data)
  med_val <- median(data[[comp_var]], na.rm = TRUE)
  med_idx <- which.min(abs(grid_x - med_val))
  contr <- contrast(emm, method = "trt.vs.ctrl", ref = med_idx, by = "myco", adjust = "none")
  df <- as.data.frame(confint(contr))
  x_no_ref <- grid_x[-med_idx]
  out <- df %>% group_by(myco) %>% mutate(pct = x_no_ref) %>% ungroup() %>%
    transmute(myco, pct, diff = estimate, SE, lwr = asymp.LCL, upr = asymp.UCL)
  ref_rows <- data.frame(myco = levels(data$myco), pct = med_val, diff = 0, SE = 0, lwr = 0, upr = 0)
  bind_rows(out, ref_rows) %>% arrange(myco, pct)
}

grid_angio <- seq(0, 100, length.out = 200)
meds_angio <- list(
  log_NCI10 = median(rgr_angio_only$log_NCI10, na.rm = TRUE), log_dbh1 = median(rgr_angio_only$log_dbh1, na.rm = TRUE),
  env_pH = median(rgr_angio_only$env_pH, na.rm = TRUE), env_elevation = median(rgr_angio_only$env_elevation, na.rm = TRUE),
  env_slope = median(rgr_angio_only$env_slope, na.rm = TRUE)
)
centered_angio_only <- compute_centered_myco(m_rgr_angio_only, rgr_angio_only, "mycpercnci.10", grid_angio, meds_angio)

p_angio_only <- ggplot(centered_angio_only, aes(x = pct, y = diff, colour = myco, fill = myco)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) +
  scale_colour_manual(values = c("AM" = "dodgerblue", "EcM" = "goldenrod"), name = "Mycorrhizal type") +
  scale_fill_manual(values = c("AM" = "dodgerblue", "EcM" = "goldenrod"), name = "Mycorrhizal type") +
  labs(x = "% Conmycorrhizal NCI, angiosperms only",
       y = "Relative growth rate") +
  presentation_theme

ggsave("Fig_Supp_CladeRobustness_AngiospermOnly_10_07_26.pdf", p_angio_only, width = 190/25.4, height = 120/25.4, units = "in")
ggsave("Fig_Supp_CladeRobustness_AngiospermOnly_10_07_26.png", p_angio_only, width = 190/25.4, height = 120/25.4, units = "in", dpi = 600)
cat("Saved Fig_Supp_CladeRobustness_AngiospermOnly_10_07_26.png/pdf\n")

################################################################################
##################### RADIUS SENSITIVITY (growth/survival/recruitment) #######
################################################################################
# Replaces the never-fully-landed radius_sensitivity_*.R scripts (data/
# pipeline_outputs/Supplementary_Sensitivity_Analyses/radius_sensitivity/),
# which wrote their results only to scratchpad and were never actually saved
# into the project -- the *_AIC.csv files that ended up in that folder are
# not reproducible from any script in the repo. This is the real, reproducible
# replacement, reusing all_tree_env and used_available_dat already loaded
# above (no re-read).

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

radii <- c(5, 10, 15, 20)

## ---- GROWTH: ML (REML = FALSE) since AIC/BIC comparison requires it; same ----
## ---- models reused for the AM/EcM slope-by-radius table (no double fitting) ----

fit_rgr_radius <- function(radius) {
  cmhs_var <- paste0("nci.conmycdiffspp.", radius)
  nci_var  <- paste0("NCI.", radius)
  dat <- all_tree_env %>%
    mutate(
      myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
      myco = factor(myco, levels = c("AM", "EcM")),
      site = factor(site), latin = factor(latin), major_clade = factor(major_clade),
      log_dbh1 = log(dbh1), log_NCI_r = log1p(.data[[nci_var]])
    ) %>%
    filter(
      myco %in% c("AM", "EcM"), alive1 == 1, alive2 == 1, !is.na(rgr), rgr >= 0,
      !is.na(.data[[cmhs_var]]), !is.na(.data[[nci_var]]), !is.na(dbh1), dbh1 > 0,
      !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
      !is.na(site), !is.na(latin), !is.na(major_clade)
    )
  form <- as.formula(paste0(
    "rgr ~ scale(", cmhs_var, ") * myco + scale(log_NCI_r) + scale(log_dbh1) + major_clade + ",
    "scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin)"
  ))
  mod <- fit_or_load(paste0("m_rgr_radius_", radius, "_SENS.rds"), lmer(form, data = dat, REML = FALSE))
  list(radius = radius, n = nrow(dat), n_sites = n_distinct(dat$site), n_species = n_distinct(dat$latin), model = mod)
}

cat("Fitting growth model at 4 radii...\n")
rgr_radius_fits <- lapply(radii, fit_rgr_radius)

rgr_radius_tab <- bind_rows(lapply(rgr_radius_fits, function(f) {
  m <- f$model; b <- fixef(m); V <- as.matrix(vcov(m)); nm <- names(b)
  cmhs_var <- paste0("nci.conmycdiffspp.", f$radius)
  main_term <- nm[grepl(cmhs_var, nm, fixed = TRUE) & !grepl(":", nm)]
  int_term  <- nm[grepl(cmhs_var, nm, fixed = TRUE) & grepl(":", nm)]
  cbind(
    data.frame(radius = f$radius, n = f$n, n_sites = f$n_sites, n_species = f$n_species,
               AIC = AIC(m), BIC = BIC(m), logLik = as.numeric(logLik(m))),
    extract_am_ecm(b, V, main_term, int_term)
  )
})) %>% arrange(AIC)

cat("--- Growth: AIC + AM/EcM cmhs slope by radius ---\n")
print(rgr_radius_tab, digits = 6)

## ---- SURVIVAL ----

fit_surv_radius <- function(radius) {
  cmhs_var <- paste0("nci.conmycdiffspp.", radius)
  nci_var  <- paste0("NCI.", radius)
  dat <- all_tree_env %>%
    mutate(
      myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
      myco = factor(myco, levels = c("AM", "EcM")),
      site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
      surv = ifelse(mort == 1, 0, 1), log_dbh1 = log(dbh1), log_NCI_r = log1p(.data[[nci_var]])
    ) %>%
    filter(
      myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
      !is.na(.data[[cmhs_var]]), !is.na(.data[[nci_var]]), !is.na(dbh1), dbh1 > 0,
      !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope),
      !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade)
    )
  form <- as.formula(paste0(
    "surv ~ scale(", cmhs_var, ") * myco + scale(log_NCI_r) + scale(log_dbh1) + major_clade + ",
    "scale(env_pH) + scale(env_elevation) + scale(env_slope) + (1 | site) + (1 | latin)"
  ))
  mod <- fit_or_load(paste0("m_surv_radius_", radius, "_SENS.rds"),
                      glmer(form, data = dat, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
  list(radius = radius, n = nrow(dat), model = mod)
}

cat("\nFitting survival model at 4 radii...\n")
surv_radius_fits <- lapply(radii, fit_surv_radius)

surv_radius_tab <- bind_rows(lapply(surv_radius_fits, function(f) {
  m <- f$model; b <- fixef(m); V <- as.matrix(vcov(m)); nm <- names(b)
  cmhs_var <- paste0("nci.conmycdiffspp.", f$radius)
  main_term <- nm[grepl(cmhs_var, nm, fixed = TRUE) & !grepl(":", nm)]
  int_term  <- nm[grepl(cmhs_var, nm, fixed = TRUE) & grepl(":", nm)]
  cbind(
    data.frame(radius = f$radius, n = f$n, AIC = AIC(m), BIC = BIC(m), logLik = as.numeric(logLik(m))),
    extract_am_ecm(b, V, main_term, int_term)
  )
})) %>% arrange(AIC)

cat("--- Survival: AIC + AM/EcM cmhs slope by radius ---\n")
print(surv_radius_tab, digits = 6)

## ---- RECRUITMENT ----
## Radius 10 reuses the real, already-computed NCI.10/cmhsNCI.10 columns. 5/15/
## 20 require recomputing NCI at that radius via spatial cross-pairing --
## validated below (radius=10 recomputed vs. the real cached columns) BEFORE
## trusting the 5/15/20 results; if validation fails, those results are not
## written out.

adults <- all_tree_env %>%
  filter(alive1 == 1, myco %in% c("AM", "ECM"), !is.na(x), !is.na(y), !is.na(dbh1), dbh1 > 0, !is.na(spp)) %>%
  select(site, x, y, dbh1, myco, spp) %>%
  as.data.table()

pts <- as.data.table(used_available_dat)[, .(point_id, site, x, y, candidate_myco, candidate_spp)]

compute_nci_at_radius <- function(points_dt, adults_dt, radius) {
  out <- vector("list", 0)
  for (s in unique(points_dt$site)) {
    pts_s <- points_dt[site == s]; ad_s <- adults_dt[site == s]
    if (nrow(pts_s) == 0 || nrow(ad_s) == 0) next
    pp_pts <- ppp(pts_s$x, pts_s$y, window = owin(range(c(pts_s$x, ad_s$x)), range(c(pts_s$y, ad_s$y))))
    pp_ad  <- ppp(ad_s$x, ad_s$y, window = pp_pts$window)
    cp <- crosspairs(pp_pts, pp_ad, rmax = radius, what = "ijd")
    if (length(cp$i) == 0) {
      res <- data.table(point_id = pts_s$point_id, NCI_R = 0, cmhsNCI_R = 0)
    } else {
      dtab <- data.table(i = cp$i, dis = cp$d, p_myco = pts_s$candidate_myco[cp$i], p_spp = pts_s$candidate_spp[cp$i],
                          a_myco = ad_s$myco[cp$j], a_spp = ad_s$spp[cp$j], a_dbh = ad_s$dbh1[cp$j])
      dtab <- dtab[dis > 0.01]
      dtab[, contrib := (a_dbh^2) / (dis^2)]
      dtab[, is_cmhs := (a_myco == p_myco) & (a_spp != p_spp)]
      agg <- dtab[, .(NCI_R = sum(contrib), cmhsNCI_R = sum(contrib[is_cmhs])), by = i]
      res <- data.table(point_id = pts_s$point_id[agg$i], NCI_R = agg$NCI_R, cmhsNCI_R = agg$cmhsNCI_R)
      missing_ids <- setdiff(pts_s$point_id, res$point_id)
      if (length(missing_ids) > 0) res <- rbind(res, data.table(point_id = missing_ids, NCI_R = 0, cmhsNCI_R = 0))
    }
    out[[length(out) + 1]] <- res
  }
  rbindlist(out)
}

cat("\n--- VALIDATION: recomputing radius=10, comparing to real cached NCI.10/cmhsNCI.10 ---\n")
uad_dt <- as.data.table(used_available_dat)
val10 <- compute_nci_at_radius(pts, adults, 10)
val10 <- merge(val10, uad_dt[, .(point_id, NCI.10, cmhsNCI.10)], by = "point_id")
val10[, rel_diff_NCI := abs(NCI_R - NCI.10) / pmax(NCI.10, 1e-9)]
val10[, rel_diff_cmhs := abs(cmhsNCI_R - cmhsNCI.10) / pmax(cmhsNCI.10, 1e-9)]
pct_within_5pct_NCI <- round(100 * mean(val10$rel_diff_NCI <= 0.05, na.rm = TRUE), 2)
cor_NCI <- cor(val10$NCI_R, val10$NCI.10, use = "complete.obs")
cor_cmhs <- cor(val10$cmhsNCI_R, val10$cmhsNCI.10, use = "complete.obs")
cat("NCI.10: median rel diff =", median(val10$rel_diff_NCI, na.rm = TRUE), " | % within 5% =", pct_within_5pct_NCI, "%\n")
cat("cmhsNCI.10: median rel diff =", median(val10$rel_diff_cmhs, na.rm = TRUE), "\n")
cat("correlation NCI_R vs NCI.10:", cor_NCI, " | cmhsNCI_R vs cmhsNCI.10:", cor_cmhs, "\n")

validation_passed <- pct_within_5pct_NCI > 85 && cor_cmhs > 0.9

if (!validation_passed) {
  cat("\n*** VALIDATION FAILED -- recomputed radii do not reproduce the real cached NCI.10/cmhsNCI.10 closely enough. STOPPING; recruitment radius-sensitivity results NOT written. ***\n")
  rec_radius_tab <- NULL
} else {
  cat("Validation passed. Proceeding to radius 5/15/20.\n")

  all_radii_nci <- list(`10` = val10[, .(point_id, NCI_R = NCI.10, cmhsNCI_R = cmhsNCI.10)])
  for (r in c(5, 15, 20)) {
    cat("Computing radius", r, "...\n")
    all_radii_nci[[as.character(r)]] <- compute_nci_at_radius(pts, adults, r)[, .(point_id, NCI_R, cmhsNCI_R)]
  }

  rec_radius_tab <- bind_rows(lapply(radii, function(r) {
    nci_r <- all_radii_nci[[as.character(r)]]
    dat_r <- merge(uad_dt, nci_r, by = "point_id") %>%
      mutate(
        focal_myco = case_when(candidate_myco == "ECM" ~ "EcM", candidate_myco == "AM" ~ "AM", TRUE ~ NA_character_),
        focal_myco = factor(focal_myco, levels = c("AM", "EcM")),
        l_source = log1p(source_consp_stems_10_30),
        hetperc_equiv_r = ifelse(NCI_R == 0 | is.na(NCI_R), NA_real_, (cmhsNCI_R / NCI_R) * 100)
      ) %>%
      filter(!is.na(focal_myco), !is.na(hetperc_equiv_r))

    m <- fit_or_load(paste0("m_rec_radius_", r, "_SENS.rds"),
                      clogit(used ~ l_source + hetperc_equiv_r + focal_myco:hetperc_equiv_r + strata(match_id), data = dat_r, method = "efron"))
    b <- coef(m); V <- as.matrix(vcov(m)); nm <- names(b)
    main_term <- "hetperc_equiv_r"
    int_term  <- nm[grepl("hetperc_equiv_r", nm, fixed = TRUE) & grepl("focal_mycoEcM", nm, fixed = TRUE)]
    cbind(
      data.frame(radius = r, n = nrow(dat_r), n_strata = n_distinct(dat_r$match_id), AIC = AIC(m), logLik = as.numeric(logLik(m))),
      extract_am_ecm(b, V, main_term, int_term)
    )
  })) %>% arrange(AIC)

  cat("--- Recruitment: AIC + AM/EcM cmhs slope by radius ---\n")
  print(rec_radius_tab, digits = 6)
}

## ---- combined workbook ----

radius_sheets <- list(Growth = rgr_radius_tab, Survival = surv_radius_tab)
if (!is.null(rec_radius_tab)) radius_sheets$Recruitment <- rec_radius_tab

write_xlsx(radius_sheets, path = "Table_RadiusSensitivity_SUPP_v1.xlsx")
cat("\nSaved Table_RadiusSensitivity_SUPP_v1.xlsx (", length(radius_sheets), "sheets: AIC + AM/EcM slope by radius, each vital rate)\n")

################################################################################
##### BH-CORRECTED ENVIRONMENTAL-MODERATOR SCREEN -- SINGLE MODEL #############
################################################################################
# Family = all 11 environmental moderators, WITHIN one vital rate (growth,
# survival, recruitment each corrected separately) -- because growth/survival/
# recruitment are reported as three separate analyses (separate models,
# separate figures, separate sample sizes/outcome types -- there's no single
# coherent "demography" claim to pool them into). AM and EcM stay pooled in
# the same family per vital rate, since each moderator model produces one
# shared test of whether that variable moderates the composition effect at
# all, just estimated separately for AM/EcM.
#
# 10 of the 11 variables are already fit above: env_NO3/env_pH/env_NH4/
# env_TIN/env_ECEC/env_NO3_min in this script's own "ENVIRONMENTAL MODULATION
# -- ADDITIONAL VARIABLES" section just above, env_N_min_total/env_P/
# site_aet/site_mean_N_0_30 cached in 04_Main_models_and_figures (same
# formula, fit there instead, read-only here -- no refit). site_CN_0_30 has
# no existing single-term fit anywhere in the repo, so it's fit fresh here,
# same "between" formula/data as site_aet and site_mean_N_0_30 above it.
# site_phh2o_0_5 is fit above too but dropped from this family -- not
# discussed anywhere in the manuscript text and not re-added.

main_models_dir <- file.path(project_root, "data", "pipeline_outputs", "04_Main_models_and_figures")

m_envmod_cn_g <- fit_or_load("m_envmod_within_CN_0_30.rds", lmer(envmod_growth_form2("site_CN_0_30"), data = rgr_all_envmod2 %>% filter(!is.na(site_CN_0_30)), REML = TRUE))
m_envmod_cn_s <- fit_or_load("m_envmod_surv_between_site_CN_0_30.rds", glmer(envmod_surv_form2("site_CN_0_30"), data = surv_all_envmod2 %>% filter(!is.na(site_CN_0_30)), family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))
m_envmod_cn_r <- fit_or_load("m_envmod_recruit_between_site_CN_0_30.rds", clogit(envmod_rec_form2("site_CN_0_30"), data = rec_all_envmod2 %>% filter(!is.na(site_CN_0_30)), method = "efron"))
check_collinearity(m_envmod_cn_g)
check_collinearity(m_envmod_cn_s); check_overdispersion(m_envmod_cn_s)
check_collinearity_safe(m_envmod_cn_r, "site_CN_0_30 recruitment")

# same two_way/three_way extraction as get_envmod_rate_of_change() above, but
# also returning SE (needed for the table here, not just a p-value).
get_envmod_rate_full <- function(model, env_var, is_clogit = FALSE) {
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
  am_est <- unname(b[two_way]); am_se <- sqrt(V[two_way, two_way])
  grad <- setNames(rep(0, length(b)), nm); grad[two_way] <- 1; grad[three_way] <- 1
  ec_est <- unname(sum(grad * b)); ec_se <- sqrt(as.numeric(t(grad) %*% V %*% grad))
  data.frame(
    myco = c("AM", "EcM"), estimate = c(am_est, ec_est), SE = c(am_se, ec_se),
    p_value = c(2 * pnorm(-abs(am_est / am_se)), 2 * pnorm(-abs(ec_est / ec_se)))
  )
}

single_model_specs <- list(
  list(variable = "env_N_min_total",  scale_type = "within",  g = fit_or_load(file.path(main_models_dir, "m_envmod_within_Nmin.rds"), NULL), s = fit_or_load(file.path(main_models_dir, "m_envmod_surv_within_env_N_min_total.rds"), NULL), r = fit_or_load(file.path(main_models_dir, "m_envmod_recruit_within_env_N_min_total.rds"), NULL)),
  list(variable = "env_P",            scale_type = "within",  g = fit_or_load(file.path(main_models_dir, "m_envmod_within_P.rds"), NULL),    s = fit_or_load(file.path(main_models_dir, "m_envmod_surv_within_env_P.rds"), NULL),    r = fit_or_load(file.path(main_models_dir, "m_envmod_recruit_within_env_P.rds"), NULL)),
  list(variable = "site_aet",         scale_type = "between", g = fit_or_load(file.path(main_models_dir, "m_envmod_between_aet.rds"), NULL), s = fit_or_load(file.path(main_models_dir, "m_envmod_surv_between_site_aet.rds"), NULL), r = fit_or_load(file.path(main_models_dir, "m_envmod_recruit_between_site_aet.rds"), NULL)),
  list(variable = "site_mean_N_0_30", scale_type = "between", g = fit_or_load(file.path(main_models_dir, "m_envmod_between_siteN.rds"), NULL), s = fit_or_load(file.path(main_models_dir, "m_envmod_surv_between_site_mean_N_0_30.rds"), NULL), r = fit_or_load(file.path(main_models_dir, "m_envmod_recruit_between_site_mean_N_0_30.rds"), NULL)),
  list(variable = "env_NO3",     scale_type = "within",  g = m_envmod_no3_g,    s = m_envmod_no3_s,    r = m_envmod_no3_r),
  list(variable = "env_pH",      scale_type = "within",  g = m_envmod_pH_g,     s = m_envmod_pH_s,     r = m_envmod_pH_r),
  list(variable = "env_NH4",     scale_type = "within",  g = m_envmod_nh4_g,    s = m_envmod_nh4_s,    r = m_envmod_nh4_r),
  list(variable = "env_TIN",     scale_type = "within",  g = m_envmod_tin_g,    s = m_envmod_tin_s,    r = m_envmod_tin_r),
  list(variable = "env_ECEC",    scale_type = "within",  g = m_envmod_ecec_g,   s = m_envmod_ecec_s,   r = m_envmod_ecec_r),
  list(variable = "env_NO3_min", scale_type = "within",  g = m_envmod_no3min_g, s = m_envmod_no3min_s, r = m_envmod_no3min_r),
  list(variable = "site_CN_0_30", scale_type = "between", g = m_envmod_cn_g,    s = m_envmod_cn_s,     r = m_envmod_cn_r)
)

single_model_rows <- lapply(single_model_specs, function(spec) {
  bind_rows(
    get_envmod_rate_full(spec$g, spec$variable) %>% mutate(vital_rate = "growth"),
    get_envmod_rate_full(spec$s, spec$variable) %>% mutate(vital_rate = "survival"),
    get_envmod_rate_full(spec$r, spec$variable, is_clogit = TRUE) %>% mutate(vital_rate = "recruitment")
  ) %>% mutate(variable = spec$variable, scale_type = spec$scale_type)
})
Table_EnvMod_SingleModel_BH <- bind_rows(single_model_rows) %>%
  group_by(vital_rate) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  select(variable, scale_type, vital_rate, myco, estimate, SE, p_value, q_value) %>%
  arrange(vital_rate, variable, myco)

write.csv(Table_EnvMod_SingleModel_BH, "Table_EnvMod_SingleModel_BH_SUPP_v1.csv", row.names = FALSE)
write_xlsx(list(SingleModel = Table_EnvMod_SingleModel_BH), path = "Table_EnvMod_SingleModel_BH_SUPP_v1.xlsx")
cat("\n=== Table_EnvMod_SingleModel_BH_SUPP_v1.csv/xlsx (", nrow(Table_EnvMod_SingleModel_BH), "rows: 11 variables x up to 3 vital rates x 2 myco) ===\n")

################################################################################
##### BH-CORRECTED ENVIRONMENTAL-MODERATOR SCREEN -- JOINT MODEL (H-D/C-D/C-H) #
################################################################################
# Same 11-variable family and same per-vital-rate BH correction as the single-
# model screen above, but for the joint model's three contrasts (H-D, C-D,
# C-H -- same contrasts reported throughout this project; Extended Data
# relabels them HC-HH/CC-HH/CC-HC for the figure legends there). All three
# contrasts are included (not H-D alone) because the manuscript text
# interprets all three for these joint environmental models -- e.g. "the
# conspecific penalty relative to heteromycorrhizal neighbors (C-D) did not
# change with AET, while the H-D contrast shifted from positive to negative
# and the C-H gap narrowed" -- so the correction family needs to match what's
# being claimed, not just the H-D column.
#
# All 11 joint models are already fit and cached by
# 08_Extended_Data_Figures.R (EXPLORATORY_Joint_EnvMod/) -- read-
# only here, no refit. The contrast-extraction machinery (find_term(),
# per-variable data construction, the HC-HH/CC-HH/CC-HC weight definitions)
# is copied verbatim from that script's shared contrast-extraction code, just
# collapsed to a single rate+SE+p per contrast instead of a full curve.

joint_models_dir <- file.path(project_root, "data", "pipeline_outputs", "EXPLORATORY_Joint_EnvMod")

# dat_rec above only has hetperc_equiv (for the single-term "additional
# variables" models); the joint model also needs consperc_equiv, so it's
# computed fresh here rather than reusing rec_all_envmod2.
rec_dat_pct <- dat_rec %>%
  mutate(
    consperc_equiv = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (conspNCI.10 / NCI.10) * 100),
    hetperc_equiv  = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (cmhsNCI.10 / NCI.10) * 100)
  )

joint_find_term <- function(nm, must_have, must_not_have = character(0), ncolon) {
  ok <- rep(TRUE, length(nm))
  for (s in must_have) ok <- ok & grepl(s, nm, fixed = TRUE)
  for (s in must_not_have) ok <- ok & !grepl(s, nm, fixed = TRUE)
  ok <- ok & (lengths(regmatches(nm, gregexpr(":", nm))) == ncolon)
  out <- nm[ok]
  if (length(out) != 1) stop(paste0("joint_find_term: expected 1 match, got ", length(out), " for ", paste(must_have, collapse = ",")))
  out
}

build_joint_envmod_data <- function(vname, exclude_sites, use_env_covariates) {
  covar_filter <- if (use_env_covariates) quote(!is.na(env_pH) & !is.na(env_elevation) & !is.na(env_slope)) else quote(TRUE)
  g_data <- all_tree_env %>%
    mutate(myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_), myco = factor(myco, levels = c("AM", "EcM")),
           site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
           log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)) %>%
    filter(myco %in% c("AM", "EcM"), alive1 == 1, alive2 == 1, !is.na(rgr), rgr >= 0,
           !is.na(consppercnci.10), !is.na(nci.conmycdiffspp.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
           !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope), !is.na(.data[[vname]]),
           !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade),
           !(tolower(as.character(site)) %in% tolower(exclude_sites)))
  s_data <- all_tree_env %>%
    mutate(myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_), myco = factor(myco, levels = c("AM", "EcM")),
           site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
           surv = ifelse(mort == 1, 0, 1), log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)) %>%
    filter(myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
           !is.na(consppercnci.10), !is.na(nci.conmycdiffspp.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
           !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope), !is.na(.data[[vname]]),
           !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade),
           !(tolower(as.character(site)) %in% tolower(exclude_sites)))
  r_data <- rec_dat_pct %>% filter(!is.na(consperc_equiv), !is.na(hetperc_equiv), !is.na(.data[[vname]]))
  if (length(exclude_sites) > 0) r_data <- r_data %>% filter(!(tolower(as.character(site)) %in% tolower(exclude_sites)))
  list(g = g_data, s = s_data, r = r_data)
}

joint_contrast_defs <- list("H-D" = list(consp_w = 0, cmhs_w = 1), "C-D" = list(consp_w = 1, cmhs_w = 0), "C-H" = list(consp_w = 1, cmhs_w = -1))

get_joint_envmod_rate <- function(model, is_clogit, vname, sd_consp, sd_cmhs) {
  b <- if (is_clogit) coef(model) else fixef(model)
  if (is_clogit) b[is.na(b)] <- 0
  V <- as.matrix(vcov(model)); nm <- names(b)
  myco_tag <- if (is_clogit) "focal_mycoEcM" else "mycoEcM"
  consp_main <- if (is_clogit) "consperc_equiv" else "scale(consppercnci.10)"
  cmhs_main  <- if (is_clogit) "hetperc_equiv"  else "scale(nci.conmycdiffspp.10)"
  consp_env <- joint_find_term(nm, c(consp_main, vname), c(myco_tag), ncolon = 1)
  cmhs_env  <- joint_find_term(nm, c(cmhs_main, vname), c(myco_tag), ncolon = 1)
  consp_myco_env <- joint_find_term(nm, c(consp_main, myco_tag, vname), character(0), ncolon = 2)
  cmhs_myco_env  <- joint_find_term(nm, c(cmhs_main, myco_tag, vname), character(0), ncolon = 2)

  mkvec <- function(w) { v <- setNames(numeric(length(b)), nm); for (t in names(w)) v[t] <- v[t] + w[[t]]; v }
  calc <- function(v) { est <- sum(v * b); se <- sqrt(as.numeric(t(v) %*% V %*% v)); c(estimate = unname(est), SE = unname(se), p_value = unname(2 * pnorm(-abs(est / se)))) }

  rows <- lapply(names(joint_contrast_defs), function(code) {
    cw <- joint_contrast_defs[[code]]$consp_w; hw <- joint_contrast_defs[[code]]$cmhs_w
    w_am <- list()
    if (cw != 0) w_am[[consp_env]] <- cw * (1 / sd_consp)
    if (hw != 0) w_am[[cmhs_env]] <- (if (!is.null(w_am[[cmhs_env]])) w_am[[cmhs_env]] else 0) + hw * (1 / sd_cmhs)
    w_ec <- w_am
    if (cw != 0) w_ec[[consp_myco_env]] <- (if (!is.null(w_ec[[consp_myco_env]])) w_ec[[consp_myco_env]] else 0) + cw * (1 / sd_consp)
    if (hw != 0) w_ec[[cmhs_myco_env]]  <- (if (!is.null(w_ec[[cmhs_myco_env]])) w_ec[[cmhs_myco_env]] else 0) + hw * (1 / sd_cmhs)
    bind_rows(
      c(contrast_code = code, myco = "AM", calc(mkvec(w_am))),
      c(contrast_code = code, myco = "EcM", calc(mkvec(w_ec)))
    )
  })
  bind_rows(rows) %>% mutate(estimate = as.numeric(estimate), SE = as.numeric(SE), p_value = as.numeric(p_value))
}

joint_model_specs <- list(
  list(variable = "env_N_min_total",  scale_type = "within",  use_env_covariates = TRUE,  exclude_sites = character(0)),
  list(variable = "env_P",            scale_type = "within",  use_env_covariates = TRUE,  exclude_sites = character(0)),
  list(variable = "env_NH4",          scale_type = "within",  use_env_covariates = FALSE, exclude_sites = character(0)),
  list(variable = "env_TIN",          scale_type = "within",  use_env_covariates = FALSE, exclude_sites = character(0)),
  list(variable = "env_ECEC",         scale_type = "within",  use_env_covariates = FALSE, exclude_sites = character(0)),
  list(variable = "env_pH",           scale_type = "within",  use_env_covariates = FALSE, exclude_sites = "hf"),
  list(variable = "site_aet",         scale_type = "between", use_env_covariates = TRUE,  exclude_sites = character(0)),
  list(variable = "site_mean_N_0_30", scale_type = "between", use_env_covariates = TRUE,  exclude_sites = character(0)),
  list(variable = "env_NO3",          scale_type = "within",  use_env_covariates = FALSE, exclude_sites = character(0)),
  list(variable = "env_NO3_min",      scale_type = "within",  use_env_covariates = FALSE, exclude_sites = character(0)),
  list(variable = "site_CN_0_30",     scale_type = "between", use_env_covariates = TRUE,  exclude_sites = character(0))
)

joint_model_rows <- lapply(joint_model_specs, function(spec) {
  vname <- spec$variable
  d <- build_joint_envmod_data(vname, spec$exclude_sites, spec$use_env_covariates)
  sd_consp_g <- sd(d$g$consppercnci.10, na.rm = TRUE); sd_cmhs_g <- sd(d$g$nci.conmycdiffspp.10, na.rm = TRUE)
  sd_consp_s <- sd(d$s$consppercnci.10, na.rm = TRUE); sd_cmhs_s <- sd(d$s$nci.conmycdiffspp.10, na.rm = TRUE)

  m_g <- readRDS(file.path(joint_models_dir, paste0("m_rgr_jointenvmod_", vname, ".rds")))
  m_s <- readRDS(file.path(joint_models_dir, paste0("m_surv_jointenvmod_", vname, ".rds")))
  m_r <- readRDS(file.path(joint_models_dir, paste0("m_rec_jointenvmod_", vname, ".rds")))

  bind_rows(
    get_joint_envmod_rate(m_g, FALSE, vname, sd_consp_g, sd_cmhs_g) %>% mutate(vital_rate = "growth"),
    get_joint_envmod_rate(m_s, FALSE, vname, sd_consp_s, sd_cmhs_s) %>% mutate(vital_rate = "survival"),
    get_joint_envmod_rate(m_r, TRUE, vname, 1, 1) %>% mutate(vital_rate = "recruitment")
  ) %>% mutate(variable = vname, scale_type = spec$scale_type)
})
Table_EnvMod_JointModel_BH <- bind_rows(joint_model_rows) %>%
  group_by(vital_rate) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  select(variable, scale_type, vital_rate, myco, contrast_code, estimate, SE, p_value, q_value) %>%
  arrange(vital_rate, contrast_code, variable, myco)

## ---- verification: confirm the per-vital-rate family is what's actually used ----
# (each vital rate's own set of q-values must be invariant to the other two
# vital rates' p-values -- i.e. corrected independently, not pooled)
for (tbl in list(Table_EnvMod_SingleModel_BH, Table_EnvMod_JointModel_BH)) {
  for (vr in unique(tbl$vital_rate)) {
    sub <- tbl %>% filter(vital_rate == vr)
    recheck <- p.adjust(sub$p_value, method = "BH")
    stopifnot(max(abs(recheck - sub$q_value)) < 1e-8)
  }
}
cat("\nBH correction is independent per vital rate (growth/survival/recruitment each their own family).\n")

write.csv(Table_EnvMod_JointModel_BH, "Table_EnvMod_JointModel_BH_SUPP_v1.csv", row.names = FALSE)
write_xlsx(list(JointModel = Table_EnvMod_JointModel_BH), path = "Table_EnvMod_JointModel_BH_SUPP_v1.xlsx")
cat("\n=== Table_EnvMod_JointModel_BH_SUPP_v1.csv/xlsx (", nrow(Table_EnvMod_JointModel_BH), "rows: 11 variables x up to 3 vital rates x 2 myco x 3 contrasts [H-D, C-D, C-H]) ===\n")
print(Table_EnvMod_JointModel_BH %>% filter(q_value < 0.05) %>% select(variable, vital_rate, myco, contrast_code, p_value, q_value), digits = 4)
