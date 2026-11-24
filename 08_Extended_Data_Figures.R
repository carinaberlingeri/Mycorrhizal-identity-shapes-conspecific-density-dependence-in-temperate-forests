################################################################################
############# EXTENDED DATA FIGS 3-9: JOINT-MODEL ENV-MOD CONTRASTS + ABSOLUTE
################################################################################
# Author: Carina Berlingeri
# Purpose: makes all of the Extended Data figures -- Figs 3-8, the 11
# environmental-moderation variables paired up (or standalone for C:N ratio)
# to match how they're numbered in the manuscript, plus Fig. 9, the absolute
# (non-centered) growth/survival/recruitment predictions with raw data
# overlaid. reuses the same contrast-extraction math and the same cached
# models I already fit while exploring this (same fit_or_load() cache
# filenames, so nothing gets refit here) -- just relabeled:
#  - contrast codes match the main text's joint-contrast figure exactly:
#    HC-HH (Mycorrhizal effect), CC-HH (Combined effect), CC-HC (Species
#    effect), same weights I used while exploring, just renamed for symmetry
#    with the main figure.
#  - legend retitled "Mycorrhizal type" (was just "myco").
#  - 11 variables total in Figs 3-8, matching EXTENDED DATA.docx --
#    site_phh2o_0_5 isn't discussed in the manuscript text so it's left out.

# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
dir.create(file.path(project_root, "data", "pipeline_outputs", "EXPLORATORY_Joint_EnvMod"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(project_root, "data", "pipeline_outputs", "EXPLORATORY_Joint_EnvMod"))
cleaning_output_dir <- file.path(project_root, "data", "pipeline_outputs", "03_Individual_cleaning")
extended_data_dir <- file.path(project_root, "data", "pipeline_outputs", "07_Extended_Data")
dir.create(extended_data_dir, recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(lme4)
library(lmerTest)
library(survival)
library(ggplot2)
library(patchwork)

fit_or_load <- function(path, fit_expr) {
  if (file.exists(path)) readRDS(path)
  else { m <- fit_expr; saveRDS(m, path); m }
}

################################################################################
######### THEMES -- copied verbatim from 05_Main_Models_And_Figures.R
################################################################################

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
myco_colors <- c("AM" = "dodgerblue", "EcM" = "goldenrod")
compact_theme <- theme(
  axis.title = element_text(size = 10), axis.text = element_text(size = 9),
  legend.title = element_text(size = 9), legend.text = element_text(size = 8),
  plot.margin = margin(5.5, 8, 14, 5.5)
)
## ---- presentation variant: same dense multi-panel layout, but not shrunk --
## down to manuscript-print sizes -- legible on a projected slide.
compact_theme_presentation <- theme(
  axis.title = element_text(size = 16), axis.text = element_text(size = 14),
  legend.title = element_text(size = 18), legend.text = element_text(size = 16),
  plot.margin = margin(5.5, 10, 16, 8)
)
title_theme <- theme(plot.title = element_text(hjust = 0.5, face = "bold"))

all_tree_env <- read.csv(file.path(cleaning_output_dir, "all_tree_env_FINAL.csv"))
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
    consperc_equiv = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (conspNCI.10 / NCI.10) * 100),
    hetperc_equiv  = ifelse(NCI.10 == 0 | is.na(NCI.10), NA_real_, (cmhsNCI.10 / NCI.10) * 100)
  )

################################################################################
######### SHARED CONTRAST-EXTRACTION MACHINERY #################################
################################################################################

find_term <- function(nm, must_have, must_not_have = character(0), ncolon) {
  ok <- rep(TRUE, length(nm))
  for (s in must_have) ok <- ok & grepl(s, nm, fixed = TRUE)
  for (s in must_not_have) ok <- ok & !grepl(s, nm, fixed = TRUE)
  ok <- ok & (lengths(regmatches(nm, gregexpr(":", nm))) == ncolon)
  out <- nm[ok]
  if (length(out) != 1) stop(paste0("find_term: expected 1 match, got ", length(out), " for must_have=", paste(must_have, collapse=","), " ncolon=", ncolon, " -> ", paste(out, collapse="; ")))
  out
}

build_contrast_curve <- function(b, V, terms, consp_w, cmhs_w, scale_consp, scale_cmhs, guild, x_scaled_grid, x_raw_grid) {
  base_w <- list(); rate_w <- list()
  if (consp_w != 0) {
    base_w[[terms$consp_main]] <- consp_w * scale_consp
    rate_w[[terms$consp_env]]  <- consp_w * scale_consp
    if (guild == "EcM") {
      base_w[[terms$consp_int]] <- (if (!is.null(base_w[[terms$consp_int]])) base_w[[terms$consp_int]] else 0) + consp_w * scale_consp
      rate_w[[terms$consp_myco_env]] <- (if (!is.null(rate_w[[terms$consp_myco_env]])) rate_w[[terms$consp_myco_env]] else 0) + consp_w * scale_consp
    }
  }
  if (cmhs_w != 0) {
    base_w[[terms$cmhs_main]] <- (if (!is.null(base_w[[terms$cmhs_main]])) base_w[[terms$cmhs_main]] else 0) + cmhs_w * scale_cmhs
    rate_w[[terms$cmhs_env]]  <- (if (!is.null(rate_w[[terms$cmhs_env]])) rate_w[[terms$cmhs_env]] else 0) + cmhs_w * scale_cmhs
    if (guild == "EcM") {
      base_w[[terms$cmhs_int]] <- (if (!is.null(base_w[[terms$cmhs_int]])) base_w[[terms$cmhs_int]] else 0) + cmhs_w * scale_cmhs
      rate_w[[terms$cmhs_myco_env]] <- (if (!is.null(rate_w[[terms$cmhs_myco_env]])) rate_w[[terms$cmhs_myco_env]] else 0) + cmhs_w * scale_cmhs
    }
  }
  nm <- names(b)
  base_vec <- setNames(numeric(length(b)), nm)
  for (term in names(base_w)) base_vec[term] <- base_vec[term] + base_w[[term]]
  rate_vec <- setNames(numeric(length(b)), nm)
  for (term in names(rate_w)) rate_vec[term] <- rate_vec[term] + rate_w[[term]]

  out <- vector("list", length(x_scaled_grid))
  for (i in seq_along(x_scaled_grid)) {
    combo <- base_vec + x_scaled_grid[i] * rate_vec
    est <- sum(combo * b); se <- sqrt(as.numeric(t(combo) %*% V %*% combo))
    out[[i]] <- data.frame(env_raw = x_raw_grid[i], myco = guild, estimate = est, lwr = est - 1.96*se, upr = est + 1.96*se)
  }
  do.call(rbind, out)
}

run_contrast_matrix <- function(model, is_clogit, env_var, scale_consp, scale_cmhs, consp_main, cmhs_main) {
  b <- if (is_clogit) coef(model) else fixef(model)
  if (is_clogit) b[is.na(b)] <- 0
  V <- as.matrix(vcov(model)); nm <- names(b)
  myco_tag <- if (is_clogit) "focal_mycoEcM" else "mycoEcM"
  terms <- list(
    consp_main = consp_main, cmhs_main = cmhs_main,
    consp_int = find_term(nm, c(consp_main, myco_tag), c(env_var), ncolon = 1),
    cmhs_int  = find_term(nm, c(cmhs_main, myco_tag), c(env_var), ncolon = 1),
    consp_env = find_term(nm, c(consp_main, env_var), c(myco_tag), ncolon = 1),
    cmhs_env  = find_term(nm, c(cmhs_main, env_var), c(myco_tag), ncolon = 1),
    consp_myco_env = find_term(nm, c(consp_main, myco_tag, env_var), character(0), ncolon = 2),
    cmhs_myco_env  = find_term(nm, c(cmhs_main, myco_tag, env_var), character(0), ncolon = 2)
  )
  list(b = b, V = V, terms = terms)
}

## ---- contrast definitions, renamed to match the main text's joint-contrast
## figure for symmetry: HC-HH (Mycorrhizal effect), CC-HH (Combined effect),
## CC-HC (Species effect).
contrast_defs <- list(
  "HC-HH" = list(consp_w = 0, cmhs_w = 1),
  "CC-HH" = list(consp_w = 1, cmhs_w = 0),
  "CC-HC" = list(consp_w = 1, cmhs_w = -1)
)
contrast_effect_names <- c(
  "HC-HH" = "Mycorrhizal effect",
  "CC-HH" = "Combined effect",
  "CC-HC" = "Species effect"
)

make_contrast_panel <- function(df, x_lab, code) {
  y_lab <- paste0(contrast_effect_names[[code]], "\n(", code, ")")
  ggplot(df, aes(x = env_raw, y = estimate, colour = myco, fill = myco)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 1.1) +
    scale_colour_manual(values = myco_colors, name = "Mycorrhizal type") +
    scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
    labs(x = x_lab, y = y_lab) + presentation_theme
}

################################################################################
######### PER-VARIABLE FIGURE BUILDER ##########################################
################################################################################
# use_env_covariates: TRUE for the 5 "primary" variables (their growth/survival
# models include scale(env_pH)+scale(env_elevation)+scale(env_slope)), FALSE
# for the simpler "additional" variables (same formulas as 06_Supplementary_Models_And_Figures.R).

build_envmod_panels <- function(vname, x_lab, exclude_sites = character(0), use_env_covariates = TRUE) {
  cat("### Building Extended Data panel for:", vname, "\n")

  g_data <- all_tree_env %>%
    mutate(
      myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
      myco = factor(myco, levels = c("AM", "EcM")),
      site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
      log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
    ) %>%
    filter(
      myco %in% c("AM", "EcM"), alive1 == 1, alive2 == 1, !is.na(rgr), rgr >= 0,
      !is.na(consppercnci.10), !is.na(nci.conmycdiffspp.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
      !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope), !is.na(.data[[vname]]),
      !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade),
      !(tolower(as.character(site)) %in% tolower(exclude_sites))
    )
  s_data <- all_tree_env %>%
    mutate(
      myco = case_when(myco == "AM" ~ "AM", myco == "ECM" ~ "EcM", TRUE ~ NA_character_),
      myco = factor(myco, levels = c("AM", "EcM")),
      site = factor(site), spp = factor(spp), latin = factor(latin), major_clade = factor(major_clade),
      surv = ifelse(mort == 1, 0, 1), log_dbh1 = log(dbh1), log_NCI10 = log1p(NCI.10)
    ) %>%
    filter(
      myco %in% c("AM", "EcM"), alive1 == 1, !is.na(surv),
      !is.na(consppercnci.10), !is.na(nci.conmycdiffspp.10), !is.na(NCI.10), !is.na(dbh1), dbh1 > 0,
      !is.na(env_pH), !is.na(env_elevation), !is.na(env_slope), !is.na(.data[[vname]]),
      !is.na(site), !is.na(spp), !is.na(latin), !is.na(major_clade),
      !(tolower(as.character(site)) %in% tolower(exclude_sites))
    )

  covar_terms <- if (use_env_covariates) "scale(env_pH) + scale(env_elevation) + scale(env_slope) + " else ""

  form_g <- as.formula(paste0(
    "rgr ~ scale(consppercnci.10) * myco * scale(", vname, ") + scale(nci.conmycdiffspp.10) * myco * scale(", vname, ") + ",
    "scale(log_NCI10) + scale(log_dbh1) + major_clade + ", covar_terms, "(1 | site) + (1 | latin)"
  ))
  m_g <- fit_or_load(paste0("m_rgr_jointenvmod_", vname, ".rds"), lmer(form_g, data = g_data, REML = TRUE))

  form_s <- as.formula(paste0(
    "surv ~ scale(consppercnci.10) * myco * scale(", vname, ") + scale(nci.conmycdiffspp.10) * myco * scale(", vname, ") + ",
    "scale(log_NCI10) + scale(log_dbh1) + major_clade + ", covar_terms, "(1 | site) + (1 | latin)"
  ))
  m_s <- fit_or_load(paste0("m_surv_jointenvmod_", vname, ".rds"),
                      glmer(form_s, data = s_data, family = binomial(), control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))))

  r_data <- rec_dat_pct %>% filter(!is.na(consperc_equiv), !is.na(hetperc_equiv), !is.na(.data[[vname]]))
  if (length(exclude_sites) > 0) r_data <- r_data %>% filter(!(tolower(as.character(site)) %in% tolower(exclude_sites)))
  form_r <- as.formula(paste0(
    "used ~ l_source + consperc_equiv * focal_myco * ", vname, " + hetperc_equiv * focal_myco * ", vname, " + strata(match_id)"
  ))
  m_r <- fit_or_load(paste0("m_rec_jointenvmod_", vname, ".rds"), clogit(form_r, data = r_data, method = "efron"))

  sd_consp_g <- sd(g_data$consppercnci.10, na.rm = TRUE); sd_cmhs_g <- sd(g_data$nci.conmycdiffspp.10, na.rm = TRUE)
  sd_consp_s <- sd(s_data$consppercnci.10, na.rm = TRUE); sd_cmhs_s <- sd(s_data$nci.conmycdiffspp.10, na.rm = TRUE)

  fit_g <- run_contrast_matrix(m_g, FALSE, vname, 1/sd_consp_g, 1/sd_cmhs_g, "scale(consppercnci.10)", "scale(nci.conmycdiffspp.10)")
  fit_s <- run_contrast_matrix(m_s, FALSE, vname, 1/sd_consp_s, 1/sd_cmhs_s, "scale(consppercnci.10)", "scale(nci.conmycdiffspp.10)")
  fit_r <- run_contrast_matrix(m_r, TRUE, vname, 1, 1, "consperc_equiv", "hetperc_equiv")

  env_mean_g <- mean(g_data[[vname]], na.rm = TRUE); env_sd_g <- sd(g_data[[vname]], na.rm = TRUE)
  x_raw_g <- seq(quantile(g_data[[vname]], 0.02, na.rm = TRUE), quantile(g_data[[vname]], 0.98, na.rm = TRUE), length.out = 40)
  x_scaled_g <- (x_raw_g - env_mean_g) / env_sd_g

  env_mean_s <- mean(s_data[[vname]], na.rm = TRUE); env_sd_s <- sd(s_data[[vname]], na.rm = TRUE)
  x_raw_s <- seq(quantile(s_data[[vname]], 0.02, na.rm = TRUE), quantile(s_data[[vname]], 0.98, na.rm = TRUE), length.out = 40)
  x_scaled_s <- (x_raw_s - env_mean_s) / env_sd_s

  x_raw_r <- seq(quantile(r_data[[vname]], 0.02, na.rm = TRUE), quantile(r_data[[vname]], 0.98, na.rm = TRUE), length.out = 40)
  x_scaled_r <- x_raw_r

  panels <- list()
  for (code in names(contrast_defs)) {
    cd <- contrast_defs[[code]]
    curve_g <- rbind(
      build_contrast_curve(fit_g$b, fit_g$V, fit_g$terms, cd$consp_w, cd$cmhs_w, 1/sd_consp_g, 1/sd_cmhs_g, "AM", x_scaled_g, x_raw_g),
      build_contrast_curve(fit_g$b, fit_g$V, fit_g$terms, cd$consp_w, cd$cmhs_w, 1/sd_consp_g, 1/sd_cmhs_g, "EcM", x_scaled_g, x_raw_g)
    )
    curve_s <- rbind(
      build_contrast_curve(fit_s$b, fit_s$V, fit_s$terms, cd$consp_w, cd$cmhs_w, 1/sd_consp_s, 1/sd_cmhs_s, "AM", x_scaled_s, x_raw_s),
      build_contrast_curve(fit_s$b, fit_s$V, fit_s$terms, cd$consp_w, cd$cmhs_w, 1/sd_consp_s, 1/sd_cmhs_s, "EcM", x_scaled_s, x_raw_s)
    )
    curve_r <- rbind(
      build_contrast_curve(fit_r$b, fit_r$V, fit_r$terms, cd$consp_w, cd$cmhs_w, 1, 1, "AM", x_scaled_r, x_raw_r),
      build_contrast_curve(fit_r$b, fit_r$V, fit_r$terms, cd$consp_w, cd$cmhs_w, 1, 1, "EcM", x_scaled_r, x_raw_r)
    )
    panels[[paste0(code, "_g")]] <- make_contrast_panel(curve_g, x_lab, code)
    panels[[paste0(code, "_s")]] <- make_contrast_panel(curve_s, x_lab, code)
    panels[[paste0(code, "_r")]] <- make_contrast_panel(curve_r, x_lab, code)
  }
  panels
}

## ---- standalone single-variable figure (used for the 11 individual files) --
build_envmod_fig <- function(vname, x_lab, exclude_sites = character(0), use_env_covariates = TRUE, presentation = FALSE) {
  panels <- build_envmod_panels(vname, x_lab, exclude_sites, use_env_covariates)

  row_HCHH <- (panels[["HC-HH_g"]] + ggtitle("Growth") + title_theme) +
    (panels[["HC-HH_s"]] + ggtitle("Survival") + title_theme) +
    (panels[["HC-HH_r"]] + ggtitle("Recruitment") + title_theme) +
    plot_layout(ncol = 3)
  row_CCHH <- panels[["CC-HH_g"]] + panels[["CC-HH_s"]] + panels[["CC-HH_r"]] + plot_layout(ncol = 3)
  row_CCHC <- panels[["CC-HC_g"]] + panels[["CC-HC_s"]] + panels[["CC-HC_r"]] + plot_layout(ncol = 3)

  theme_to_apply <- if (presentation) compact_theme_presentation else compact_theme
  fig <- row_HCHH / row_CCHH / row_CCHC +
    plot_layout(guides = "collect") &
    theme(legend.position = "top") & theme_to_apply
  fig + plot_annotation(tag_levels = "a")
}

## ---- paired figure (2 variables stacked into one 18-panel figure, matching --
## the manuscript's Fig. 3-8 numbering, e.g. "panels a-i show X; panels j-r
## show Y"). guides get collected ONCE, across all 18 panels, in a single
## wrap_plots() call -- collecting separately per variable and then nesting
## the two already-legended blocks together is what gives two stacked
## "Mycorrhizal type" legends instead of one, so I avoid that here.
make_title_row <- function(text) {
  ggplot() + theme_void() +
    labs(title = text) +
    theme(plot.title = element_text(size = 22, face = "bold", hjust = 0.5))
}

build_paired_envmod_fig <- function(spec1, spec2, presentation = FALSE) {
  p1 <- build_envmod_panels(spec1$vname, spec1$x_lab,
                             exclude_sites = if (!is.null(spec1$exclude_sites)) spec1$exclude_sites else character(0),
                             use_env_covariates = spec1$use_env_covariates)
  p2 <- build_envmod_panels(spec2$vname, spec2$x_lab,
                             exclude_sites = if (!is.null(spec2$exclude_sites)) spec2$exclude_sites else character(0),
                             use_env_covariates = spec2$use_env_covariates)

  tags18 <- letters[1:18]
  codes_order <- c("HC-HH_g", "HC-HH_s", "HC-HH_r", "CC-HH_g", "CC-HH_s", "CC-HH_r", "CC-HC_g", "CC-HC_s", "CC-HC_r")
  col_titles <- c("Growth", "Survival", "Recruitment")

  plot_list <- list(T = make_title_row(spec1$title))
  letter_i <- 1
  area_codes <- LETTERS[1:18]
  for (i in seq_along(codes_order)) {
    pl <- p1[[codes_order[i]]] + labs(tag = tags18[letter_i])
    if (i <= 3) pl <- pl + ggtitle(col_titles[i]) + title_theme
    plot_list[[area_codes[letter_i]]] <- pl
    letter_i <- letter_i + 1
  }
  plot_list[["U"]] <- make_title_row(spec2$title)
  for (i in seq_along(codes_order)) {
    pl <- p2[[codes_order[i]]] + labs(tag = tags18[letter_i])
    plot_list[[area_codes[letter_i]]] <- pl
    letter_i <- letter_i + 1
  }

  design <- "
TTT
ABC
DEF
GHI
UUU
JKL
MNO
PQR
"

  theme_to_apply <- if (presentation) compact_theme_presentation else compact_theme
  wrap_plots(plot_list, design = design, guides = "collect", heights = c(0.12, 1, 1, 1, 0.12, 1, 1, 1)) &
    theme(legend.position = "top", plot.tag = element_text(face = "bold", size = 14)) & theme_to_apply
}

################################################################################
######### THE 11 VARIABLES IN EXTENDED DATA FIGS 3-8 ###########################
################################################################################

envmod_specs <- list(
  list(vname = "env_N_min_total", x_lab = "Net N mineralization (mg N/kg)",      title = "Net N mineralization",  file_tag = "NetNMineralization", use_env_covariates = TRUE),
  list(vname = "env_P",           x_lab = "Bray-extractable soil P (mg/kg)",     title = "Phosphorus",            file_tag = "Phosphorus",         use_env_covariates = TRUE),
  list(vname = "env_NH4",         x_lab = "Soil ammonium (NH4, mg N/kg)",        title = "Ammonium",              file_tag = "Ammonium",            use_env_covariates = FALSE),
  list(vname = "env_TIN",         x_lab = "Total inorganic nitrogen (TIN, mg N/kg)", title = "Total inorganic N",  file_tag = "TIN",                 use_env_covariates = FALSE),
  list(vname = "env_ECEC",        x_lab = "ECEC (cmol/kg)",                     title = "ECEC",                    file_tag = "ECEC",                 use_env_covariates = FALSE),
  list(vname = "env_pH",          x_lab = "Soil pH", title = "Soil pH (within-site)", file_tag = "SoilpH", use_env_covariates = FALSE, exclude_sites = "hf"),
  list(vname = "site_aet",        x_lab = "AET (mm/yr)",                         title = "AET",                    file_tag = "AET",                 use_env_covariates = TRUE),
  list(vname = "site_mean_N_0_30",x_lab = "Total soil N (g/kg)",                 title = "Total soil N",           file_tag = "TotalSoilN",           use_env_covariates = TRUE),
  list(vname = "env_NO3",         x_lab = "Soil nitrate (NO3-N, mg N/kg)",       title = "Soil nitrate",           file_tag = "NO3",                  use_env_covariates = FALSE),
  list(vname = "env_NO3_min",     x_lab = "Net nitrate mineralization (mg N/kg)",title = "Net nitrate mineralization", file_tag = "NO3Mineralization", use_env_covariates = FALSE),
  list(vname = "site_CN_0_30",    x_lab = "Soil C:N ratio (0-30cm)",             title = "Soil C:N ratio",          file_tag = "CNratio",             use_env_covariates = TRUE)
)

for (spec in envmod_specs) {
  exclude_sites <- if (!is.null(spec$exclude_sites)) spec$exclude_sites else character(0)

  fig <- build_envmod_fig(spec$vname, spec$x_lab, exclude_sites = exclude_sites, use_env_covariates = spec$use_env_covariates)
  fig <- fig + plot_annotation(title = spec$title, theme = theme(plot.title = element_text(size = 22, face = "bold", hjust = 0.5)))
  pdf_path <- file.path(extended_data_dir, paste0("Fig_ExtendedData_JointContrasts_", spec$file_tag, ".pdf"))
  png_path <- file.path(extended_data_dir, paste0("Fig_ExtendedData_JointContrasts_", spec$file_tag, ".png"))
  ggsave(pdf_path, fig, width = 270/25.4, height = 260/25.4, units = "in")
  ggsave(png_path, fig, width = 270/25.4, height = 260/25.4, units = "in", dpi = 600)
  cat("Saved", basename(pdf_path), "/", basename(png_path), "\n")

  fig_p <- build_envmod_fig(spec$vname, spec$x_lab, exclude_sites = exclude_sites, use_env_covariates = spec$use_env_covariates, presentation = TRUE)
  fig_p <- fig_p + plot_annotation(title = spec$title, theme = theme(plot.title = element_text(size = 28, face = "bold", hjust = 0.5)))
  pdf_path_p <- file.path(extended_data_dir, paste0("Fig_ExtendedData_JointContrasts_", spec$file_tag, "_presentation.pdf"))
  png_path_p <- file.path(extended_data_dir, paste0("Fig_ExtendedData_JointContrasts_", spec$file_tag, "_presentation.png"))
  ggsave(pdf_path_p, fig_p, width = 340/25.4, height = 330/25.4, units = "in")
  ggsave(png_path_p, fig_p, width = 340/25.4, height = 330/25.4, units = "in", dpi = 600)
  cat("Saved", basename(pdf_path_p), "/", basename(png_path_p), "\n")
}

cat("\nDone: 11 Extended Data panels saved to 07_Extended_Data/, contrast labels matching\n")
cat("the main text (Mycorrhizal effect/Combined effect/Species effect) and legend\n")
cat("retitled 'Mycorrhizal type'.\n")

################################################################################
######### PAIRED FIGURES: Fig. 3-7 as actually numbered in the manuscript #####
######### (two variables combined into one 18-panel figure, a-i / j-r) #######
################################################################################
# Fig. 8 (C:N ratio) is NOT paired -- the manuscript text describes it alone,
# so the single-variable file saved above (CNratio) already is Fig. 8.

specs_by_vname <- setNames(envmod_specs, sapply(envmod_specs, function(s) s$vname))

paired_specs <- list(
  list(file_tag = "LocalScale",          v1 = "env_N_min_total", v2 = "env_P"),
  list(file_tag = "AmmoniumTIN",         v1 = "env_NH4",         v2 = "env_TIN"),
  list(file_tag = "ECECpH",              v1 = "env_ECEC",        v2 = "env_pH"),
  list(file_tag = "SiteScale",           v1 = "site_aet",        v2 = "site_mean_N_0_30"),
  list(file_tag = "NitrateNitrification",v1 = "env_NO3",         v2 = "env_NO3_min")
)

for (pair in paired_specs) {
  cat("\n### Building paired Extended Data figure:", pair$file_tag, "\n")
  spec1 <- specs_by_vname[[pair$v1]]
  spec2 <- specs_by_vname[[pair$v2]]

  fig <- build_paired_envmod_fig(spec1, spec2)
  pdf_path <- file.path(extended_data_dir, paste0("Fig_ExtendedData_JointContrasts_", pair$file_tag, ".pdf"))
  png_path <- file.path(extended_data_dir, paste0("Fig_ExtendedData_JointContrasts_", pair$file_tag, ".png"))
  ggsave(pdf_path, fig, width = 270/25.4, height = 540/25.4, units = "in", limitsize = FALSE)
  ggsave(png_path, fig, width = 270/25.4, height = 540/25.4, units = "in", dpi = 600, limitsize = FALSE)
  cat("Saved", basename(pdf_path), "/", basename(png_path), "\n")

  fig_p <- build_paired_envmod_fig(spec1, spec2, presentation = TRUE)
  pdf_path_p <- file.path(extended_data_dir, paste0("Fig_ExtendedData_JointContrasts_", pair$file_tag, "_presentation.pdf"))
  png_path_p <- file.path(extended_data_dir, paste0("Fig_ExtendedData_JointContrasts_", pair$file_tag, "_presentation.png"))
  ggsave(pdf_path_p, fig_p, width = 340/25.4, height = 680/25.4, units = "in", limitsize = FALSE)
  ggsave(png_path_p, fig_p, width = 340/25.4, height = 680/25.4, units = "in", dpi = 600, limitsize = FALSE)
  cat("Saved", basename(pdf_path_p), "/", basename(png_path_p), "\n")
}

cat("\nDone: 5 paired Extended Data figures (Figs. 3-7) saved to 07_Extended_Data/.\n")
cat("Fig. 8 (C:N ratio) is the standalone CNratio file saved above.\n")

################################################################################
######### EXTENDED DATA FIG 9: ABSOLUTE PREDICTIONS WITH RAW DATA ##############
################################################################################
# growth/survival/recruitment, each as predicted + raw data points, on the
# absolute (non-centered) scale -- this is what's different from the main
# text's Fig. 2, which shows the same 3 models but as a contrast relative to
# the median. built straight from the points/prediction-line CSVs that
# 05_Main_Models_And_Figures.R already writes out, so there's no
# refitting here.

main_models_dir <- file.path(project_root, "data", "pipeline_outputs", "04_Main_models_and_figures")

growth_points <- read.csv(file.path(main_models_dir, "Data_Growth_WithData_Points_MAIN_v1.csv"))
growth_line   <- read.csv(file.path(main_models_dir, "Data_Growth_WithData_PredictionLine_MAIN_v1.csv"))
surv_points   <- read.csv(file.path(main_models_dir, "Data_Survival_WithData_Points_MAIN_v1.csv"))
surv_line     <- read.csv(file.path(main_models_dir, "Data_Survival_WithData_PredictionLine_MAIN_v1.csv"))
rec_points    <- read.csv(file.path(main_models_dir, "Data_Recruitment_WithData_Points_MAIN_v1.csv"))
rec_line      <- read.csv(file.path(main_models_dir, "Data_Recruitment_WithData_PredictionLine_MAIN_v1.csv"))

p2_het <- ggplot() +
  geom_point(data = growth_points %>% filter(model == "heterospecific"), aes(x = pct, y = rgr, color = myco), alpha = 0.05, size = 0.35) +
  geom_ribbon(data = growth_line %>% filter(model == "heterospecific"), aes(x = pct, ymin = asymp.LCL, ymax = asymp.UCL, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = growth_line %>% filter(model == "heterospecific"), aes(x = pct, y = emmean, color = myco), linewidth = 2) +
  coord_cartesian(ylim = c(0, 0.06)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Heterospecific Conmycorrhizal NCI (10 m)", y = expression("Relative growth rate (" * yr^{-1} * ")"),
       color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

p2_all <- ggplot() +
  geom_point(data = growth_points %>% filter(model == "overall"), aes(x = pct, y = rgr, color = myco), alpha = 0.05, size = 0.35) +
  geom_ribbon(data = growth_line %>% filter(model == "overall"), aes(x = pct, ymin = asymp.LCL, ymax = asymp.UCL, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = growth_line %>% filter(model == "overall"), aes(x = pct, y = emmean, color = myco), linewidth = 2) +
  coord_cartesian(ylim = c(0, 0.06)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conmycorrhizal NCI (10 m)", y = expression("Relative growth rate (" * yr^{-1} * ")"),
       color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

p2_consp <- ggplot() +
  geom_point(data = growth_points %>% filter(model == "conspecific"), aes(x = pct, y = rgr, color = myco), alpha = 0.05, size = 0.35) +
  geom_ribbon(data = growth_line %>% filter(model == "conspecific"), aes(x = pct, ymin = asymp.LCL, ymax = asymp.UCL, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = growth_line %>% filter(model == "conspecific"), aes(x = pct, y = emmean, color = myco), linewidth = 2) +
  coord_cartesian(ylim = c(0, 0.06)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conspecific NCI (10 m)", y = expression("Relative growth rate (" * yr^{-1} * ")"),
       color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

s2_het <- ggplot() +
  geom_jitter(data = surv_points %>% filter(model == "heterospecific"), aes(x = pct, y = surv, color = myco), width = 0, height = 0.035, alpha = 0.05, size = 0.35) +
  geom_ribbon(data = surv_line %>% filter(model == "heterospecific"), aes(x = pct, ymin = asymp.LCL, ymax = asymp.UCL, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = surv_line %>% filter(model == "heterospecific"), aes(x = pct, y = prob, color = myco), linewidth = 2) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Heterospecific Conmycorrhizal NCI (10 m)", y = "Survival probability", color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

s2_all <- ggplot() +
  geom_jitter(data = surv_points %>% filter(model == "overall"), aes(x = pct, y = surv, color = myco), width = 0, height = 0.035, alpha = 0.05, size = 0.35) +
  geom_ribbon(data = surv_line %>% filter(model == "overall"), aes(x = pct, ymin = asymp.LCL, ymax = asymp.UCL, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = surv_line %>% filter(model == "overall"), aes(x = pct, y = prob, color = myco), linewidth = 2) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conmycorrhizal NCI (10 m)", y = "Survival probability", color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

s2_consp <- ggplot() +
  geom_jitter(data = surv_points %>% filter(model == "conspecific"), aes(x = pct, y = surv, color = myco), width = 0, height = 0.035, alpha = 0.05, size = 0.35) +
  geom_ribbon(data = surv_line %>% filter(model == "conspecific"), aes(x = pct, ymin = asymp.LCL, ymax = asymp.UCL, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = surv_line %>% filter(model == "conspecific"), aes(x = pct, y = prob, color = myco), linewidth = 2) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conspecific NCI (10 m)", y = "Survival probability", color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

r2_het <- ggplot() +
  geom_jitter(data = rec_points %>% filter(model == "heterospecific"), aes(x = pct, y = used, color = myco), width = 0, height = 0.035, alpha = 0.05, size = 0.35) +
  geom_ribbon(data = rec_line %>% filter(model == "heterospecific"), aes(x = pct, ymin = prob_lci, ymax = prob_uci, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = rec_line %>% filter(model == "heterospecific"), aes(x = pct, y = prob, color = myco), linewidth = 2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Heterospecific Conmycorrhizal NCI (10 m)", y = "Relative P(recruit presence)", color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

r2_all <- ggplot() +
  geom_jitter(data = rec_points %>% filter(model == "overall"), aes(x = pct, y = used, color = myco), width = 0, height = 0.035, alpha = 0.05, size = 0.35) +
  geom_ribbon(data = rec_line %>% filter(model == "overall"), aes(x = pct, ymin = prob_lci, ymax = prob_uci, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = rec_line %>% filter(model == "overall"), aes(x = pct, y = prob, color = myco), linewidth = 2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conmycorrhizal NCI (10 m)", y = "Relative P(recruit presence)", color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

r2_consp <- ggplot() +
  geom_jitter(data = rec_points %>% filter(model == "conspecific"), aes(x = pct, y = used, color = myco), width = 0, height = 0.035, alpha = 0.05, size = 0.35) +
  geom_ribbon(data = rec_line %>% filter(model == "conspecific"), aes(x = pct, ymin = prob_lci, ymax = prob_uci, fill = myco), alpha = 0.05, color = NA) +
  geom_line(data = rec_line %>% filter(model == "conspecific"), aes(x = pct, y = prob, color = myco), linewidth = 2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_color_manual(values = myco_colors, name = "Mycorrhizal type") + scale_fill_manual(values = myco_colors, name = "Mycorrhizal type") +
  labs(x = "% Conspecific NCI (10 m)", y = "Relative P(recruit presence)", color = "Mycorrhizal type", fill = "Mycorrhizal type") +
  presentation_theme + theme(legend.position = "top")

row_het_data   <- (p2_het + ggtitle("Growth") + title_theme) +
  (s2_het + ggtitle("Survival") + title_theme) +
  (r2_het + ggtitle("Recruitment") + title_theme) +
  plot_layout(ncol = 3)
row_all_data   <- p2_all   + s2_all   + r2_all   + plot_layout(ncol = 3)
row_consp_data <- p2_consp + s2_consp + r2_consp + plot_layout(ncol = 3)

fig9 <- row_het_data / row_all_data / row_consp_data +
  plot_layout(guides = "collect") &
  theme(legend.position = "top") & compact_theme
fig9 <- fig9 + plot_annotation(tag_levels = "a")

ggsave(file.path(extended_data_dir, "Fig_ExtendedData_9.pdf"), fig9, width = 270/25.4, height = 260/25.4, units = "in")
ggsave(file.path(extended_data_dir, "Fig_ExtendedData_9.png"), fig9, width = 270/25.4, height = 260/25.4, units = "in", dpi = 600)
cat("Saved Fig_ExtendedData_9.png/pdf -- 3 rows (conmyc-het / conmycorrhizal / conspecific) x 3 columns (growth / survival / recruitment)\n")

# presentation version: same panels, same layout, just without compact_theme's
# manuscript-sized shrinking -- legible on a projected slide.
fig9_presentation <- row_het_data / row_all_data / row_consp_data +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")
fig9_presentation <- fig9_presentation + plot_annotation(tag_levels = "a")

ggsave(file.path(extended_data_dir, "Fig_ExtendedData_9_presentation.pdf"), fig9_presentation, width = 480/25.4, height = 400/25.4, units = "in")
ggsave(file.path(extended_data_dir, "Fig_ExtendedData_9_presentation.png"), fig9_presentation, width = 480/25.4, height = 400/25.4, units = "in", dpi = 600)
cat("Saved Fig_ExtendedData_9_presentation.png/pdf\n")
