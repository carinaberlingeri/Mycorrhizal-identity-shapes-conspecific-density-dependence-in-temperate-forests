# Author: Carina Berlingeri
# Purpose: trims edge effects out of each site's tree and recruit data,
# combines all 8 sites into the master adult-tree and recruit files, joins in
# the environmental data, and builds both recruitment approaches (quadrat
# counts, and the used-vs-available design)

# Costum Functions:
# 1) check_site_consistency --> compares an adult pool against its recruit
#    pool (extent, quadrats) before any trimming and saves a map, to catch
#    mismatches early
# 2) exclude_hal_subplots --> drops HAL's lake-adjacent irregular subplots
# 3) exclude_wind_Q --> drops WIND's Q-prefixed quadrats (a plot expansion
#    added between census 1 and 2 with no census-1 baseline)
# 4) exclude_hf_swamp --> drops HF points within the edge buffer of a known
#    swamp point
# 5) trim_to_boundary --> rectangular edge trim of a dataframe to a site's
#    boundary
# 6) compute_site_boundary --> gets a site's min/max x/y extent, optionally
#    after excluding bad quadrats first
# 7) fill_site_env --> fills missing quadrat-level env values with the
#    site-level constant, and tracks which rows got filled vs real
# 8) clean_site_file --> standardizes site/spp/stemID/quadrat/myco formatting
#    across sites before combining them
# 9) assign_quadrat --> figures out which quadrat a given x,y point falls in
# 10) make_available_for_recruit --> generates random "available" background
#     points for the used-vs-available recruitment design
# 11) calc_filter_source --> computes NCI + source-population stats at
#     multiple radii, for the used-vs-available recruitment design

# raw_dir is only for the 2 genuine raw files this script reads
# (envi_sites_pc.csv, env_all_standardized.csv); output_dir is everything
# else -- the per-site files Code_individual wrote (hal.tree.final.csv, etc.)
# and everything THIS script writes in turn (all_tree_env_FINAL.csv,
# all_recruits_env_FINAL.csv, the consistency-check maps).
# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
raw_dir    <- file.path(project_root, "data", "raw")
output_dir <- file.path(project_root, "data", "pipeline_outputs", "03_Individual_cleaning")
env_dir    <- file.path(project_root, "data", "pipeline_outputs", "02_Within_Site_Environmental")
code_individual_dir <- file.path(project_root, "data", "pipeline_outputs", "01_Code_individual")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

# NCI functional form for the used-available design's calc_filter_source():
# dbh^nci_alpha / distance^nci_beta, same 2/2 as the main analysis
# (02_NCI_Calculation.R). Change both here and there to 1/1 and rerun
# both scripts to reproduce the alpha=1/beta=1 sensitivity check in
# 07_Sensitivity_Analyses.R.
nci_alpha <- 2
nci_beta  <- 2

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)

################################################################################
############################# IMPORTANT NOTES ##################################
################################################################################

# this pipeline spits out a few different kinds of files, so here's what
# each one actually is:
#
# 1) site.all.final.csv (e.g. scbi.all.final.csv)
#    the full cleaned demographic file for a site -- every stem, trees and
#    shrubs, recruits, dead stems, dates, alive1/alive2, mort, rec, rgr.
#    good for checking demographics and building recruit pools.
#
# 2) site.tree.final.csv (e.g. scbi.tree.final.csv)
#    my main adult-tree NCI file per site -- trees alive at census 1, plus
#    NCI.5/10/15/20, the clade-based NCI variants, conmycorrhizal NCI, and
#    the local recruit neighborhood variables. this is what I use below to
#    build all_tree_env.csv.
#
# 3) site.tree.recruit_pool.csv
#    recruit individuals, trees with rec == 1. I use these below for:
#       A) adult-focal recruit neighborhood counts -- already calculated in
#          site.tree.final.csv as recruit_total.10, recruit_AM.10,
#          recruit_ECM.10, recruit_consp.10, recruit_cmhs.10
#       B) the classic grid/quadrat recruitment counts
#       C) auxiliary recruit-level summaries/checks
#
# 4) site.tree.nci.5/10/15/20.csv
#    intermediate NCI files from the NCI pipeline -- I don't use them here
#    since site.tree.final.csv already has them merged in.
#
# 5) site.woody.final.csv (e.g. scbi.woody.final.csv)
#    trees + shrubs. useful for supplemental/woody analyses, not the main
#    adult-tree analysis below.

################################################################################
############################# LOADING DATA #####################################
################################################################################

# main adult-tree NCI files
hal_tree  <- read.csv(file.path(code_individual_dir, "hal.tree.final.csv"))
hf_tree   <- read.csv(file.path(code_individual_dir, "hf.tree.final.csv"))
serc_tree <- read.csv(file.path(code_individual_dir, "serc.tree.final.csv"))
scbi_tree <- read.csv(file.path(code_individual_dir, "scbi.tree.final.csv"))
wind_tree <- read.csv(file.path(code_individual_dir, "wind.tree.final.csv"))
ldw_tree  <- read.csv(file.path(code_individual_dir, "ldw.tree.final.csv"))
ty_tree   <- read.csv(file.path(code_individual_dir, "ty.tree.final.csv"))
wab_tree  <- read.csv(file.path(code_individual_dir, "wab.tree.final.csv"))

# woody files are not used in the main master sheet, but I load them so they are handy
hal_woody  <- read.csv(file.path(code_individual_dir, "hal.woody.final.csv"))
hf_woody   <- read.csv(file.path(code_individual_dir, "hf.woody.final.csv"))
serc_woody <- read.csv(file.path(code_individual_dir, "serc.woody.final.csv"))
scbi_woody <- read.csv(file.path(code_individual_dir, "scbi.woody.final.csv"))
wind_woody <- read.csv(file.path(code_individual_dir, "wind.woody.final.csv"))
ldw_woody  <- read.csv(file.path(code_individual_dir, "ldw.woody.final.csv"))
ty_woody   <- read.csv(file.path(code_individual_dir, "ty.woody.final.csv"))
wab_woody  <- read.csv(file.path(code_individual_dir, "wab.woody.final.csv"))

# recruit pool files from the NCI pipeline
hal_recruits  <- read.csv(file.path(code_individual_dir, "hal.tree.recruit_pool.csv"))
hf_recruits   <- read.csv(file.path(code_individual_dir, "hf.tree.recruit_pool.csv"))
serc_recruits <- read.csv(file.path(code_individual_dir, "serc.tree.recruit_pool.csv"))
scbi_recruits <- read.csv(file.path(code_individual_dir, "scbi.tree.recruit_pool.csv"))
wind_recruits <- read.csv(file.path(code_individual_dir, "wind.tree.recruit_pool.csv"))
ldw_recruits  <- read.csv(file.path(code_individual_dir, "ldw.tree.recruit_pool.csv"))
ty_recruits   <- read.csv(file.path(code_individual_dir, "ty.tree.recruit_pool.csv"))
wab_recruits  <- read.csv(file.path(code_individual_dir, "wab.tree.recruit_pool.csv"))

# HF swamp points from the NCI pipeline
hf.swamp <- read.csv(file.path(code_individual_dir, "hf_swamp_points.csv"))

# site-level environmental PCs / climate / soil
# This should already be made from site-level environmental PCA script.
envi_sites <- read.csv(file.path(raw_dir, "envi_sites_pc.csv"))

# within-site environmental data made from the environmental pipeline
envi_within <- read.csv(file.path(env_dir, "env_all_standardized.csv"))

################################################################################
###################### SITE / CENSUS CONSISTENCY CHECK ##########################
################################################################################
# for every site, before any edge trimming: map the adult pool against the
# recruit pool, compare their extent and quadrats, flag any real mismatch.
# keeping this as a standing check, not a one-off -- it's exactly what caught
# WIND's plot-expansion problem: a block of "Q"-prefixed quadrats added to
# the census between year 1 and 2 inflated the recruit pool's own extent by
# ~19m relative to the tree pool, which is why trimming each pool from its
# own min/max missed it. checking every site now so the same kind of issue
# shows up right away instead of as a confusing recruit-count anomaly later.

check_site_consistency <- function(adults, recruits, site_name, edge_buffer = 20) {
  adults   <- adults[!is.na(adults$x)   & !is.na(adults$y), ]
  recruits <- recruits[!is.na(recruits$x) & !is.na(recruits$y), ]

  adult_x <- range(adults$x); adult_y <- range(adults$y)
  rec_x   <- range(recruits$x); rec_y  <- range(recruits$y)
  area_adult <- (adult_x[2]-adult_x[1]) * (adult_y[2]-adult_y[1]) / 10000
  area_rec   <- (rec_x[2]-rec_x[1]) * (rec_y[2]-rec_y[1]) / 10000

  quads_only_in_recruits <- setdiff(unique(recruits$quadrat), unique(adults$quadrat))
  n_recruits_flagged <- sum(recruits$quadrat %in% quads_only_in_recruits)

  y_gap <- (rec_y[2] - edge_buffer) - (adult_y[2] - edge_buffer)
  x_gap <- (rec_x[2] - edge_buffer) - (adult_x[2] - edge_buffer)

  cat(sprintf("=== %s ===\n", site_name))
  cat(sprintf("Adults:   n=%d, area=%.1f ha, n_quadrats=%d\n", nrow(adults), area_adult, n_distinct(adults$quadrat)))
  cat(sprintf("Recruits: n=%d, area=%.1f ha, n_quadrats=%d\n", nrow(recruits), area_rec, n_distinct(recruits$quadrat)))
  cat(sprintf("Recruit-pool trim boundary vs adult-pool trim boundary: x gap=%.1fm, y gap=%.1fm\n", x_gap, y_gap))
  cat(sprintf("Quadrats present in recruits but not adults: %d (containing %d recruits)\n",
              length(quads_only_in_recruits), n_recruits_flagged))
  if (length(quads_only_in_recruits) > 0) cat("  -> ", paste(head(quads_only_in_recruits, 10), collapse=", "),
                                               if (length(quads_only_in_recruits) > 10) "..." else "", "\n")
  cat("\n")

  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data = adults, ggplot2::aes(x = x, y = y), color = "grey60", size = 0.5, alpha = 0.4) +
    ggplot2::geom_point(data = recruits, ggplot2::aes(x = x, y = y), color = "firebrick", size = 0.6, alpha = 0.6) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = paste0(site_name, ": adults (grey) vs recruits (red)"), x = "x", y = "y") +
    ggplot2::theme_minimal(base_size = 13)
  ggplot2::ggsave(paste0("consistency_map_", tolower(site_name), ".png"), p, width = 9, height = 7, dpi = 200)

  invisible(list(quads_only_in_recruits = quads_only_in_recruits, area_adult = area_adult, area_rec = area_rec))
}

check_site_consistency(hf_tree,   hf_recruits,   "HF")
check_site_consistency(ldw_tree,  ldw_recruits,  "LDW")
check_site_consistency(wind_tree, wind_recruits, "WIND")
check_site_consistency(serc_tree, serc_recruits, "SERC")
check_site_consistency(scbi_tree, scbi_recruits, "SCBI")
check_site_consistency(wab_tree,  wab_recruits,  "WAB")
check_site_consistency(ty_tree,   ty_recruits,   "TY")
check_site_consistency(hal_tree,  hal_recruits,  "HAL")

################################################################################
############################# EDGE EFFECT ######################################
################################################################################

# Since the current NCI files include NCI.20, the safest edge buffer is 20 m.
# If you only model NCI.10, you could use edge_buffer <- 10, but then you should
# not interpret NCI.20 in the filtered master file.

edge_buffer <- 20

########################################
############ SHARED EDGE-TRIM SETUP ####
########################################

# adult trees and recruits here, the recruit-NCI buffering step, and the
# used-available clogit points further down all use these same shared
# exclusion/trim functions to cut to the same edge boundary -- not 4 separate
# hand-written copies. that's what let the WIND Q-quadrat bug hide before:
# fixed in one copy, still broken in the others for weeks.
#
# HAL is bounded by a lake, not a rectangle, so it only gets the irregular
# subplot exclusion below, never the rectangular buffer trim -- adding both
# would cut away legitimate interior area the subplot exclusion already
# handles correctly on its own.

subplot_exclude <- c(
  "A0", "B0", "C0", "D0", "E0", "F0", "G0", "H0", "I0", "J0", "K0", "L0", "M0", "N0", "O0", "P0", "Q0", "R0",
  "S0", "T0", "U0", "V0", "W0",
  "A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9", "A10", "A11", "A12",
  "B12", "C12", "D12", "E12", "F12", "G12", "H12", "I12", "J12", "K12", "L12", "M12", "O12", "X12", "Y12", "Z12", "AA12",
  "N13", "O13", "X13", "Y13",
  "O14", "O15",
  "X14", "Y15",
  "P15", "Q15", "R15", "S15", "T15", "U15", "V15",
  "P16", "Q16", "R16", "S16", "T16", "U16",
  "P17", "Q17",
  "V1", "W1",
  "V2",
  "V3",
  "V4", "W4", "X4",
  "X5", "Y5",
  "X6", "Y6", "Z6", "AA6",
  "X7", "Y7", "Z7", "AA7",
  "X8", "Y8", "Z8", "AA8",
  "X9", "Y9", "Z9", "AA9",
  "X10", "Y10", "Z10", "AA10",
  "X11", "Y11", "Z11", "AA11"
)

exclude_hal_subplots <- function(df, quadrat_col = "quadrat") {
  df[!(as.character(df[[quadrat_col]]) %in% subplot_exclude), ]
}

exclude_wind_Q <- function(df, quadrat_col = "quadrat") {
  df[!grepl("^Q", as.character(df[[quadrat_col]])), ]
}

exclude_hf_swamp <- function(df, edge_buffer, x_col = "x", y_col = "y") {
  if (nrow(df) == 0) return(df)
  # One row at a time, not outer() across the whole dataframe at once --
  # hf.swamp has 18,583 points, so a single outer() against tens of
  # thousands of HF trees tries to allocate a 700M+ element matrix (several
  # of them alive at once mid-expression), which blows past R's 24GB vector
  # memory limit. This is exactly why the original code used rowwise().
  min_dist <- sapply(seq_len(nrow(df)), function(i) {
    min(sqrt((df[[x_col]][i] - hf.swamp$x)^2 + (df[[y_col]][i] - hf.swamp$y)^2))
  })
  df[min_dist > edge_buffer, ]
}

trim_to_boundary <- function(df, site_name, boundary, edge_buffer, x_col = "x", y_col = "y") {
  b <- boundary[boundary$site == site_name, ]
  df <- df[!is.na(df[[x_col]]) & !is.na(df[[y_col]]), ]
  df[
    df[[x_col]] >= b$x_min + edge_buffer & df[[x_col]] <= b$x_max - edge_buffer &
      df[[y_col]] >= b$y_min + edge_buffer & df[[y_col]] <= b$y_max - edge_buffer,
  ]
}

# Boundary computed once per site, from that site's own tree pool, AFTER
# removing known-bad quadrats (WIND's Q-strip) so they can't stretch the
# box used to trim everything else derived from this site. No HAL row --
# HAL never goes through trim_to_boundary().
compute_site_boundary <- function(df, site_name, exclude_fn = NULL) {
  df <- df[!is.na(df$x) & !is.na(df$y), ]
  if (!is.null(exclude_fn)) df <- exclude_fn(df)
  data.frame(site = site_name, x_min = min(df$x), x_max = max(df$x), y_min = min(df$y), y_max = max(df$y))
}

site_boundary <- bind_rows(
  compute_site_boundary(hf_tree,   "hf"),
  compute_site_boundary(ldw_tree,  "ldw"),
  compute_site_boundary(scbi_tree, "scbi"),
  compute_site_boundary(serc_tree, "serc"),
  compute_site_boundary(wab_tree,  "wab"),
  compute_site_boundary(wind_tree, "wind", exclude_wind_Q),
  compute_site_boundary(ty_tree,   "tyson")
)

########################################
############ Adult tree files ##########
########################################

hal_tree  <- exclude_hal_subplots(hal_tree)
hf_tree   <- hf_tree %>% trim_to_boundary("hf", site_boundary, edge_buffer) %>% exclude_hf_swamp(edge_buffer)
ldw_tree  <- trim_to_boundary(ldw_tree,  "ldw",  site_boundary, edge_buffer)
wind_tree <- wind_tree %>% exclude_wind_Q() %>% trim_to_boundary("wind", site_boundary, edge_buffer)
serc_tree <- trim_to_boundary(serc_tree, "serc", site_boundary, edge_buffer)
scbi_tree <- trim_to_boundary(scbi_tree, "scbi", site_boundary, edge_buffer)
wab_tree  <- trim_to_boundary(wab_tree,  "wab",  site_boundary, edge_buffer)
ty_tree   <- trim_to_boundary(ty_tree,   "tyson", site_boundary, edge_buffer)

########################################
############ Recruit pool files ########
########################################

# recruits get the same shared boundary + exclusion functions as the tree
# pools above, trimmed to the same edge_buffer.

hal_recruits  <- exclude_hal_subplots(hal_recruits)
hf_recruits   <- hf_recruits %>% trim_to_boundary("hf", site_boundary, edge_buffer) %>% exclude_hf_swamp(edge_buffer)
ldw_recruits  <- trim_to_boundary(ldw_recruits,  "ldw",  site_boundary, edge_buffer)
wind_recruits <- wind_recruits %>% exclude_wind_Q() %>% trim_to_boundary("wind", site_boundary, edge_buffer)
serc_recruits <- trim_to_boundary(serc_recruits, "serc", site_boundary, edge_buffer)
scbi_recruits <- trim_to_boundary(scbi_recruits, "scbi", site_boundary, edge_buffer)
wab_recruits  <- trim_to_boundary(wab_recruits,  "wab",  site_boundary, edge_buffer)
ty_recruits   <- trim_to_boundary(ty_recruits,   "tyson", site_boundary, edge_buffer)

################################################################################
########################## COMBINE ADULT TREE DFS ##############################
################################################################################

cols_keep <- c(
  "spp", "stemID", "quadrat", "x", "y",
  "dbh1", "ba1", "dbh2", "ba2",
  "date1", "date2", "years_between",
  "alive1", "alive2",
  "genera", "species", "latin", "myco", "site", "growth_form", "major_clade",
  "mort", "rec", "rgr", "status1", "status2",
  "recruit_total.10", "recruit_AM.10", "recruit_ECM.10", "recruit_consp.10", "recruit_cmhs.10",
  "NCI.5", "conmycNCI.5", "conspNCI.5", "cmhsNCI.5", "angioNCI.5", "gymnoNCI.5", "sameCladeNCI.5", "diffCladeNCI.5",
  "NCI.10", "conmycNCI.10", "conspNCI.10", "cmhsNCI.10", "angioNCI.10", "gymnoNCI.10", "sameCladeNCI.10", "diffCladeNCI.10",
  "NCI.15", "conmycNCI.15", "conspNCI.15", "cmhsNCI.15", "angioNCI.15", "gymnoNCI.15", "sameCladeNCI.15", "diffCladeNCI.15",
  "NCI.20", "conmycNCI.20", "conspNCI.20", "cmhsNCI.20", "angioNCI.20", "gymnoNCI.20", "sameCladeNCI.20", "diffCladeNCI.20"
)

df_list <- list(hal_tree, hf_tree, ldw_tree, scbi_tree, serc_tree, wab_tree, wind_tree, ty_tree)

all_tree <- df_list %>%
  map(~ .x %>%
        {
          if ("site.x" %in% names(.)) rename(., site = site.x) else .
        } %>%
        mutate(
          spp = as.character(spp),
          stemID = as.character(stemID),
          quadrat = as.character(quadrat),
          site = trimws(tolower(as.character(site))),
          site = ifelse(site == "ty", "tyson", site)
        ) %>%
        select(any_of(cols_keep))
  ) %>%
  bind_rows()

################################################################################
########################### NCI PERCENTAGES ####################################
################################################################################

# These are percentages of total NCI. They are undefined when total NCI is 0,
# so I make those NA instead of Inf or NaN.

all_tree <- all_tree %>%
  mutate(
    consppercnci.5 = ifelse(is.na(NCI.5) | NCI.5 == 0, NA_real_, (conspNCI.5 / NCI.5) * 100),
    mycpercnci.5 = ifelse(is.na(NCI.5) | NCI.5 == 0, NA_real_, (conmycNCI.5 / NCI.5) * 100),
    nci.conmycdiffspp.5 = ifelse(is.na(NCI.5) | NCI.5 == 0, NA_real_, (cmhsNCI.5 / NCI.5) * 100),
    nci.gymno.5 = ifelse(is.na(NCI.5) | NCI.5 == 0, NA_real_, (gymnoNCI.5 / NCI.5) * 100),
    nci.angio.5 = ifelse(is.na(NCI.5) | NCI.5 == 0, NA_real_, (angioNCI.5 / NCI.5) * 100),
    concladenci.5 = ifelse(is.na(NCI.5) | NCI.5 == 0, NA_real_, (sameCladeNCI.5 / NCI.5) * 100),
    diffcladenci.5 = ifelse(is.na(NCI.5) | NCI.5 == 0, NA_real_, (diffCladeNCI.5 / NCI.5) * 100),
    
    consppercnci.10 = ifelse(is.na(NCI.10) | NCI.10 == 0, NA_real_, (conspNCI.10 / NCI.10) * 100),
    mycpercnci.10 = ifelse(is.na(NCI.10) | NCI.10 == 0, NA_real_, (conmycNCI.10 / NCI.10) * 100),
    nci.conmycdiffspp.10 = ifelse(is.na(NCI.10) | NCI.10 == 0, NA_real_, (cmhsNCI.10 / NCI.10) * 100),
    nci.gymno.10 = ifelse(is.na(NCI.10) | NCI.10 == 0, NA_real_, (gymnoNCI.10 / NCI.10) * 100),
    nci.angio.10 = ifelse(is.na(NCI.10) | NCI.10 == 0, NA_real_, (angioNCI.10 / NCI.10) * 100),
    concladenci.10 = ifelse(is.na(NCI.10) | NCI.10 == 0, NA_real_, (sameCladeNCI.10 / NCI.10) * 100),
    diffcladenci.10 = ifelse(is.na(NCI.10) | NCI.10 == 0, NA_real_, (diffCladeNCI.10 / NCI.10) * 100),
    
    consppercnci.15 = ifelse(is.na(NCI.15) | NCI.15 == 0, NA_real_, (conspNCI.15 / NCI.15) * 100),
    mycpercnci.15 = ifelse(is.na(NCI.15) | NCI.15 == 0, NA_real_, (conmycNCI.15 / NCI.15) * 100),
    nci.conmycdiffspp.15 = ifelse(is.na(NCI.15) | NCI.15 == 0, NA_real_, (cmhsNCI.15 / NCI.15) * 100),
    nci.gymno.15 = ifelse(is.na(NCI.15) | NCI.15 == 0, NA_real_, (gymnoNCI.15 / NCI.15) * 100),
    nci.angio.15 = ifelse(is.na(NCI.15) | NCI.15 == 0, NA_real_, (angioNCI.15 / NCI.15) * 100),
    concladenci.15 = ifelse(is.na(NCI.15) | NCI.15 == 0, NA_real_, (sameCladeNCI.15 / NCI.15) * 100),
    diffcladenci.15 = ifelse(is.na(NCI.15) | NCI.15 == 0, NA_real_, (diffCladeNCI.15 / NCI.15) * 100),
    
    consppercnci.20 = ifelse(is.na(NCI.20) | NCI.20 == 0, NA_real_, (conspNCI.20 / NCI.20) * 100),
    mycpercnci.20 = ifelse(is.na(NCI.20) | NCI.20 == 0, NA_real_, (conmycNCI.20 / NCI.20) * 100),
    nci.conmycdiffspp.20 = ifelse(is.na(NCI.20) | NCI.20 == 0, NA_real_, (cmhsNCI.20 / NCI.20) * 100),
    nci.gymno.20 = ifelse(is.na(NCI.20) | NCI.20 == 0, NA_real_, (gymnoNCI.20 / NCI.20) * 100),
    nci.angio.20 = ifelse(is.na(NCI.20) | NCI.20 == 0, NA_real_, (angioNCI.20 / NCI.20) * 100),
    concladenci.20 = ifelse(is.na(NCI.20) | NCI.20 == 0, NA_real_, (sameCladeNCI.20 / NCI.20) * 100),
    diffcladenci.20 = ifelse(is.na(NCI.20) | NCI.20 == 0, NA_real_, (diffCladeNCI.20 / NCI.20) * 100)
  )

write.csv(all_tree, "all_tree.csv", row.names = FALSE)

################################################################################
# >>> STOP HERE <<<
# all_tree.csv (just written above) is everything Within_Site_Environmental_
# 5_22.R needs (it only uses this for tree/quadrat geometry -- site, quadrat,
# x, y -- never touches the NCI columns). run 03_Within_Site_Environmental_Interpolation.R
# now, using this all_tree.csv as its input, to produce env_all_standardized.csv.
#
# everything from here on (starting with "CLEAN ENVIRONMENTAL FILES" below)
# reads env_all_standardized.csv and will fail without it. resume this
# script only after that file exists.
################################################################################


################################################################################
########################## CLEAN ENVIRONMENTAL FILES ############################
################################################################################

# site-level environmental data
# I add site_ to the column names so they do not get confused with within-site env.

envi_sites <- envi_sites %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site)
  ) %>%
  select(-any_of(c("PC1", "PC2", "PC3"))) # not used in any model/figure

envi_sites_sitelevel <- envi_sites %>%
  rename_with(
    .fn = ~ paste0("site_", .x),
    .cols = -site
  )

# within-site environmental data
# I add env_ to the column names so they are clearly quadrat-level / within-site variables.

envi_within <- envi_within %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site),
    quadrat = as.character(quadrat)
  )

envi_within_names <- envi_within %>%
  rename_with(
    .fn = ~ paste0("env_", .x),
    .cols = -c(site, quadrat)
  )

################################################################################
########################## MAIN MASTER SHEET ###################################
################################################################################

# my main final adult-tree modeling file -- this is what I use for the
# adult survival/growth/NCI/environment models.

all_tree_env <- all_tree %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site),
    quadrat = as.character(quadrat)
  ) %>%
  left_join(envi_sites_sitelevel, by = "site") %>%
  left_join(envi_within_names, by = c("site", "quadrat"))

write.csv(all_tree_env, "all_tree_env.csv", row.names = FALSE)

################################################################################
################## AUXILIARY RECRUIT-LEVEL DATASET #############################
################################################################################

# one row per recruited tree. not the main recruitment model, since it
# doesn't define non-recruitment locations/zeros -- just good for checking
# recruit identities, mycorrhizal type, species, coordinates, and the
# environmental conditions where recruits actually showed up.

recruit_cols_keep <- c(
  "spp", "stemID", "quadrat", "x", "y",
  "dbh1", "ba1", "dbh2", "ba2",
  "date1", "date2", "years_between",
  "alive1", "alive2",
  "genera", "species", "latin", "myco", "site", "growth_form", "major_clade",
  "mort", "rec", "rgr", "status1", "status2"
)

recruit_list <- list(hal_recruits, hf_recruits, ldw_recruits, scbi_recruits, serc_recruits, wab_recruits, wind_recruits, ty_recruits)

all_recruits <- recruit_list %>%
  map(~ .x %>%
        {
          if ("site.x" %in% names(.)) rename(., site = site.x) else .
        } %>%
        mutate(
          spp = as.character(spp),
          stemID = as.character(stemID),
          quadrat = as.character(quadrat),
          site = trimws(tolower(as.character(site))),
          site = ifelse(site == "ty", "tyson", site)
        ) %>%
        select(any_of(recruit_cols_keep))
  ) %>%
  bind_rows()

all_recruits_env <- all_recruits %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site),
    quadrat = as.character(quadrat)
  ) %>%
  left_join(envi_sites_sitelevel, by = "site") %>%
  left_join(envi_within_names, by = c("site", "quadrat"))

write.csv(all_recruits, "all_recruits.csv", row.names = FALSE)
write.csv(all_recruits_env, "all_recruits_env.csv", row.names = FALSE)

recruits <- read.csv("all_recruits.csv")

################################################################################
############### RECRUITMENT APPROACH 1: QUADRAT COUNTS #########################
################################################################################
# this grid-count version doesn't use adult focal trees as sampling units --
# it just summarizes recruitment abundance per quadrat (one row per site x
# quadrat) and keeps zero-recruit quadrats by joining to adult_grid below, so
# quadrats with adults but no recruits stick around as true zeros.

recruit_grid <- all_recruits %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site),
    quadrat = as.character(quadrat)
  ) %>%
  group_by(site, quadrat) %>%
  summarise(
    recruit_total_grid = n(),
    recruit_AM_grid = sum(myco == "AM", na.rm = TRUE),
    recruit_ECM_grid = sum(myco == "ECM", na.rm = TRUE),
    recruit_angio_grid = sum(major_clade == "angiosperm", na.rm = TRUE),
    recruit_gymno_grid = sum(major_clade == "gymnosperm", na.rm = TRUE),
    recruit_species_richness_grid = n_distinct(spp),
    recruit_mean_dbh2_grid = mean(dbh2, na.rm = TRUE),
    .groups = "drop"
  )

adult_grid <- all_tree %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site),
    quadrat = as.character(quadrat)
  ) %>%
  group_by(site, quadrat) %>%
  summarise(
    adult_total_grid = n(),
    adult_AM_grid = sum(myco == "AM", na.rm = TRUE),
    adult_ECM_grid = sum(myco == "ECM", na.rm = TRUE),
    adult_angio_grid = sum(major_clade == "angiosperm", na.rm = TRUE),
    adult_gymno_grid = sum(major_clade == "gymnosperm", na.rm = TRUE),
    adult_ba1_grid = sum(ba1, na.rm = TRUE),
    adult_ba2_grid = sum(ba2, na.rm = TRUE),
    adult_species_richness_grid = n_distinct(spp),
    .groups = "drop"
  )

# Start from adult_grid so HF and WAB are included
recruit_grid_env <- adult_grid %>%
  left_join(recruit_grid, by = c("site", "quadrat")) %>%
  left_join(envi_sites_sitelevel, by = "site") %>%
  left_join(envi_within_names, by = c("site", "quadrat")) %>%
  mutate(
    across(starts_with("recruit_"), ~ replace_na(.x, 0)),
    across(starts_with("adult_"), ~ replace_na(.x, 0))
  )

################################################################################
################ HF SITE-LEVEL ENV FILL #################################
################################################################################

fill_site_env <- function(df) {

  if (!"env_elevation" %in% names(df)) df$env_elevation <- NA_real_
  if (!"env_slope" %in% names(df)) df$env_slope <- NA_real_
  if (!"env_northness" %in% names(df)) df$env_northness <- NA_real_
  if (!"env_eastness" %in% names(df)) df$env_eastness <- NA_real_
  if (!"env_pH" %in% names(df)) df$env_pH <- NA_real_

  # only fall back to the site-level constant when the real, quadrat-level
  # value is actually missing -- applies to every site, not just HF. WIND is
  # missing env_slope for ~7% of its trees (DEM kriging failures) and HAL is
  # missing env_pH/env_elevation/env_slope for 3 trees; both used to just get
  # silently dropped by the !is.na() filters in the growth/survival models
  # instead of falling back the way HF's rows already did. tracking
  # provenance per-variable, not just one row-level flag, since a row can mix
  # real and filled values -- env_source is kept for the count(site,
  # env_source) diagnostics in Final_models_6_8.R.
  df %>%
    mutate(
      env_elevation_source = ifelse(is.na(env_elevation), "site_level_filled", "quadrat_level"),
      env_slope_source     = ifelse(is.na(env_slope), "site_level_filled", "quadrat_level"),
      env_northness_source = ifelse(is.na(env_northness), "site_level_filled", "quadrat_level"),
      env_eastness_source  = ifelse(is.na(env_eastness), "site_level_filled", "quadrat_level"),
      env_pH_source        = ifelse(is.na(env_pH), "site_level_filled", "quadrat_level"),
      env_source = ifelse(
        is.na(env_elevation) | is.na(env_slope) | is.na(env_northness) | is.na(env_eastness) | is.na(env_pH),
        "site_level_filled", "quadrat_level"
      ),

      env_elevation = ifelse(is.na(env_elevation), site_elevation, env_elevation),
      env_slope     = ifelse(is.na(env_slope), site_slope, env_slope),
      env_northness = ifelse(is.na(env_northness), site_northness, env_northness),
      env_eastness  = ifelse(is.na(env_eastness), site_eastness, env_eastness),
      env_pH        = ifelse(is.na(env_pH), site_phh2o_0_5, env_pH)
    )
}

all_tree_env     <- fill_site_env(all_tree_env)
all_recruits_env <- fill_site_env(all_recruits_env)
recruit_grid_env <- fill_site_env(recruit_grid_env)


################################################################################
############################ FINAL WRITES ######################################
################################################################################
# all_tree_env already has the adult-focal recruitment neighborhood variables
# from the NCI pipeline: recruit_total.10, recruit_AM.10, recruit_ECM.10,
# recruit_consp.10, recruit_cmhs.10 -- counts of recruits within 10m of each
# adult focal tree.

write.csv(all_tree, "all_tree.csv", row.names = FALSE)
write.csv(all_recruits, "all_recruits.csv", row.names = FALSE)
write.csv(recruit_grid, "recruit_grid_counts.csv", row.names = FALSE)
write.csv(adult_grid, "adult_grid_counts.csv", row.names = FALSE)

write.csv(all_tree_env, "all_tree_env_FINAL.csv", row.names = FALSE)
write.csv(all_recruits_env, "all_recruits_env_FINAL.csv", row.names = FALSE)
write.csv(recruit_grid_env, "recruit_grid_env_FINAL.csv", row.names = FALSE)

write.csv(all_tree_env %>% filter(site == "hal"),   "hal_tree_env.csv", row.names = FALSE)
write.csv(all_tree_env %>% filter(site == "hf"),    "hf_tree_env.csv", row.names = FALSE)
write.csv(all_tree_env %>% filter(site == "ldw"),   "ldw_tree_env.csv", row.names = FALSE)
write.csv(all_tree_env %>% filter(site == "scbi"),  "scbi_tree_env.csv", row.names = FALSE)
write.csv(all_tree_env %>% filter(site == "serc"),  "serc_tree_env.csv", row.names = FALSE)
write.csv(all_tree_env %>% filter(site == "wab"),   "wab_tree_env.csv", row.names = FALSE)
write.csv(all_tree_env %>% filter(site == "wind"),  "wind_tree_env.csv", row.names = FALSE)
write.csv(all_tree_env %>% filter(site == "tyson"), "tyson_tree_env.csv", row.names = FALSE)

################################################################################
############################ FINAL CHECKS ######################################
################################################################################

all_tree_env %>%
  group_by(site) %>%
  summarise(
    n = n(),
    env_elevation_missing = sum(is.na(env_elevation)),
    env_pH_missing = sum(is.na(env_pH)),
    env_source = paste(unique(env_source), collapse = ", "),
    .groups = "drop"
  )

recruit_grid_env %>%
  group_by(site) %>%
  summarise(
    n_quadrats = n(),
    total_recruits = sum(recruit_total_grid, na.rm = TRUE),
    env_elevation_missing = sum(is.na(env_elevation)),
    env_pH_missing = sum(is.na(env_pH)),
    env_source = paste(unique(env_source), collapse = ", "),
    .groups = "drop"
  )
################################################################################
############################# QUICK CHECKS #####################################
################################################################################

#############################################
############ Master sheet checks ############
#############################################

#all_tree_env <- read.csv("all_tree_env.csv")

all_tree_env %>%
  count(site)

all_tree_env %>%
  group_by(site) %>%
  summarise(
    n = n(),
    n_within_env_pH_missing = if ("env_pH" %in% names(.)) sum(is.na(env_pH)) else NA_integer_,
    n_within_env_elev_missing = if ("env_elevation" %in% names(.)) sum(is.na(env_elevation)) else NA_integer_,
    .groups = "drop"
  )

#############################################
############ Demographic checks #############
#############################################

all_tree_env %>%
  group_by(site) %>%
  summarise(
    n_total = n(),
    n_alive1 = sum(alive1, na.rm = TRUE),
    n_alive2 = sum(alive2, na.rm = TRUE),
    n_survivors = sum(alive1 & alive2, na.rm = TRUE),
    n_mort_expected = sum(alive1 & !alive2, na.rm = TRUE),
    n_rec_expected = sum(!alive1 & alive2, na.rm = TRUE),
    n_mort = sum(mort == 1, na.rm = TRUE),
    n_rec = sum(rec == 1, na.rm = TRUE),
    mort_check = n_mort - n_mort_expected,
    rec_check = n_rec - n_rec_expected,
    .groups = "drop"
  )

all_recruits_env %>%
  group_by(site) %>%
  summarise(
    n_total = n(),
    n_rec_flagged = sum(rec == 1, na.rm = TRUE),
    n_alive1_true = sum(alive1, na.rm = TRUE),        # should be 0 -- a recruit can't have existed at census 1
    n_alive2_true = sum(alive2, na.rm = TRUE),        # should equal n_total -- every recruit must be alive at census 2
    n_mort_flagged = sum(mort == 1, na.rm = TRUE),    # should be 0 -- mortality doesn't apply to something that just showed up
    n_dup_stemID = sum(duplicated(stemID) | duplicated(stemID, fromLast = TRUE)),
    rec_check = n_total - n_rec_flagged,              # should be 0 if every row here really is flagged as a recruit
    alive1_check = n_alive1_true,                     # should be 0
    alive2_check = n_total - n_alive2_true,           # should be 0
    .groups = "drop"
  )


#############################################
############ NCI checks #####################
#############################################

all_tree_env %>%
  group_by(site) %>%
  summarise(
    n = n(),
    n_nci5_zero = sum(NCI.5 == 0, na.rm = TRUE),
    n_nci10_zero = sum(NCI.10 == 0, na.rm = TRUE),
    n_nci15_zero = sum(NCI.15 == 0, na.rm = TRUE),
    n_nci20_zero = sum(NCI.20 == 0, na.rm = TRUE),
    n_pct10_na = sum(is.na(mycpercnci.10)),
    .groups = "drop"
  )

all_tree_env %>%
  group_by(site) %>%
  summarise(
    max_nci5 = max(NCI.5, na.rm = TRUE),
    max_nci10 = max(NCI.10, na.rm = TRUE),
    max_nci15 = max(NCI.15, na.rm = TRUE),
    max_nci20 = max(NCI.20, na.rm = TRUE),
    q99_nci10 = quantile(NCI.10, 0.99, na.rm = TRUE),
    q99_nci20 = quantile(NCI.20, 0.99, na.rm = TRUE),
    .groups = "drop"
  )


#############################################
############ DBH / unit checks ##############
#############################################

all_tree_env %>%
  group_by(site) %>%
  summarise(
    n_dbh1_zero = sum(dbh1 == 0, na.rm = TRUE),
    n_dbh2_zero = sum(dbh2 == 0, na.rm = TRUE),
    n_dbh1_na = sum(is.na(dbh1)),
    n_dbh2_na = sum(is.na(dbh2)),
    med1 = median(dbh1, na.rm = TRUE),
    med2 = median(dbh2, na.rm = TRUE),
    max1 = max(dbh1, na.rm = TRUE),
    max2 = max(dbh2, na.rm = TRUE),
    .groups = "drop"
  )

all_recruits_env%>%
  group_by(site) %>%
  summarise(
    n_rec = n(),
    min_rec = min(dbh2, na.rm = TRUE),
    median_rec = median(dbh2, na.rm = TRUE),
    max_rec= max(dbh2, na.rm = TRUE),
    .groups = "drop"
  )

#############################################
############ Myco / species checks ##########
#############################################

all_tree_env %>%
  group_by(site) %>%
  summarise(
    n = n(),
    n_myco_na = sum(is.na(myco)),
    prop_myco_na = mean(is.na(myco)),
    n_species = n_distinct(spp),
    n_AM = sum(myco == "AM", na.rm = TRUE),
    n_ECM = sum(myco == "ECM", na.rm = TRUE),
    .groups = "drop"
  )

all_tree_env %>%
  filter(is.na(myco)) %>%
  count(site, spp, sort = TRUE)

#############################################
############ Recruitment checks #############
#############################################

all_recruits_env %>%
  count(site)

all_recruits_env %>%
  group_by(site) %>%
  summarise(
    n_recruits = n(),
    n_AM_recruits = sum(myco == "AM", na.rm = TRUE),
    n_ECM_recruits = sum(myco == "ECM", na.rm = TRUE),
    n_recruit_spp = n_distinct(spp),
    .groups = "drop"
  )

recruit_grid_env %>%
  group_by(site) %>%
  summarise(
    n_quadrats = n(),
    total_recruits = sum(recruit_total_grid, na.rm = TRUE),
    quadrats_with_recruits = sum(recruit_total_grid > 0, na.rm = TRUE),
    max_recruits_in_quadrat = max(recruit_total_grid, na.rm = TRUE),
    .groups = "drop"
  )

#############################################
############ Coordinate checks ##############
#############################################

all_tree_env %>%
  group_by(site, x, y) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n > 1) %>%
  count(site, name = "n_duplicate_xy_pairs")

#############################################
############ Final row checks ###############
#############################################

nrow(all_tree)
nrow(all_tree_env)

nrow(all_recruits)
nrow(all_recruits_env)

#############################################
############ Quadrat env coverage ###########
#############################################

all_tree_env %>%
  group_by(site) %>%
  summarise(
    n_tree_quadrats = n_distinct(quadrat),
    n_env_quadrats =
      n_distinct(quadrat[!is.na(env_elevation)]),
    prop_env =
      n_env_quadrats / n_tree_quadrats
  )

#############################################
############ Environmental ranges ###########
#############################################

envi_within %>%
  group_by(site) %>%
  summarise(
    elev_min = min(elevation, na.rm = TRUE),
    elev_max = max(elevation, na.rm = TRUE),
    
    slope_min = min(slope, na.rm = TRUE),
    slope_max = max(slope, na.rm = TRUE),
    
    pH_min = min(pH, na.rm = TRUE),
    pH_max = max(pH, na.rm = TRUE)
  )

envi_within %>%
  summarise(
    north_min = min(northness, na.rm = TRUE),
    north_max = max(northness, na.rm = TRUE),
    east_min = min(eastness, na.rm = TRUE),
    east_max = max(eastness, na.rm = TRUE)
  )

#############################################
############ Recruit/adult quadrats #########
#############################################

recruit_grid_env %>%
  group_by(site) %>%
  summarise(
    quadrats = n(),
    recruit_quads = sum(recruit_total_grid > 0),
    adult_quads = sum(adult_total_grid > 0)
  )

#############################################
############ Environmental SD checks ########
#############################################

envi_within %>%
  group_by(site) %>%
  summarise(
    elev_sd = sd(elevation, na.rm = TRUE),
    slope_sd = sd(slope, na.rm = TRUE),
    pH_sd = sd(pH, na.rm = TRUE)
  )

#############################################
############ Impossible env values ##########
#############################################

envi_within %>%
  filter(
    slope < 0 |
      slope > 90 |
      pH < 2 |
      pH > 9
  )

#############################################
############ DBH distribution checks ########
#############################################

all_tree_env %>%
  group_by(site) %>%
  summarise(
    n = n(),
    dbh1_min = min(dbh1, na.rm = TRUE),
    dbh1_q01 = quantile(dbh1, 0.01, na.rm = TRUE),
    dbh1_med = median(dbh1, na.rm = TRUE),
    dbh1_q99 = quantile(dbh1, 0.99, na.rm = TRUE),
    dbh1_max = max(dbh1, na.rm = TRUE),
    dbh2_med = median(dbh2, na.rm = TRUE),
    dbh2_max = max(dbh2, na.rm = TRUE),
    .groups = "drop"
  )

#############################################
############ NCI distribution checks ########
#############################################

all_tree_env %>%
  group_by(site) %>%
  summarise(
    NCI10_med = median(NCI.10, na.rm = TRUE),
    NCI10_q99 = quantile(NCI.10, 0.99, na.rm = TRUE),
    NCI20_med = median(NCI.20, na.rm = TRUE),
    NCI20_q99 = quantile(NCI.20, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

#############################################
############ RGR checks #####################
#############################################

all_tree_env %>%
  filter(alive1 == 1, alive2 == 1) %>%
  group_by(site) %>%
  summarise(
    rgr_min = quantile(rgr, 0.01, na.rm = TRUE),
    rgr_med = median(rgr, na.rm = TRUE),
    rgr_max = quantile(rgr, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

#############################################
############ Spatial autocorrelation ########
#############################################

envi_within %>%
  group_by(site) %>%
  summarise(
    cor_elev_slope =
      cor(elevation, slope, use = "complete.obs")
  )

#############################################
############ Duplicate stemIDs check ########
#############################################

all_tree_env %>%
  count(site, stemID) %>%
  filter(n > 1)

#############################################
############ Duplicate-xy, ALL SITES ########
#############################################

all_tree_env %>%
  arrange(desc(NCI.20)) %>%
  select(site, stemID, spp, dbh1, NCI.20, x, y) %>%
  head(20)

xy_stack_all <- all_tree_env %>%
  group_by(site, x, y) %>%
  summarise(
    n_stems_at_xy = n(),
    n_species = n_distinct(spp),
    spp_list = paste(sort(unique(spp)), collapse = ", "),
    stemIDs = paste(stemID, collapse = "; "),
    dbh1_sum = sum(dbh1, na.rm = TRUE),
    dbh1_max = max(dbh1, na.rm = TRUE),
    NCI20_max = max(NCI.20, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_stems_at_xy), desc(NCI20_max))

xy_stack_all %>% head(30)

# per-site summary -- how many duplicate-coordinate spots per site
xy_stack_all %>%
  group_by(site) %>%
  summarise(
    n_unique_xy = n(),
    n_xy_with_multiple_stems = sum(n_stems_at_xy > 1),
    max_stems_at_one_xy = max(n_stems_at_xy),
    total_stems_in_duplicate_xy = sum(n_stems_at_xy[n_stems_at_xy > 1]),
    .groups = "drop"
  )

all_tree_env %>%
  left_join(
    xy_stack_all %>% select(site, x, y, n_stems_at_xy, stemIDs),
    by = c("site", "x", "y")
  ) %>%
  arrange(desc(NCI.20)) %>%
  select(site, stemID, spp, dbh1, x, y, NCI.20, n_stems_at_xy, stemIDs) %>%
  head(30)

#############################################
############ SERC topo visual check #########
#############################################

library(ggplot2)

envi_within %>%
  filter(site == "serc") %>%
  ggplot(aes(x, y, color = elevation)) +
  geom_point(size = 2) +
  coord_equal()

#############################################
############ HAL coordinate check ###########
#############################################

# HAL has a bunch of trees sitting on duplicated coordinates, which creates a
# handful of extreme NCI values since NCI scales as dbh^2/distance^2 (distance
# near 0 blows it up). checked it -- fewer than 0.3% of HAL trees have
# NCI.10 > 1e8, so it's a few outliers, not a systemic problem.

recruit_grid %>%
  anti_join(adult_grid, by = c("site", "quadrat")) %>%
  count(site)

# some recruit quadrats have no adult focal trees after edge filtering --
# since the grid-count analysis only uses adult-occupied interior quadrats as
# the sampling universe, recruit-only quadrats just get dropped by the left_join.



################################################################################
################### BUFFER RECRUIT-CENTERED NCI FILE ###########################
################################################################################

library(dplyr)
library(tidyr)

edge_buffer <- 20  # match original recruitment/grid pipeline

recruit_nci_unbuffered <- read.csv(file.path(code_individual_dir, "all_recruits_adult_nci_10m_UNBUFFERED.csv"))

hf.swamp <- read.csv(file.path(code_individual_dir, "hf_swamp_points.csv"))

envi_sites <- read.csv(file.path(raw_dir, "envi_sites_pc.csv"))
envi_within <- read.csv(file.path(env_dir, "env_all_standardized.csv"))

################################################################################
############################ STANDARDIZE IDS ###################################
################################################################################
# HAL's exclusions (subplot_exclude, exclude_hal_subplots()) are set up near
# the top of the script.

recruit_nci_unbuffered <- recruit_nci_unbuffered %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site),
    quadrat = as.character(quadrat),
    recruit_myco = trimws(toupper(as.character(recruit_myco)))
  )

################################################################################
############################ APPLY BUFFER ######################################
################################################################################
# Uses the SAME shared site_boundary table and exclude_*/trim_to_boundary()
# functions defined near the top of this script for the tree/recruit pools --
# not a separate buffer_rect() implementation. This dataframe uses
# recruit_x/recruit_y instead of x/y, which is exactly what the x_col/y_col
# arguments are for.

hal_buff  <- exclude_hal_subplots(recruit_nci_unbuffered %>% filter(site == "hal"))
hf_buff   <- recruit_nci_unbuffered %>% filter(site == "hf") %>%
  trim_to_boundary("hf", site_boundary, edge_buffer, x_col = "recruit_x", y_col = "recruit_y") %>%
  exclude_hf_swamp(edge_buffer, x_col = "recruit_x", y_col = "recruit_y")
ldw_buff  <- recruit_nci_unbuffered %>% filter(site == "ldw") %>%
  trim_to_boundary("ldw", site_boundary, edge_buffer, x_col = "recruit_x", y_col = "recruit_y")
scbi_buff <- recruit_nci_unbuffered %>% filter(site == "scbi") %>%
  trim_to_boundary("scbi", site_boundary, edge_buffer, x_col = "recruit_x", y_col = "recruit_y")
serc_buff <- recruit_nci_unbuffered %>% filter(site == "serc") %>%
  trim_to_boundary("serc", site_boundary, edge_buffer, x_col = "recruit_x", y_col = "recruit_y")
wab_buff  <- recruit_nci_unbuffered %>% filter(site == "wab") %>%
  trim_to_boundary("wab", site_boundary, edge_buffer, x_col = "recruit_x", y_col = "recruit_y")
wind_buff <- recruit_nci_unbuffered %>% filter(site == "wind") %>%
  exclude_wind_Q() %>%
  trim_to_boundary("wind", site_boundary, edge_buffer, x_col = "recruit_x", y_col = "recruit_y")
tyson_buff <- recruit_nci_unbuffered %>% filter(site == "tyson") %>%
  trim_to_boundary("tyson", site_boundary, edge_buffer, x_col = "recruit_x", y_col = "recruit_y")

recruit_nci_buffered <- bind_rows(
  hal_buff,
  hf_buff,
  ldw_buff,
  scbi_buff,
  serc_buff,
  wab_buff,
  wind_buff,
  tyson_buff
)

################################################################################
############ EXCLUDE UNDEFINED RECRUIT NEIGHBORHOODS ###########################
################################################################################

# Wind census 2 extends beyond census 1 adult extent.
# Recruits with no census-1 adult neighbors within 10 m have undefined
# adult-neighborhood NCI for the recruit-centered analysis.

recruit_nci_buffered_analysis <- recruit_nci_buffered %>%
  filter(n_adult_neighbors_10 > 0)

################################################################################
############################ ENVIRONMENT MERGE #################################
################################################################################

envi_sites <- envi_sites %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site)
  ) %>%
  select(-any_of(c("PC1", "PC2", "PC3"))) # not used in any model/figure

envi_sites_sitelevel <- envi_sites %>%
  rename_with(
    .fn = ~ paste0("site_", .x),
    .cols = -site
  )

envi_within <- envi_within %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site),
    quadrat = as.character(quadrat)
  )

envi_within_names <- envi_within %>%
  rename_with(
    .fn = ~ paste0("env_", .x),
    .cols = -c(site, quadrat)
  )

recruit_nci_buffered_env <- recruit_nci_buffered_analysis %>%
  mutate(
    site = trimws(tolower(as.character(site))),
    site = ifelse(site == "ty", "tyson", site),
    quadrat = as.character(quadrat)
  ) %>%
  left_join(envi_sites_sitelevel, by = "site") %>%
  left_join(envi_within_names, by = c("site", "quadrat"))

################################################################################
############################ HF SITE ENV FILL ##################################
################################################################################
# fill_site_env() is set up near the top of the script.

recruit_nci_buffered_env <- fill_site_env(recruit_nci_buffered_env)

################################################################################
############################ SAVE FILES ########################################
################################################################################

write.csv(
  recruit_nci_buffered,
  "all_recruits_adult_nci_10m_BUFFERED20_including_zero_neighbors.csv",
  row.names = FALSE
)

write.csv(
  recruit_nci_buffered_analysis,
  "all_recruits_adult_nci_10m_BUFFERED20_analysis.csv",
  row.names = FALSE
)

write.csv(
  recruit_nci_buffered_env,
  "all_recruits_adult_nci_10m_BUFFERED20_env_analysis.csv",
  row.names = FALSE
)

################################################################################
############################ CHECKS ############################################
################################################################################

recruit_nci_buffered_checks <- recruit_nci_buffered %>%
  group_by(site) %>%
  summarise(
    n_recruits_buffered = n(),
    n_AM = sum(recruit_myco == "AM", na.rm = TRUE),
    n_ECM = sum(recruit_myco == "ECM", na.rm = TRUE),
    n_no_adult_neighbors_10 = sum(n_adult_neighbors_10 == 0, na.rm = TRUE),
    .groups = "drop"
  )

recruit_nci_analysis_checks <- recruit_nci_buffered_env %>%
  group_by(site) %>%
  summarise(
    n_recruits_analysis = n(),
    n_AM = sum(recruit_myco == "AM", na.rm = TRUE),
    n_ECM = sum(recruit_myco == "ECM", na.rm = TRUE),
    n_no_adult_neighbors_10 = sum(n_adult_neighbors_10 == 0, na.rm = TRUE),
    med_NCI10 = median(NCI.10, na.rm = TRUE),
    med_conmyc = median(conmycNCI.10, na.rm = TRUE),
    med_consp = median(conspNCI.10, na.rm = TRUE),
    med_cmhs = median(cmhsNCI.10, na.rm = TRUE),
    n_missing_env_pH = if ("env_pH" %in% names(.)) sum(is.na(env_pH)) else NA_integer_,
    .groups = "drop"
  )

print(recruit_nci_analysis_checks)

write.csv(
  recruit_nci_buffered_checks,
  "recruit_adult_nci_10m_BUFFERED20_including_zero_neighbors_checks.csv",
  row.names = FALSE
)

write.csv(
  recruit_nci_analysis_checks,
  "recruit_adult_nci_10m_BUFFERED20_env_analysis_checks.csv",
  row.names = FALSE
)

print(recruit_nci_buffered_checks)
print(recruit_nci_analysis_checks)

## FINAL MODELING DF all_recruits_adult_nci_10m_BUFFERED20_env_analysis.csv



################################################################################
########## USED-AVAILABLE RECRUITMENT NCI PIPELINE (clogit design input) #####
################################################################################
# moved here from Code_individual, where it used to live as a separate,
# independently-written recruit-pool-building step that never went through
# this script's edge-cleaning logic (including the WIND Q-quadrat fix above).
# that gap let 515 of 1,337 WIND "recruit" points here be spurious Q-quadrat
# plot-expansion artifacts (max diameter 1.82m), even after the fix above was
# already in place -- two separate copies of similar edge-trim code, only one
# of which had been fixed. moved here so there's exactly one place that
# builds a recruit pool and trims it to the real plot edge, using the same
# site_boundary logic (shared boundary from the full census footprint, not a
# self-referential one) as the tree/recruit pools above.
#
# builds the used-vs-available (clogit) recruitment design: each real recruit
# ("used", 1) matched against 5 random background points ("available", 0) in
# the same site, with NCI/conspecific/con-mycorrhizal neighborhood variables
# computed at every point. This is the CURRENT recruitment design (replacing
# the earlier grid/basal-area approach, which had a species-identity confound).
# Output: recruit_used_available_NCI_source_env.csv, read by
# Recruit_Models_08_11_26.R.

set.seed(123)

n_available <- 5
edge_buffer <- 20
filter_radii <- c(5, 10, 15, 20)
source_inner <- 10
source_outer <- 30
source_outer_sens <- 50

################################################################################
############################ LOAD FILES ########################################
################################################################################

hal_all  <- read.csv(file.path(code_individual_dir, "hal.all.final.csv"))
hf_all   <- read.csv(file.path(code_individual_dir, "hf.all.final.csv"))
ldw_all  <- read.csv(file.path(code_individual_dir, "ldw.all.final.csv"))
scbi_all <- read.csv(file.path(code_individual_dir, "scbi.all.final.csv"))
serc_all <- read.csv(file.path(code_individual_dir, "serc.all.final.csv"))
wab_all  <- read.csv(file.path(code_individual_dir, "wab.all.final.csv"))
wind_all <- read.csv(file.path(code_individual_dir, "wind.all.final.csv"))
ty_all   <- read.csv(file.path(code_individual_dir, "ty.all.final.csv"))

# hf_swamp_points.csv is computed above (line ~1029) from hf.all, not an
# external input -- reading it bare (from output_dir, where it's freshly
# written) rather than from raw_dir.
hf.swamp <- read.csv(file.path(code_individual_dir, "hf_swamp_points.csv"))

################################################################################
############################ CLEAN SITE FILES ##################################
################################################################################

clean_site_file <- function(dat, site_name) {
  
  if (!"site" %in% names(dat)) {
    if ("site.x" %in% names(dat)) {
      dat$site <- dat$site.x
    } else if ("site.y" %in% names(dat)) {
      dat$site <- dat$site.y
    } else {
      dat$site <- site_name
    }
  }
  
  dat %>%
    mutate(
      site = trimws(tolower(as.character(site))),
      site = ifelse(site %in% c("ty", "tyson"), "tyson", site),
      site = ifelse(is.na(site) | site == "", site_name, site),
      spp = tolower(as.character(spp)),
      stemID = as.character(stemID),
      quadrat = as.character(quadrat),
      x = suppressWarnings(as.numeric(x)),
      y = suppressWarnings(as.numeric(y)),
      dbh1 = suppressWarnings(as.numeric(dbh1)),
      dbh2 = suppressWarnings(as.numeric(dbh2)),
      ba1 = suppressWarnings(as.numeric(ba1)),
      alive1 = as.logical(alive1),
      rec = suppressWarnings(as.numeric(rec)),
      myco = trimws(toupper(as.character(myco))),
      growth_form = as.character(growth_form)
    )
}

hal_all  <- clean_site_file(hal_all,  "hal")
hf_all   <- clean_site_file(hf_all,   "hf")
ldw_all  <- clean_site_file(ldw_all,  "ldw")
scbi_all <- clean_site_file(scbi_all, "scbi")
serc_all <- clean_site_file(serc_all, "serc")
wab_all  <- clean_site_file(wab_all,  "wab")
wind_all <- clean_site_file(wind_all, "wind")
ty_all   <- clean_site_file(ty_all,   "tyson")

all_stems <- bind_rows(
  hal_all, hf_all, ldw_all, scbi_all,
  serc_all, wab_all, wind_all, ty_all
)

################################################################################
############################ MAKE USED POINTS ##################################
################################################################################
# HAL's exclusions (subplot_exclude, exclude_hal_subplots()) are set up near
# the top of the script.

used_points <- all_stems %>%
  filter(
    growth_form == "tree",
    rec == 1,
    myco %in% c("AM", "ECM"),
    !is.na(x), !is.na(y),
    !is.na(spp),
    # WIND's Q-quadrats are a plot expansion added between census 1 and 2
    # with no census-1 baseline -- same exclusion as 04_Edge_Filtering_And_Merge.R
    !(site == "wind" & grepl("^Q", quadrat))
  ) %>%
  transmute(
    used = 1,
    match_id = paste(site, stemID, sep = "_"),
    point_id = paste0(match_id, "_used"),
    site,
    quadrat,
    candidate_stemID = stemID,
    candidate_spp = spp,
    candidate_myco = myco,
    x,
    y,
    recruit_dbh2 = dbh2
  )

################################################################################
############################ BUFFER USED POINTS ################################
################################################################################
# Uses the SAME shared site_boundary table and exclude_*/trim_to_boundary()
# functions defined near the top of this script -- not a separate
# buffer_rect_points()/site_boundary implementation. used_points already
# excludes WIND's Q-quadrats at the filter step above, so wind_used just
# needs the ordinary rectangular trim here.

hal_used <- exclude_hal_subplots(used_points %>% filter(site == "hal"))
hf_used  <- used_points %>% filter(site == "hf") %>%
  trim_to_boundary("hf", site_boundary, edge_buffer) %>%
  exclude_hf_swamp(edge_buffer)

used_points_buffered <- bind_rows(
  hal_used,
  hf_used,
  used_points %>% filter(site == "ldw")  %>% trim_to_boundary("ldw",  site_boundary, edge_buffer),
  used_points %>% filter(site == "scbi") %>% trim_to_boundary("scbi", site_boundary, edge_buffer),
  used_points %>% filter(site == "serc") %>% trim_to_boundary("serc", site_boundary, edge_buffer),
  used_points %>% filter(site == "wab")  %>% trim_to_boundary("wab",  site_boundary, edge_buffer),
  used_points %>% filter(site == "wind") %>% trim_to_boundary("wind", site_boundary, edge_buffer),
  used_points %>% filter(site == "tyson") %>% trim_to_boundary("tyson", site_boundary, edge_buffer)
)

################################################################################
############################ SITE WINDOWS ######################################
################################################################################

site_windows <- used_points_buffered %>%
  group_by(site) %>%
  summarise(
    x_min = min(x, na.rm = TRUE),
    x_max = max(x, na.rm = TRUE),
    y_min = min(y, na.rm = TRUE),
    y_max = max(y, na.rm = TRUE),
    .groups = "drop"
  )

################################################################################
############################ QUADRAT BOUNDS ####################################
################################################################################

quadrat_bounds <- all_stems %>%
  filter(
    !is.na(site),
    !is.na(quadrat),
    !is.na(x),
    !is.na(y)
  ) %>%
  group_by(site, quadrat) %>%
  summarise(
    x_min = min(x, na.rm = TRUE),
    x_max = max(x, na.rm = TRUE),
    y_min = min(y, na.rm = TRUE),
    y_max = max(y, na.rm = TRUE),
    .groups = "drop"
  )

assign_quadrat <- function(site_i, x_i, y_i) {
  
  qb <- quadrat_bounds %>%
    filter(
      site == site_i,
      x_i >= x_min,
      x_i <= x_max,
      y_i >= y_min,
      y_i <= y_max
    )
  
  if (nrow(qb) == 0) {
    return(NA_character_)
  }
  
  qb$quadrat[1]
}

################################################################################
############################ MAKE AVAILABLE POINTS #############################
################################################################################

make_available_for_recruit <- function(row, n_available = 5) {
  
  sw <- site_windows %>%
    filter(site == row$site)
  
  if (nrow(sw) == 0) return(data.frame())
  
  xs <- runif(n_available, sw$x_min, sw$x_max)
  ys <- runif(n_available, sw$y_min, sw$y_max)
  
  quads <- map2_chr(
    xs,
    ys,
    ~ assign_quadrat(row$site, .x, .y)
  )
  
  data.frame(
    used = 0,
    match_id = row$match_id,
    point_id = paste0(row$match_id, "_avail_", seq_len(n_available)),
    site = row$site,
    quadrat = quads,
    candidate_stemID = row$candidate_stemID,
    candidate_spp = row$candidate_spp,
    candidate_myco = row$candidate_myco,
    x = xs,
    y = ys,
    recruit_dbh2 = NA_real_
  )
}

available_points <- used_points_buffered %>%
  split(seq_len(nrow(.))) %>%
  map_dfr(~ make_available_for_recruit(.x, n_available = n_available)) %>%
  filter(!is.na(quadrat))

# Same shared exclusion functions as everywhere else in this script, so
# available points are drawn from the same domain a real recruit could
# actually appear in -- otherwise a random point can land somewhere (HAL's
# lake-adjacent subplots, HF's swamp, WIND's Q-quadrat plot-expansion strip
# with no census-1 baseline) that no real recruit point would ever pass
# through. Needed even though used_points_buffered is already correctly
# bounded: assign_quadrat() looks up against quadrat_bounds (built from
# all_stems, which still has Q-quadrat entries), so a handful of sampled
# points right near the boundary can still get labelled with a Q-quadrat.
available_points <- available_points %>%
  exclude_hal_subplots() %>%
  exclude_wind_Q()

available_points_hf    <- exclude_hf_swamp(available_points %>% filter(site == "hf"), edge_buffer)
available_points_other <- available_points %>% filter(site != "hf")
available_points <- bind_rows(available_points_other, available_points_hf)

################################################################################
############################ ADULT NEIGHBORS ###################################
################################################################################

adult_neighbors <- all_stems %>%
  filter(
    growth_form == "tree",
    alive1 == TRUE,
    myco %in% c("AM", "ECM"),
    !is.na(x), !is.na(y),
    !is.na(spp),
    !is.na(dbh1),
    dbh1 > 0
  ) %>%
  mutate(
    ba1_use = ifelse(is.na(ba1), pi * (dbh1 / 2)^2, ba1)
  )

################################################################################
########################### NCI + SOURCE FUNCTION ##############################
################################################################################

calc_filter_source <- function(focals, neighbors) {
  
  out <- vector("list", nrow(focals))
  
  for (i in seq_len(nrow(focals))) {
    
    focal <- focals[i, ]
    
    pass <- neighbors[
      neighbors$site == focal$site &
        neighbors$x >= focal$x - source_outer_sens &
        neighbors$x <= focal$x + source_outer_sens &
        neighbors$y >= focal$y - source_outer_sens &
        neighbors$y <= focal$y + source_outer_sens,
    ]
    
    if (nrow(pass) > 0) {
      pass$dis <- sqrt((pass$x - focal$x)^2 + (pass$y - focal$y)^2)
      pass <- pass %>% filter(dis > 0.01)
    } else {
      pass$dis <- numeric(0)
    }
    
    source_10_30 <- pass %>% filter(dis > source_inner, dis <= source_outer)
    source_10_50 <- pass %>% filter(dis > source_inner, dis <= source_outer_sens)

    # multi-radius NCI: `pass` already contains every neighbor out to
    # source_outer_sens (50m), well past the largest radius needed (20m),
    # with distance already computed -- so adding radii here is just more
    # summation over an already-found neighbor set, not a repeated spatial
    # search. mirrors the tree-level data's NCI.5/10/15/20 columns, which
    # this used-available design didn't have until it moved here from
    # Code_individual (only the single 10m version carried over at first).
    radius_stats <- lapply(filter_radii, function(r) {
      local_r <- pass %>% filter(dis <= r)

      NCI_r <- sum(local_r$dbh1^nci_alpha / local_r$dis^nci_beta, na.rm = TRUE)

      conmycNCI_r <- sum(
        local_r$dbh1[local_r$myco == focal$candidate_myco]^nci_alpha /
          local_r$dis[local_r$myco == focal$candidate_myco]^nci_beta,
        na.rm = TRUE
      )

      conspNCI_r <- sum(
        local_r$dbh1[local_r$spp == focal$candidate_spp]^nci_alpha /
          local_r$dis[local_r$spp == focal$candidate_spp]^nci_beta,
        na.rm = TRUE
      )

      cmhsNCI_r <- sum(
        local_r$dbh1[
          local_r$spp != focal$candidate_spp &
            local_r$myco == focal$candidate_myco
        ]^nci_alpha /
          local_r$dis[
            local_r$spp != focal$candidate_spp &
              local_r$myco == focal$candidate_myco
          ]^nci_beta,
        na.rm = TRUE
      )

      df <- data.frame(NCI_r, conmycNCI_r, conspNCI_r, cmhsNCI_r,
                        heteromycoNCI_r = NCI_r - conmycNCI_r,
                        n_adult_neighbors_r = nrow(local_r))
      names(df) <- paste0(c("NCI.", "conmycNCI.", "conspNCI.", "cmhsNCI.", "heteromycoNCI.", "n_adult_neighbors_"), r)
      df
    })
    radius_wide <- do.call(cbind, radius_stats)

    source_consp_ba_10_30 <- sum(
      source_10_30$ba1_use[source_10_30$spp == focal$candidate_spp],
      na.rm = TRUE
    )
    
    source_consp_stems_10_30 <- sum(
      source_10_30$spp == focal$candidate_spp,
      na.rm = TRUE
    )
    
    source_consp_ba_10_50 <- sum(
      source_10_50$ba1_use[source_10_50$spp == focal$candidate_spp],
      na.rm = TRUE
    )
    
    source_consp_stems_10_50 <- sum(
      source_10_50$spp == focal$candidate_spp,
      na.rm = TRUE
    )
    
    out[[i]] <- cbind(
      data.frame(
        used = focal$used,
        match_id = focal$match_id,
        point_id = focal$point_id,
        site = focal$site,
        quadrat = focal$quadrat,
        candidate_stemID = focal$candidate_stemID,
        candidate_spp = focal$candidate_spp,
        candidate_myco = focal$candidate_myco,
        x = focal$x,
        y = focal$y,
        recruit_dbh2 = focal$recruit_dbh2
      ),
      radius_wide,
      data.frame(
        source_consp_ba_10_30 = source_consp_ba_10_30,
        source_consp_stems_10_30 = source_consp_stems_10_30,
        source_consp_ba_10_50 = source_consp_ba_10_50,
        source_consp_stems_10_50 = source_consp_stems_10_50
      )
    )
  }
  
  bind_rows(out)
}

################################################################################
############################ CALCULATE USED / AVAILABLE ########################
################################################################################

used_nci_source <- calc_filter_source(
  used_points_buffered,
  adult_neighbors
)

available_nci_source <- calc_filter_source(
  available_points,
  adult_neighbors
)

################################################################################
############################ COMBINE ###########################################
################################################################################

used_available_dat <- bind_rows(
  used_nci_source,
  available_nci_source
)

################################################################################
############################ REMOVE UNDEFINED POINTS ###########################
################################################################################

used_available_dat <- used_available_dat %>%
  filter(n_adult_neighbors_10 > 0)

################################################################################
############################ ENVIRONMENT MERGE #################################
################################################################################

if (file.exists(file.path(env_dir, "env_all_standardized.csv"))) {

  envi_within <- read.csv(file.path(env_dir, "env_all_standardized.csv")) %>%
    mutate(
      site = trimws(tolower(as.character(site))),
      site = ifelse(site %in% c("ty", "tyson"), "tyson", site),
      quadrat = as.character(quadrat)
    ) %>%
    rename_with(
      .fn = ~ paste0("env_", .x),
      .cols = -c(site, quadrat)
    )
  
  used_available_dat <- used_available_dat %>%
    left_join(envi_within, by = c("site", "quadrat"))
}

if (file.exists(file.path(raw_dir, "envi_sites_pc.csv"))) {

  envi_sites <- read.csv(file.path(raw_dir, "envi_sites_pc.csv")) %>%
    mutate(
      site = trimws(tolower(as.character(site))),
      site = ifelse(site %in% c("ty", "tyson"), "tyson", site)
    ) %>%
    select(-any_of(c("PC1", "PC2", "PC3"))) %>% # not used in any model/figure
    rename_with(
      .fn = ~ paste0("site_", .x),
      .cols = -site
    )
  
  used_available_dat <- used_available_dat %>%
    left_join(envi_sites, by = "site")
}

################################################################################
############################ FILL MISSING WITHIN-SITE ENV #######################
################################################################################

# fill_site_env() is already defined near the top of this script and reused
# here -- same fallback (only use the site-level value when the real,
# quadrat-level one is actually missing). matters here specifically because
# WIND is missing env_slope for ~7% of its points (DEM kriging failures), HAL
# is missing a handful of points, and HF has no within-site pH at all -- all
# of which would otherwise silently drop out of any model filtering on
# !is.na(env_pH)/!is.na(env_elevation)/!is.na(env_slope).

used_available_dat <- fill_site_env(used_available_dat)

################################################################################
############################ SAVE ##############################################
################################################################################

write.csv(
  used_nci_source,
  "recruit_used_points_NCI_source.csv",
  row.names = FALSE
)

write.csv(
  available_nci_source,
  "recruit_available_points_NCI_source.csv",
  row.names = FALSE
)

write.csv(
  used_available_dat,
  "recruit_used_available_NCI_source_env.csv",
  row.names = FALSE
)

################################################################################
############################ CHECKS ############################################
################################################################################

ua_checks <- used_available_dat %>%
  group_by(site, used) %>%
  summarise(
    n = n(),
    n_AM = sum(candidate_myco == "AM", na.rm = TRUE),
    n_ECM = sum(candidate_myco == "ECM", na.rm = TRUE),
    n_missing_quadrat = sum(is.na(quadrat)),
    n_zero_neighbors = sum(n_adult_neighbors_10 == 0, na.rm = TRUE),
    med_NCI10 = median(NCI.10, na.rm = TRUE),
    med_conmyc = median(conmycNCI.10, na.rm = TRUE),
    med_consp = median(conspNCI.10, na.rm = TRUE),
    med_cmhs = median(cmhsNCI.10, na.rm = TRUE),
    med_source_consp_stems_10_30 = median(source_consp_stems_10_30, na.rm = TRUE),
    med_source_consp_ba_10_30 = median(source_consp_ba_10_30, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  ua_checks,
  "recruit_used_available_NCI_source_env_checks.csv",
  row.names = FALSE
)

print(ua_checks)

################################################################################
############################ MATCH SET CHECKS ##################################
################################################################################

match_checks <- used_available_dat %>%
  count(match_id, used) %>%
  tidyr::pivot_wider(
    names_from = used,
    values_from = n,
    values_fill = 0,
    names_prefix = "used_"
  ) %>%
  mutate(
    good_match = used_1 == 1 & used_0 >= 1
  )

print(table(match_checks$good_match))

write.csv(
  match_checks,
  "recruit_used_available_match_checks.csv",
  row.names = FALSE
)

## file to use --- recruit_used_available_NCI_source_env.csv

dim(used_nci_source)
