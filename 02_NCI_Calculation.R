# Author: Carina Berlingeri
# Purpose: cleans up the raw ForestGEO census data, assigns each species its
# mycorrhizal type, collapses multi-stem trees down to one row per tree, and
# calculates NCI (neighborhood crowding) for every tree at each site

# Functions:
# 1) NCI_phylo --> for each tree, finds all neighbors within a radius and sums
#    up their crowding (dbh^2/distance^2), split overall + by conmyc/consp/
#    con-mycorrhizal-heterospecific/clade
# 2) recruit_neighborhood --> counts how many AM/EcM/conspecific recruits are
#    within a radius of each focal tree
# 3) make_nci_mrg --> trims NCI_phylo's output down to stemID + the NCI columns
#    and labels them by radius, so different radii can be merged together
# 4) clear_site --> wipes the site-specific objects out of memory before
#    moving on to the next site

# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
raw_dir    <- file.path(project_root, "data", "raw")
output_dir <- file.path(project_root, "data", "pipeline_outputs", "01_Code_individual")
species_dir <- file.path(project_root, "data", "pipeline_outputs", "00_Species_Phylo")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

# NCI functional form: dbh^nci_alpha / distance^nci_beta. main analysis uses
# 2/2 -- change these to 1/1 (and the matching ones in
# 04_Edge_Filtering_And_Merge.R's calc_filter_source()) and rerun both
# scripts to reproduce the alpha=1/beta=1 sensitivity check in
# 07_Sensitivity_Analyses.R.
nci_alpha <- 2
nci_beta  <- 2

# Packages used 
library(data.table)
library(dplyr)
library(stringr)
library(data.table)
library(lubridate)

############################################
# functions used for every site
# main NCI function
# adapted code from Dan Johnson 
############################################

NCI_phylo <- function(data, radius) {
  nci.stem   <- rep(NA_character_, nrow(data))
  NCI        <- rep(NA_real_, nrow(data))
  conmycNCI  <- rep(NA_real_, nrow(data))
  conspNCI   <- rep(NA_real_, nrow(data))
  cmhsNCI    <- rep(NA_real_, nrow(data))
  angioNCI   <- rep(NA_real_, nrow(data))
  gymnoNCI   <- rep(NA_real_, nrow(data))
  sameCladeNCI <- rep(NA_real_, nrow(data))
  diffCladeNCI <- rep(NA_real_, nrow(data))
  
  for (i in 1:nrow(data)) {
    focal <- data[i, ]
    nci.stem[i] <- focal$stemID
    
    pass <- data
    pass <- pass[
      pass$x >= (data$x[i] - radius) & pass$x <= (data$x[i] + radius) &
        pass$y >= (data$y[i] - radius) & pass$y <= (data$y[i] + radius),
    ]
    
    dis <- sqrt((pass$x - data$x[i])^2 + (pass$y - data$y[i])^2)
    
    neighbs <- data.frame(
      stemID = pass$stemID,
      myco = pass$myco,
      spp = pass$spp,
      major_clade = pass$major_clade,
      dbh = pass$dbh1,
      dis = dis,
      stringsAsFactors = FALSE
    )
    
    neighbs_use <- neighbs[
      neighbs$dis <= radius &
        neighbs$dis > 0.01 &
        !is.na(neighbs$dbh),
    ]
    
    NCI[i] <- sum((neighbs_use$dbh^nci_alpha / neighbs_use$dis^nci_beta), na.rm = TRUE)

    neighbs.conmyc <- neighbs_use[neighbs_use$myco == focal$myco, ]
    conmycNCI[i] <- sum((neighbs.conmyc$dbh^nci_alpha / neighbs.conmyc$dis^nci_beta), na.rm = TRUE)

    neighbs.conspp <- neighbs_use[neighbs_use$spp == focal$spp, ]
    conspNCI[i] <- sum((neighbs.conspp$dbh^nci_alpha / neighbs.conspp$dis^nci_beta), na.rm = TRUE)

    neighbs.cmhs <- neighbs_use[
      neighbs_use$spp != focal$spp & neighbs_use$myco == focal$myco,
    ]
    cmhsNCI[i] <- sum((neighbs.cmhs$dbh^nci_alpha / neighbs.cmhs$dis^nci_beta), na.rm = TRUE)

    neighbs.angio <- neighbs_use[neighbs_use$major_clade == "angiosperm", ]
    angioNCI[i] <- sum((neighbs.angio$dbh^nci_alpha / neighbs.angio$dis^nci_beta), na.rm = TRUE)

    neighbs.gymno <- neighbs_use[neighbs_use$major_clade == "gymnosperm", ]
    gymnoNCI[i] <- sum((neighbs.gymno$dbh^nci_alpha / neighbs.gymno$dis^nci_beta), na.rm = TRUE)

    neighbs.same <- neighbs_use[neighbs_use$major_clade == focal$major_clade, ]
    sameCladeNCI[i] <- sum((neighbs.same$dbh^nci_alpha / neighbs.same$dis^nci_beta), na.rm = TRUE)

    neighbs.diff <- neighbs_use[neighbs_use$major_clade != focal$major_clade, ]
    diffCladeNCI[i] <- sum((neighbs.diff$dbh^nci_alpha / neighbs.diff$dis^nci_beta), na.rm = TRUE)
  }
  
  output <- cbind(
    data,
    nci.stem,
    NCI,
    conmycNCI,
    conspNCI,
    cmhsNCI,
    angioNCI,
    gymnoNCI,
    sameCladeNCI,
    diffCladeNCI
  )
  
  return(output)
}

 
recruit_neighborhood <- function(focals, all_data, radius) {
  
  recruit_total <- rep(0, nrow(focals))
  recruit_AM <- rep(0, nrow(focals))
  recruit_ECM <- rep(0, nrow(focals))
  recruit_consp <- rep(0, nrow(focals))
  
  for(i in 1:nrow(focals)) {
    
    focal <- focals[i, ]
    
    pass <- all_data[
      all_data$x >= focal$x - radius &
        all_data$x <= focal$x + radius &
        all_data$y >= focal$y - radius &
        all_data$y <= focal$y + radius,
    ]
    
    dis <- sqrt((pass$x - focal$x)^2 + (pass$y - focal$y)^2)
    
    neighbs <- pass %>%
      mutate(dis = dis) %>%
      filter(
        dis <= radius,
        dis > 0.01,
        rec == 1
      )
    
    recruit_total[i] <- nrow(neighbs)
    recruit_AM[i] <- sum(neighbs$myco == "AM", na.rm = TRUE)
    recruit_ECM[i] <- sum(neighbs$myco == "ECM", na.rm = TRUE)
    recruit_consp[i] <- sum(neighbs$spp == focal$spp, na.rm = TRUE)
  }
  
  output <- data.frame(
    stemID = focals$stemID,
    recruit_total = recruit_total,
    recruit_AM = recruit_AM,
    recruit_ECM = recruit_ECM,
    recruit_consp = recruit_consp
  )
  
  return(output)
}

make_nci_mrg <- function(nci_output, radius) {
  out <- nci_output[, c(
    "stemID","NCI","conmycNCI","conspNCI","cmhsNCI",
    "angioNCI","gymnoNCI","sameCladeNCI","diffCladeNCI"
  )]
  colnames(out) <- c(
    "stemID",
    paste0("NCI.", radius),
    paste0("conmycNCI.", radius),
    paste0("conspNCI.", radius),
    paste0("cmhsNCI.", radius),
    paste0("angioNCI.", radius),
    paste0("gymnoNCI.", radius),
    paste0("sameCladeNCI.", radius),
    paste0("diffCladeNCI.", radius)
  )
  return(out)
}

clear_site <- function() {
  keep <- c("NCI_phylo", "recruit_neighborhood", "make_nci_mrg", "clear_site", "raw_dir", "output_dir", "species_dir", "nci_alpha", "nci_beta")
  rm(list = setdiff(ls(envir = .GlobalEnv), keep), envir = .GlobalEnv)
  gc()
}

############################################## SITE: SCBI #########################################################

# loading df
scbi.dt1_raw <- read.table(file.path(raw_dir, "SCBI_ALL_STEM_1.txt"), header = TRUE, sep = "\t", fill = TRUE, stringsAsFactors = FALSE)
scbi.dt2_raw <- read.table(file.path(raw_dir, "SCBI_ALL_STEM_2.txt"), header = TRUE, sep = "\t", fill = TRUE, stringsAsFactors = FALSE)
species <- read.csv(file.path(species_dir, "site_spp_plus.csv")) # genera-level mycorrhizal identification from FungalRoot database

# checking candidate identifiers 
potential_ids <- c("Stem", "TreeID", "StemID", "StemTag")

# census 1
num_rows <- nrow(scbi.dt1_raw)
unique_counts <- sapply(scbi.dt1_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)
# census 2
num_rows <- nrow(scbi.dt2_raw)
unique_counts <- sapply(scbi.dt2_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

############################################
# clean raw census files
############################################

scbi.dt1_raw <- scbi.dt1_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(PX))),
    y   = suppressWarnings(as.numeric(str_trim(PY))),
    dbh = as.numeric(DBH)
  ) %>%
  filter(!is.na(x) & !is.na(y))

scbi.dt2_raw <- scbi.dt2_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(PX))),
    y   = suppressWarnings(as.numeric(str_trim(PY))),
    dbh = as.numeric(DBH)
  ) %>%
  filter(!is.na(x) & !is.na(y))

# coordinate check
sum(is.na(scbi.dt1_raw$x) | is.na(scbi.dt1_raw$y))
sum(is.na(scbi.dt2_raw$x) | is.na(scbi.dt2_raw$y))

############################################
# collapse multistems to one row per TreeID x Quadrat
############################################

scbi.dt1 <- scbi.dt1_raw %>%
  group_by(TreeID, Quadrat) %>%
  summarise(
    stemID  = paste(TreeID[1], Quadrat[1], sep = "_"),
    quadrat = Quadrat[1],
    spp     = first(Latin),
    x       = first(x),
    y       = first(y),
    date1   = ymd(first(Date)),
    status1 = first(Status),
    dbh1 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba1  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

scbi.dt2 <- scbi.dt2_raw %>%
  group_by(TreeID, Quadrat) %>%
  summarise(
    stemID  = paste(TreeID[1], Quadrat[1], sep = "_"),
    quadrat = Quadrat[1],
    spp     = first(Latin),
    x       = first(x),
    y       = first(y),
    date2   = ymd(first(Date)),
    status2 = first(Status),
    dbh2 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba2  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

############################################
# quick checks on collapse
############################################

summary(scbi.dt1$date1)
summary(scbi.dt2$date2)
sum(duplicated(paste(scbi.dt1_raw$TreeID, scbi.dt1_raw$Quadrat)))
sum(duplicated(paste(scbi.dt2_raw$TreeID, scbi.dt2_raw$Quadrat)))
nrow(scbi.dt1_raw) - nrow(scbi.dt1)
nrow(scbi.dt2_raw) - nrow(scbi.dt2)
anyDuplicated(scbi.dt1$stemID)
anyDuplicated(scbi.dt2$stemID)
sum((scbi.dt1_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(scbi.dt1$ba1, na.rm = TRUE)
sum((scbi.dt2_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(scbi.dt2$ba2, na.rm = TRUE)

# DBH check

cat("SCBI census 1 raw DBH:\n")
print(summary(scbi.dt1_raw$DBH)) # looks like its in mm

cat("SCBI census 2 raw DBH:\n")
print(summary(scbi.dt2_raw$DBH)) # also mm 

############################################
# merge census 1 and census 2
############################################

scbi.all <- full_join(scbi.dt1, scbi.dt2, by = "stemID") %>%
  mutate(
    spp     = coalesce(spp.x, spp.y),
    quadrat = coalesce(quadrat.x, quadrat.y),
    x       = coalesce(x.x, x.y),
    y       = coalesce(y.x, y.y)
  ) %>%
  dplyr::select(
    stemID, spp, quadrat, x, y,
    dbh1, ba1, status1,
    dbh2, ba2, status2, date1, date2
  ) %>%
  mutate(site = "SCBI")

sum(!is.na(scbi.all$dbh1) & !is.na(scbi.all$dbh2)) # trees that are alive in both census
sum(!is.na(scbi.all$dbh1) &  is.na(scbi.all$dbh2)) # dead trees? probably 0 because they used their codes properly will check 
sum( is.na(scbi.all$dbh1) & !is.na(scbi.all$dbh2)) # recruits?

############################################
# add mycorrhizal, species, angio/gymn
############################################

scbi.all$spp <- tolower(scbi.all$spp)
species_scbi <- subset(species, site == "SCBI")
species_scbi %>% count(site, spp) %>% filter(n > 1)
scbi.all <- merge(scbi.all, species_scbi, by = "spp", all.x = TRUE)

############################################
# handle dead / missing trees before growth
############################################

scbi.all %>% count(status1, sort = TRUE)
scbi.all %>% count(status2, sort = TRUE)

scbi.all <- scbi.all %>%
  mutate(
    dbh2 = ifelse(dbh2 == 0, NA, dbh2),
    ba2  = ifelse(dbh2 == 0, NA, ba2)
  )

scbi.all <- scbi.all %>%
  mutate(
    dbh2 = ifelse(status2 %in% c("stem dead", "missing"), NA, dbh2),
    ba2  = ifelse(status2 %in% c("stem dead", "missing"), NA, ba2)
  )

scbi.all <- scbi.all %>%
  mutate(
    alive1 = !status1 %in% c("stem dead", "missing", "dead") & !is.na(dbh1) & dbh1 > 0,
    alive2 = !status2 %in% c("stem dead", "missing") & !is.na(dbh2) & dbh2 > 0
  )

#########################################
# using exact dates
#########################################

scbi.all <- scbi.all %>%
  mutate(
    med_date1 = median(date1, na.rm = TRUE),
    med_date2 = median(date2, na.rm = TRUE)
  ) %>%
  mutate(
    date1 = if_else(is.na(date1), med_date1, date1),
    date2 = if_else(is.na(date2), med_date2, date2)
  ) %>%
  select(-med_date1, -med_date2)

scbi.all <- scbi.all %>%
  mutate(
    years_between = as.numeric(date2 - date1) / 365.25
  )

############################################
# calculate growth, recruitment, mortality
############################################

scbi.all <- scbi.all %>%
  mutate(
    mort = case_when(
      alive1 & !alive2 ~ 1,
      alive1 & alive2 ~ 0,
      TRUE ~ NA_real_
    ),
    rec = case_when(
      !alive1 & alive2 ~ 1,
      alive1 ~ 0,
      TRUE ~ NA_real_
    ),
    rgr = case_when(
      alive1 & alive2 & years_between > 0 ~
        (log(dbh2) - log(dbh1)) / years_between,
      TRUE ~ NA_real_
    )
  )

write.csv(scbi.all, "scbi.all.final.csv", row.names = FALSE)

#############
#Demo checks 
#############

sum(scbi.all$mort == 1, na.rm = TRUE)
sum(scbi.all$mort == 0, na.rm = TRUE)
sum(scbi.all$rec == 1, na.rm = TRUE)
summary(scbi.all$years_between)
sum(!is.na(scbi.all$rgr))

cat("SCBI merged dbh1 (census 1):\n")
print(summary(scbi.all$dbh1))

cat("SCBI merged dbh2 (census 2):\n")
print(summary(scbi.all$dbh2))

both_alive <- !is.na(scbi.all$dbh1) & !is.na(scbi.all$dbh2)
cat("trees that shrank between census 1 and 2:",
    sum(scbi.all$dbh2[both_alive] < scbi.all$dbh1[both_alive]),
    "out of", sum(both_alive), "\n")



################
# Tree vs shrub
################

scbi.tree <- scbi.all %>%
  filter(growth_form == "tree", alive1 == TRUE)

scbi.woody <- scbi.all %>%
  filter(growth_form %in% c("tree", "shrub"),
         alive1 == TRUE)

scbi.tree.recruit_pool <- scbi.all %>%
  filter(growth_form == "tree", rec == 1)

write.csv(scbi.tree.recruit_pool, "scbi.tree.recruit_pool.csv", row.names = FALSE)

# check for trees sitting at the exact same x,y -- NCI is distance-based, so an
# exact duplicate location would break the dis > 0.01 self-exclusion in NCI_phylo
sum(duplicated(paste(scbi.tree$x, scbi.tree$y)) | duplicated(paste(scbi.tree$x, scbi.tree$y), fromLast = TRUE))

scbi.tree$xy_dup_flagged <- duplicated(paste(scbi.tree$x, scbi.tree$y)) | duplicated(paste(scbi.tree$x, scbi.tree$y), fromLast = TRUE)
library(ggplot2)
ggplot(scbi.tree, aes(x = x, y = y, color = xy_dup_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() + theme_minimal() +
  labs(title = "SCBI: trees at a duplicate x,y coordinate (red)")

###########
# NCI 
##########

scbi.tree.5  <- NCI_phylo(scbi.tree, radius = 5)
scbi.tree.10 <- NCI_phylo(scbi.tree, radius = 10)
scbi.tree.15 <- NCI_phylo(scbi.tree, radius = 15)
scbi.tree.20 <- NCI_phylo(scbi.tree, radius = 20)

write.csv(scbi.tree.5,  "scbi.tree.nci.5.csv", row.names = FALSE)
write.csv(scbi.tree.10, "scbi.tree.nci.10.csv", row.names = FALSE)
write.csv(scbi.tree.15, "scbi.tree.nci.15.csv", row.names = FALSE)
write.csv(scbi.tree.20, "scbi.tree.nci.20.csv", row.names = FALSE)

# Recruitment 
scbi.recruit.10 <- recruit_neighborhood(
  focals = scbi.tree,
  all_data = scbi.tree.recruit_pool,
  radius = 10
) %>%
  rename(
    recruit_total.10 = recruit_total,
    recruit_AM.10 = recruit_AM,
    recruit_ECM.10 = recruit_ECM,
    recruit_consp.10 = recruit_consp
  )

scbi.5mrg  <- make_nci_mrg(scbi.tree.5, 5)
scbi.10mrg <- make_nci_mrg(scbi.tree.10, 10)
scbi.15mrg <- make_nci_mrg(scbi.tree.15, 15)
scbi.20mrg <- make_nci_mrg(scbi.tree.20, 20)

scbi.tree.final <- scbi.tree %>%
  left_join(scbi.5mrg,  by = "stemID") %>%
  left_join(scbi.10mrg, by = "stemID") %>%
  left_join(scbi.15mrg, by = "stemID") %>%
  left_join(scbi.20mrg, by = "stemID") %>%
  left_join(scbi.recruit.10, by = "stemID")

scbi.woody.10 <- NCI_phylo(scbi.woody, radius = 10)
write.csv(scbi.woody.10, "scbi.woody.nci.10.csv", row.names = FALSE)

scbi.woody.10mrg <- make_nci_mrg(scbi.woody.10, 10)

scbi.woody.final <- scbi.woody %>%
  left_join(scbi.woody.10mrg, by = "stemID")

# checks
sum(scbi.tree$rec == 1, na.rm = TRUE)
sum(scbi.tree$mort == 1, na.rm = TRUE)
nrow(scbi.tree)
sum(scbi.tree.final$rec == 1, na.rm = TRUE)
sum(scbi.tree.final$mort == 1, na.rm = TRUE)
nrow(scbi.tree.final)
summary(scbi.tree.final$recruit_total.10)
sum(scbi.tree.final$recruit_total.10 == 0, na.rm = TRUE)
sum(scbi.tree.final$recruit_AM.10 == 0, na.rm = TRUE)
sum(scbi.tree.final$recruit_ECM.10 == 0, na.rm = TRUE)
sum(scbi.tree.final$recruit_consp.10 == 0, na.rm = TRUE)
sum(scbi.tree.recruit_pool$rec == 1, na.rm = TRUE)
nrow(scbi.tree.recruit_pool)
sum(scbi.tree.final$rec == 1, na.rm = TRUE)
sum(scbi.tree.final$recruit_total.10 > 0, na.rm = TRUE)
max(scbi.tree.final$recruit_total.10, na.rm = TRUE)

# Adding in conmycorrhizal but heterospeific recruits
scbi.tree.final <- scbi.tree.final %>%
  mutate(
    recruit_cmhs.10 = case_when(
      myco == "AM"  ~ recruit_AM.10  - recruit_consp.10,
      myco == "ECM" ~ recruit_ECM.10 - recruit_consp.10,
      TRUE ~ NA_real_
    )
  )

write.csv(scbi.woody.final, "scbi.woody.final.csv", row.names = FALSE)
write.csv(scbi.tree.final, "scbi.tree.final.csv", row.names = FALSE)

clear_site()

############################################## SITE: LDW #########################################################

#loading df
load(file.path(raw_dir, "lillydickey.stem1.rdata"))
load(file.path(raw_dir, "lillydickey.stem2.rdata"))
species <- read.csv(file.path(species_dir, "site_spp_plus.csv"))

ldw.dt1_raw <- lillydickey.stem1 %>%
  filter(!grepl("P", status, ignore.case = TRUE)) # P means prior 

ldw.dt2_raw <- lillydickey.stem2 %>%
  filter(!grepl("P", status, ignore.case = TRUE))

potential_ids <- c("stemID", "treeID", "tag", "StemTag")

# census 1
num_rows <- nrow(ldw.dt1_raw )
unique_counts <- sapply(ldw.dt1_raw [, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

#census 2
num_rows <- nrow(ldw.dt2_raw )
unique_counts <- sapply(ldw.dt2_raw [, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

ldw.dt1_raw <- ldw.dt1_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(gx))),
    y   = suppressWarnings(as.numeric(str_trim(gy))),
    dbh = as.numeric(dbh)
  ) %>%
  filter(!is.na(x) & !is.na(y))

ldw.dt2_raw <- ldw.dt2_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(gx))),
    y   = suppressWarnings(as.numeric(str_trim(gy))),
    dbh = as.numeric(dbh)
  ) %>%
  filter(!is.na(x) & !is.na(y))

sum(is.na(ldw.dt1_raw$x) | is.na(ldw.dt1_raw$y))
sum(is.na(ldw.dt2_raw$x) | is.na(ldw.dt2_raw$y))

# DBH check

cat("LDW census 1 raw DBH:\n")
print(summary(ldw.dt1_raw$dbh))

cat("LDW census 2 raw DBH:\n")
print(summary(ldw.dt2_raw$dbh))

ldw.dt1 <- ldw.dt1_raw %>%
  group_by(treeID, quadrat) %>%
  summarise(
    stemID  = paste(treeID[1], quadrat[1], sep = "_"),
    quadrat = quadrat[1],
    spp     = first(sp),
    x       = first(x),
    y       = first(y),
    date1   = ymd(first(ExactDate)),
    status1 = first(DFstatus),
    dbh1 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba1  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

ldw.dt2 <- ldw.dt2_raw %>%
  group_by(treeID, quadrat) %>%
  summarise(
    stemID  = paste(treeID[1], quadrat[1], sep = "_"),
    quadrat = quadrat[1],
    spp     = first(sp),
    x       = first(x),
    y       = first(y),
    date2   = ymd(first(ExactDate)),
    status2 = first(DFstatus),
    dbh2 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba2  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

summary(ldw.dt1$date1)
summary(ldw.dt2$date2)
sum(duplicated(paste(ldw.dt1_raw$treeID, ldw.dt1_raw$quadrat)))
sum(duplicated(paste(ldw.dt2_raw$treeID, ldw.dt2_raw$quadrat)))
nrow(ldw.dt1_raw) - nrow(ldw.dt1)
nrow(ldw.dt2_raw) - nrow(ldw.dt2)
sum(duplicated(paste(ldw.dt1_raw$treeID, ldw.dt1_raw$quadrat))) == (nrow(ldw.dt1_raw) - nrow(ldw.dt1))
sum(duplicated(paste(ldw.dt2_raw$treeID, ldw.dt2_raw$quadrat))) == (nrow(ldw.dt2_raw) - nrow(ldw.dt2))
anyDuplicated(ldw.dt1$stemID)
anyDuplicated(ldw.dt2$stemID)
sum((ldw.dt1_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(ldw.dt1$ba1, na.rm = TRUE)
sum((ldw.dt2_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(ldw.dt2$ba2, na.rm = TRUE)

ldw.all <- full_join(ldw.dt1, ldw.dt2, by = "stemID") %>%
  mutate(
    spp     = coalesce(spp.x, spp.y),
    quadrat = coalesce(quadrat.x, quadrat.y),
    x       = coalesce(x.x, x.y),
    y       = coalesce(y.x, y.y)
  ) %>%
  dplyr::select(
    stemID, spp, quadrat, x, y,
    dbh1, ba1, status1,
    dbh2, ba2, status2, date1, date2
  ) %>%
  mutate(site = "ldw")

sum(!is.na(ldw.all$dbh1) & !is.na(ldw.all$dbh2))
sum(!is.na(ldw.all$dbh1) &  is.na(ldw.all$dbh2))
sum( is.na(ldw.all$dbh1) & !is.na(ldw.all$dbh2))

ldw.all$spp <- tolower(ldw.all$spp)
species_ldw <- subset(species, site == "LDW")
species_ldw %>% count(site, spp) %>% filter(n > 1)
ldw.all <- merge(ldw.all, species_ldw, by = "spp", all.x = TRUE)

ldw.all %>% count(status1, sort = TRUE)
ldw.all %>% count(status2, sort = TRUE)

ldw.all <- ldw.all %>%
  mutate(
    dbh2 = ifelse(dbh2 == 0, NA, dbh2),
    ba2  = ifelse(dbh2 == 0, NA, ba2)
  )

ldw.all <- ldw.all %>%
  mutate(
    dbh2 = ifelse(status2 %in% c("dead", "missing"), NA, dbh2),
    ba2  = ifelse(status2 %in% c("dead", "missing"), NA, ba2)
  )

ldw.all <- ldw.all %>%
  mutate(
    alive1 = !status1 %in% c("dead", "missing") & !is.na(dbh1) & dbh1 > 0,
    alive2 = !status2 %in% c("dead", "missing") & !is.na(dbh2) & dbh2 > 0
  )

ldw.all <- ldw.all %>%
  mutate(
    med_date1 = median(date1, na.rm = TRUE),
    med_date2 = median(date2, na.rm = TRUE)
  ) %>%
  mutate(
    date1 = if_else(is.na(date1), med_date1, date1),
    date2 = if_else(is.na(date2), med_date2, date2)
  ) %>%
  select(-med_date1, -med_date2)

ldw.all <- ldw.all %>%
  mutate(
    years_between = as.numeric(date2 - date1) / 365.25
  )

ldw.all <- ldw.all %>%
  mutate(
    mort = case_when(
      alive1 & !alive2 ~ 1,
      alive1 & alive2 ~ 0,
      TRUE ~ NA_real_
    ),
    rec = case_when(
      !alive1 & alive2 ~ 1,
      alive1 ~ 0,
      TRUE ~ NA_real_
    ),
    rgr = case_when(
      alive1 & alive2 & years_between > 0 ~
        (log(dbh2) - log(dbh1)) / years_between,
      TRUE ~ NA_real_
    )
  )

write.csv(ldw.all, "ldw.all.final.csv", row.names = FALSE)

sum(ldw.all$mort == 1, na.rm = TRUE)
sum(ldw.all$mort == 0, na.rm = TRUE)
sum(ldw.all$rec == 1, na.rm = TRUE)
summary(ldw.all$years_between)
sum(!is.na(ldw.all$rgr))

ldw.tree <- ldw.all %>%
  filter(growth_form == "tree", alive1 == TRUE)

ldw.woody <- ldw.all %>%
  filter(growth_form %in% c("tree", "shrub"),
         alive1 == TRUE)

ldw.tree.recruit_pool <- ldw.all %>%
  filter(growth_form == "tree", rec == 1)

write.csv(ldw.tree.recruit_pool, "ldw.tree.recruit_pool.csv", row.names = FALSE)

# check for trees sitting at the exact same x,y -- NCI is distance-based, so an
# exact duplicate location would break the dis > 0.01 self-exclusion in NCI_phylo
sum(duplicated(paste(ldw.tree$x, ldw.tree$y)) | duplicated(paste(ldw.tree$x, ldw.tree$y), fromLast = TRUE))

ldw.tree$xy_dup_flagged <- duplicated(paste(ldw.tree$x, ldw.tree$y)) | duplicated(paste(ldw.tree$x, ldw.tree$y), fromLast = TRUE)
library(ggplot2)
ggplot(ldw.tree, aes(x = x, y = y, color = xy_dup_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() + theme_minimal() +
  labs(title = "LDW: trees at a duplicate x,y coordinate (red)")

ldw.tree.5  <- NCI_phylo(ldw.tree, radius = 5)
ldw.tree.10 <- NCI_phylo(ldw.tree, radius = 10)
ldw.tree.15 <- NCI_phylo(ldw.tree, radius = 15)
ldw.tree.20 <- NCI_phylo(ldw.tree, radius = 20)

write.csv(ldw.tree.5,  "ldw.tree.nci.5.csv", row.names = FALSE)
write.csv(ldw.tree.10, "ldw.tree.nci.10.csv", row.names = FALSE)
write.csv(ldw.tree.15, "ldw.tree.nci.15.csv", row.names = FALSE)
write.csv(ldw.tree.20, "ldw.tree.nci.20.csv", row.names = FALSE)

ldw.recruit.10 <- recruit_neighborhood(
  focals = ldw.tree,
  all_data = ldw.tree.recruit_pool,
  radius = 10
) %>%
  rename(
    recruit_total.10 = recruit_total,
    recruit_AM.10 = recruit_AM,
    recruit_ECM.10 = recruit_ECM,
    recruit_consp.10 = recruit_consp
  )

ldw.5mrg  <- make_nci_mrg(ldw.tree.5, 5)
ldw.10mrg <- make_nci_mrg(ldw.tree.10, 10)
ldw.15mrg <- make_nci_mrg(ldw.tree.15, 15)
ldw.20mrg <- make_nci_mrg(ldw.tree.20, 20)

ldw.tree.final <- ldw.tree %>%
  left_join(ldw.5mrg,  by = "stemID") %>%
  left_join(ldw.10mrg, by = "stemID") %>%
  left_join(ldw.15mrg, by = "stemID") %>%
  left_join(ldw.20mrg, by = "stemID") %>%
  left_join(ldw.recruit.10, by = "stemID")

ldw.woody.10 <- NCI_phylo(ldw.woody, radius = 10)
write.csv(ldw.woody.10, "ldw.woody.nci.10.csv", row.names = FALSE)

ldw.woody.10mrg <- make_nci_mrg(ldw.woody.10, 10)

ldw.woody.final <- ldw.woody %>%
  left_join(ldw.woody.10mrg, by = "stemID")

sum(ldw.tree$rec == 1, na.rm = TRUE)
sum(ldw.tree$mort == 1, na.rm = TRUE)
nrow(ldw.tree)
sum(ldw.tree.final$rec == 1, na.rm = TRUE)
sum(ldw.tree.final$mort == 1, na.rm = TRUE)
nrow(ldw.tree.final)
summary(ldw.tree.final$recruit_total.10)
sum(ldw.tree.final$recruit_total.10 == 0, na.rm = TRUE)
sum(ldw.tree.final$recruit_AM.10 == 0, na.rm = TRUE)
sum(ldw.tree.final$recruit_ECM.10 == 0, na.rm = TRUE)
sum(ldw.tree.final$recruit_consp.10 == 0, na.rm = TRUE)
sum(ldw.tree.recruit_pool$rec == 1, na.rm = TRUE)
nrow(ldw.tree.recruit_pool)
sum(ldw.tree.final$rec == 1, na.rm = TRUE)
sum(ldw.tree.final$recruit_total.10 > 0, na.rm = TRUE)
max(ldw.tree.final$recruit_total.10, na.rm = TRUE)

ldw.tree.final <- ldw.tree.final %>%
  mutate(
    recruit_cmhs.10 = case_when(
      myco == "AM"  ~ recruit_AM.10  - recruit_consp.10,
      myco == "ECM" ~ recruit_ECM.10 - recruit_consp.10,
      TRUE ~ NA_real_
    )
  )

write.csv(ldw.woody.final, "ldw.woody.final.csv", row.names = FALSE)
write.csv(ldw.tree.final, "ldw.tree.final.csv", row.names = FALSE)

clear_site()

############################################## SITE: HF #########################################################

#loading df
hf.dt1_raw <- read.csv(file.path(raw_dir, "hf253-04-stems-2014.csv"))
hf.dt2_raw <- read.csv(file.path(raw_dir, "hf253-05-stems-2019.csv"))
species <- read.csv(file.path(species_dir, "site_spp_plus.csv"))

potential_ids <- c("tree.id", "stem.id", "stem.tag", "tag")
#census 1
num_rows <- nrow(hf.dt1_raw)
unique_counts <- sapply(hf.dt1_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)
#census 2
num_rows <- nrow(hf.dt2_raw)
unique_counts <- sapply(hf.dt2_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

hf.dt1_raw <- hf.dt1_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(gx))),
    y   = suppressWarnings(as.numeric(str_trim(gy))),
    dbh = as.numeric(dbh)
  ) %>%
  filter(!is.na(x) & !is.na(y))

hf.dt2_raw <- hf.dt2_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(gx))),
    y   = suppressWarnings(as.numeric(str_trim(gy))),
    dbh = as.numeric(dbh)
  ) %>%
  filter(!is.na(x) & !is.na(y))

sum(is.na(hf.dt1_raw$x) | is.na(hf.dt1_raw$y))
sum(is.na(hf.dt2_raw$x) | is.na(hf.dt2_raw$y))


# DBH check

cat("HF census 1 raw DBH:\n")
print(summary(hf.dt1_raw$dbh)) # looks like its in mm

cat("HF census 2 raw DBH:\n")
print(summary(hf.dt2_raw$dbh)) # also mm 

hf.dt1_raw <- hf.dt1_raw %>%
  mutate(dbh = as.numeric(dbh) * 10)

hf.dt2_raw <- hf.dt2_raw %>%
  mutate(dbh = as.numeric(dbh) * 10)

hf.dt1 <- hf.dt1_raw %>%
  group_by(tree.id, quadrat) %>%
  summarise(
    stemID  = paste(tree.id[1], quadrat[1], sep = "_"),
    quadrat = quadrat[1],
    spp     = first(sp),
    x       = first(x),
    y       = first(y),
    date1   = ymd(first(exact.date)),
    status1 = first(status),
    dbh1 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba1  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

hf.dt2 <- hf.dt2_raw %>%
  group_by(tree.id, quadrat) %>%
  summarise(
    stemID  = paste(tree.id[1], quadrat[1], sep = "_"),
    quadrat = quadrat[1],
    spp     = first(sp),
    x       = first(x),
    y       = first(y),
    status2 = first(status),
    date2   = ymd(first(exact.date)),
    dbh2 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba2  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

summary(hf.dt1$date1)
summary(hf.dt2$date2)
sum(duplicated(paste(hf.dt1_raw$tree.id, hf.dt1_raw$quadrat)))
sum(duplicated(paste(hf.dt2_raw$tree.id, hf.dt2_raw$quadrat)))
nrow(hf.dt1_raw) - nrow(hf.dt1)
nrow(hf.dt2_raw) - nrow(hf.dt2)
sum(duplicated(paste(hf.dt1_raw$tree.id, hf.dt1_raw$quadrat))) == (nrow(hf.dt1_raw) - nrow(hf.dt1))
sum(duplicated(paste(hf.dt2_raw$tree.id, hf.dt2_raw$quadrat))) == (nrow(hf.dt2_raw) - nrow(hf.dt2))
anyDuplicated(hf.dt1$stemID)
anyDuplicated(hf.dt2$stemID)
sum((hf.dt1_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(hf.dt1$ba1, na.rm = TRUE)
sum((hf.dt2_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(hf.dt2$ba2, na.rm = TRUE)

hf.all <- full_join(hf.dt1, hf.dt2, by = "stemID") %>%
  mutate(
    spp     = coalesce(spp.x, spp.y),
    quadrat = coalesce(quadrat.x, quadrat.y),
    x       = coalesce(x.x, x.y),
    y       = coalesce(y.x, y.y)
  ) %>%
  dplyr::select(
    stemID, spp, quadrat, x, y,
    dbh1, ba1, status1,
    dbh2, ba2, status2, date1, date2
  ) %>%
  mutate(site = "hf")

sum(!is.na(hf.all$dbh1) & !is.na(hf.all$dbh2))
sum(!is.na(hf.all$dbh1) &  is.na(hf.all$dbh2))
sum( is.na(hf.all$dbh1) & !is.na(hf.all$dbh2))

hf.all$spp <- tolower(hf.all$spp)
species_hf <- subset(species, site == "HF")
species_hf %>% count(site, spp) %>% filter(n > 1)
hf.all <- merge(hf.all, species_hf, by = "spp", all.x = TRUE)

hf.all %>% count(status1, sort = TRUE)
hf.all %>% count(status2, sort = TRUE)

hf.all <- hf.all %>%
  mutate(
    dbh2 = ifelse(dbh2 == 0, NA, dbh2),
    ba2  = ifelse(dbh2 == 0, NA, ba2)
  )

hf.all <- hf.all %>%
  mutate(
    dbh2 = ifelse(status2 %in% c("D"), NA, dbh2),
    ba2  = ifelse(status2 %in% c("D"), NA, ba2)
  )

hf.all <- hf.all %>%
  mutate(
    alive1 = !status1 %in% c("D") & !is.na(dbh1) & dbh1 > 0,
    alive2 = !status2 %in% c("D") & !is.na(dbh2) & dbh2 > 0
  )

hf.all <- hf.all %>%
  mutate(
    med_date1 = median(date1, na.rm = TRUE),
    med_date2 = median(date2, na.rm = TRUE)
  ) %>%
  mutate(
    date1 = if_else(is.na(date1), med_date1, date1),
    date2 = if_else(is.na(date2), med_date2, date2)
  ) %>%
  select(-med_date1, -med_date2)

hf.all <- hf.all %>%
  mutate(
    years_between = as.numeric(date2 - date1) / 365.25
  )

hf.all <- hf.all %>%
  mutate(
    mort = case_when(
      alive1 & !alive2 ~ 1,
      alive1 & alive2 ~ 0,
      TRUE ~ NA_real_
    ),
    rec = case_when(
      !alive1 & alive2 ~ 1,
      alive1 ~ 0,
      TRUE ~ NA_real_
    ),
    rgr = case_when(
      alive1 & alive2 & years_between > 0 ~
        (log(dbh2) - log(dbh1)) / years_between,
      TRUE ~ NA_real_
    )
  )

sum(hf.all$mort == 1, na.rm = TRUE)
sum(hf.all$mort == 0, na.rm = TRUE)
sum(hf.all$rec == 1, na.rm = TRUE)
summary(hf.all$years_between)
sum(!is.na(hf.all$rgr))

# visualize swamp candidates before filtering -- confirms most form one dense
# cluster, with a handful of scattered points elsewhere that aren't really swamp
hf.all$swamp_flagged <- is.na(hf.all$status2)

library(ggplot2)
ggplot(hf.all, aes(x = x, y = y, color = swamp_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() +
  theme_minimal()

# real swamp should be a cluster of NA status2 points, not one-offs -- an
# isolated NA here and there is probably just a death or tag mismatch, not
# swamp. so group candidates into 20m cells and count how many other
# candidates land in the same cell -- a real swamp patch will have tons of
# candidates packed into the same cells, random missing trees won't.
# checked this against the real data: cutoff of 5 keeps ~18,583 clustered
# points and only drops 6 scattered ones, and anything from 3-10 gives the
# same result, so 5 isn't a sensitive choice.
swamp_grid_size <- 20
swamp_min_cluster_size <- 5

hf.swamp_candidates <- hf.all %>%
  filter(is.na(status2)) %>%
  dplyr::select(stemID, x, y) %>%
  mutate(
    grid_x = round(x / swamp_grid_size),
    grid_y = round(y / swamp_grid_size)
  )

swamp_grid_counts <- hf.swamp_candidates %>%
  count(grid_x, grid_y, name = "n_in_cell")

hf.swamp_candidates <- hf.swamp_candidates %>%
  left_join(swamp_grid_counts, by = c("grid_x", "grid_y"))

cat("swamp candidates:", nrow(hf.swamp_candidates), "\n")
cat("kept as real swamp (cell has", swamp_min_cluster_size, "+ candidates):",
    sum(hf.swamp_candidates$n_in_cell >= swamp_min_cluster_size), "\n")
cat("dropped as isolated, probably not swamp:",
    sum(hf.swamp_candidates$n_in_cell < swamp_min_cluster_size), "\n")

hf.swamp <- hf.swamp_candidates %>%
  filter(n_in_cell >= swamp_min_cluster_size) %>%
  dplyr::select(stemID, x, y)

write.csv(hf.swamp, "hf_swamp_points.csv", row.names = FALSE)

hf.all <- hf.all %>%
  filter(!is.na(status2))

write.csv(hf.all, "hf.all.final.csv", row.names = FALSE)

hf.tree <- hf.all %>%
  filter(growth_form == "tree", alive1 == TRUE)

hf.woody <- hf.all %>%
  filter(growth_form %in% c("tree", "shrub"),
         alive1 == TRUE)

hf.tree.recruit_pool <- hf.all %>%
  filter(growth_form == "tree", rec == 1)

write.csv(hf.tree.recruit_pool, "hf.tree.recruit_pool.csv", row.names = FALSE)

# check for trees sitting at the exact same x,y -- NCI is distance-based, so an
# exact duplicate location would break the dis > 0.01 self-exclusion in NCI_phylo
sum(duplicated(paste(hf.tree$x, hf.tree$y)) | duplicated(paste(hf.tree$x, hf.tree$y), fromLast = TRUE))

hf.tree$xy_dup_flagged <- duplicated(paste(hf.tree$x, hf.tree$y)) | duplicated(paste(hf.tree$x, hf.tree$y), fromLast = TRUE)
library(ggplot2)
ggplot(hf.tree, aes(x = x, y = y, color = xy_dup_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() + theme_minimal() +
  labs(title = "HF: trees at a duplicate x,y coordinate (red)")

hf.tree.5  <- NCI_phylo(hf.tree, radius = 5)
hf.tree.10 <- NCI_phylo(hf.tree, radius = 10)
hf.tree.15 <- NCI_phylo(hf.tree, radius = 15)
hf.tree.20 <- NCI_phylo(hf.tree, radius = 20)

write.csv(hf.tree.5,  "hf.tree.nci.5.csv", row.names = FALSE)
write.csv(hf.tree.10, "hf.tree.nci.10.csv", row.names = FALSE)
write.csv(hf.tree.15, "hf.tree.nci.15.csv", row.names = FALSE)
write.csv(hf.tree.20, "hf.tree.nci.20.csv", row.names = FALSE)

hf.recruit.10 <- recruit_neighborhood(
  focals = hf.tree,
  all_data = hf.tree.recruit_pool,
  radius = 10
) %>%
  rename(
    recruit_total.10 = recruit_total,
    recruit_AM.10 = recruit_AM,
    recruit_ECM.10 = recruit_ECM,
    recruit_consp.10 = recruit_consp
  )

hf.5mrg  <- make_nci_mrg(hf.tree.5, 5)
hf.10mrg <- make_nci_mrg(hf.tree.10, 10)
hf.15mrg <- make_nci_mrg(hf.tree.15, 15)
hf.20mrg <- make_nci_mrg(hf.tree.20, 20)

hf.tree.final <- hf.tree %>%
  left_join(hf.5mrg,  by = "stemID") %>%
  left_join(hf.10mrg, by = "stemID") %>%
  left_join(hf.15mrg, by = "stemID") %>%
  left_join(hf.20mrg, by = "stemID") %>%
  left_join(hf.recruit.10, by = "stemID")

hf.woody.10 <- NCI_phylo(hf.woody, radius = 10)
write.csv(hf.woody.10, "hf.woody.nci.10.csv", row.names = FALSE)
hf.woody.10mrg <- make_nci_mrg(hf.woody.10, 10)

hf.woody.final <- hf.woody %>%
  left_join(hf.woody.10mrg, by = "stemID")

sum(hf.tree$rec == 1, na.rm = TRUE)
sum(hf.tree$mort == 1, na.rm = TRUE)
nrow(hf.tree)
sum(hf.tree.final$rec == 1, na.rm = TRUE)
sum(hf.tree.final$mort == 1, na.rm = TRUE)
nrow(hf.tree.final)
summary(hf.tree.final$recruit_total.10)
sum(hf.tree.final$recruit_total.10 == 0, na.rm = TRUE)
sum(hf.tree.final$recruit_AM.10 == 0, na.rm = TRUE)
sum(hf.tree.final$recruit_ECM.10 == 0, na.rm = TRUE)
sum(hf.tree.final$recruit_consp.10 == 0, na.rm = TRUE)
sum(hf.tree.recruit_pool$rec == 1, na.rm = TRUE)
nrow(hf.tree.recruit_pool)
sum(hf.tree.final$rec == 1, na.rm = TRUE)
sum(hf.tree.final$recruit_total.10 > 0, na.rm = TRUE)
max(hf.tree.final$recruit_total.10, na.rm = TRUE)

hf.tree.final <- hf.tree.final %>%
  mutate(
    recruit_cmhs.10 = case_when(
      myco == "AM"  ~ recruit_AM.10  - recruit_consp.10,
      myco == "ECM" ~ recruit_ECM.10 - recruit_consp.10,
      TRUE ~ NA_real_
    )
  )

write.csv(hf.woody.final, "hf.woody.final.csv", row.names = FALSE)
write.csv(hf.tree.final, "hf.tree.final.csv", row.names = FALSE)

clear_site()

############################################## SITE: SERC #########################################################

serc.dt2_raw <- read.table(file.path(raw_dir, "SERC_2_ALL STEMS.txt"), header = TRUE, sep = "\t", fill = TRUE)
serc.dt1_raw <- read.table(file.path(raw_dir, "SERC_1_ALL_STEM.txt"), header = TRUE, sep = "\t", fill = TRUE)
species <- read.csv(file.path(species_dir, "site_spp_plus.csv"))

potential_ids <- c("Stem", "TreeID", "StemID", "StemTag", "Tag")
num_rows <- nrow(serc.dt2_raw)
unique_counts <- sapply(serc.dt2_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

serc.dt1_raw <- serc.dt1_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(PX))),
    y   = suppressWarnings(as.numeric(str_trim(PY))),
    dbh = as.numeric(DBH)
  ) %>%
  filter(!is.na(x) & !is.na(y))

serc.dt2_raw <- serc.dt2_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(PX))),
    y   = suppressWarnings(as.numeric(str_trim(PY))),
    dbh = as.numeric(DBH)
  ) %>%
  filter(!is.na(x) & !is.na(y))

sum(is.na(serc.dt1_raw$x) | is.na(serc.dt1_raw$y))
sum(is.na(serc.dt2_raw$x) | is.na(serc.dt2_raw$y))

# DBH check (before x10 conversion)

cat("SERC census 1 raw DBH:\n")
print(summary(serc.dt1_raw$dbh))

cat("SERC census 2 raw DBH:\n")
print(summary(serc.dt2_raw$dbh))

serc.dt1_raw <- serc.dt1_raw %>%
  mutate(dbh = as.numeric(dbh) * 10)

serc.dt2_raw <- serc.dt2_raw %>%
  mutate(dbh = as.numeric(dbh) * 10)

serc.dt1 <- serc.dt1_raw %>%
  group_by(TreeID, Quadrat) %>%
  summarise(
    stemID  = paste(TreeID[1], Quadrat[1], sep = "_"),
    quadrat = Quadrat[1],
    spp     = first(Latin),
    x       = first(x),
    y       = first(y),
    status1 = first(Status),
    date1   = ymd(first(Date)),
    dbh1 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba1  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

serc.dt2 <- serc.dt2_raw %>%
  group_by(TreeID, Quadrat) %>%
  summarise(
    stemID  = paste(TreeID[1], Quadrat[1], sep = "_"),
    quadrat = Quadrat[1],
    spp     = first(Latin),
    x       = first(x),
    y       = first(y),
    status2 = first(Status),
    date2   = ymd(first(Date)),
    dbh2 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba2  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

summary(serc.dt1$date1)
summary(serc.dt2$date2)
sum(duplicated(paste(serc.dt1_raw$TreeID, serc.dt1_raw$Quadrat)))
sum(duplicated(paste(serc.dt2_raw$TreeID, serc.dt2_raw$Quadrat)))
nrow(serc.dt1_raw) - nrow(serc.dt1)
nrow(serc.dt2_raw) - nrow(serc.dt2)
sum(duplicated(paste(serc.dt1_raw$TreeID, serc.dt1_raw$Quadrat))) == (nrow(serc.dt1_raw) - nrow(serc.dt1))
sum(duplicated(paste(serc.dt2_raw$TreeID, serc.dt2_raw$Quadrat))) == (nrow(serc.dt2_raw) - nrow(serc.dt2))
anyDuplicated(serc.dt1$stemID)
anyDuplicated(serc.dt2$stemID)
sum((serc.dt1_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(serc.dt1$ba1, na.rm = TRUE)
sum((serc.dt2_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(serc.dt2$ba2, na.rm = TRUE)

serc.all <- full_join(serc.dt1, serc.dt2, by = "stemID") %>%
  mutate(
    spp     = coalesce(spp.x, spp.y),
    quadrat = coalesce(quadrat.x, quadrat.y),
    x       = coalesce(x.x, x.y),
    y       = coalesce(y.x, y.y)
  ) %>%
  dplyr::select(
    stemID, spp, quadrat, x, y,
    dbh1, ba1, status1,
    dbh2, ba2, status2, date1, date2
  ) %>%
  mutate(site = "serc")

sum(!is.na(serc.all$dbh1) & !is.na(serc.all$dbh2))
sum(!is.na(serc.all$dbh1) &  is.na(serc.all$dbh2))
sum( is.na(serc.all$dbh1) & !is.na(serc.all$dbh2))

serc.all$spp <- tolower(serc.all$spp)
species_serc <- subset(species, site == "SERC")
species_serc %>% count(site, spp) %>% filter(n > 1)
serc.all <- merge(serc.all, species_serc, by = "spp", all.x = TRUE)

serc.all %>% count(status1, sort = TRUE)
serc.all %>% count(status2, sort = TRUE)

serc.all <- serc.all %>%
  mutate(
    dbh2 = ifelse(dbh2 == 0, NA, dbh2),
    ba2  = ifelse(dbh2 == 0, NA, ba2)
  )

serc.all <- serc.all %>%
  mutate(
    dbh2 = ifelse(status2 %in% c("stem dead", "dead"), NA, dbh2),
    ba2  = ifelse(status2 %in% c("stem dead", "dead"), NA, ba2)
  )

serc.all <- serc.all %>%
  mutate(
    alive1 = !status1 %in% c("stem dead", "dead") & !is.na(dbh1) & dbh1 > 0,
    alive2 = !status2 %in% c("stem dead", "dead") & !is.na(dbh2) & dbh2 > 0
  )

serc.all <- serc.all %>%
  mutate(
    med_date1 = median(date1, na.rm = TRUE),
    med_date2 = median(date2, na.rm = TRUE)
  ) %>%
  mutate(
    date1 = if_else(is.na(date1), med_date1, date1),
    date2 = if_else(is.na(date2), med_date2, date2)
  ) %>%
  select(-med_date1, -med_date2)

serc.all <- serc.all %>%
  mutate(
    years_between = as.numeric(date2 - date1) / 365.25
  )

serc.all <- serc.all %>%
  mutate(
    mort = case_when(
      alive1 & !alive2 ~ 1,
      alive1 & alive2 ~ 0,
      TRUE ~ NA_real_
    ),
    rec = case_when(
      !alive1 & alive2 ~ 1,
      alive1 ~ 0,
      TRUE ~ NA_real_
    ),
    rgr = case_when(
      alive1 & alive2 & years_between > 0 ~
        (log(dbh2) - log(dbh1)) / years_between,
      TRUE ~ NA_real_
    )
  )

write.csv(serc.all, "serc.all.final.csv", row.names = FALSE)

sum(serc.all$mort == 1, na.rm = TRUE)
sum(serc.all$mort == 0, na.rm = TRUE)
sum(serc.all$rec == 1, na.rm = TRUE)
summary(serc.all$years_between)
sum(!is.na(serc.all$rgr))

serc.tree <- serc.all %>%
  filter(growth_form == "tree", alive1 == TRUE)

serc.woody <- serc.all %>%
  filter(growth_form %in% c("tree", "shrub"),
         alive1 == TRUE)

serc.tree.recruit_pool <- serc.all %>%
  filter(growth_form == "tree", rec == 1)

write.csv(serc.tree.recruit_pool, "serc.tree.recruit_pool.csv", row.names = FALSE)

# check for trees sitting at the exact same x,y -- NCI is distance-based, so an
# exact duplicate location would break the dis > 0.01 self-exclusion in NCI_phylo
sum(duplicated(paste(serc.tree$x, serc.tree$y)) | duplicated(paste(serc.tree$x, serc.tree$y), fromLast = TRUE))

serc.tree$xy_dup_flagged <- duplicated(paste(serc.tree$x, serc.tree$y)) | duplicated(paste(serc.tree$x, serc.tree$y), fromLast = TRUE)
library(ggplot2)
ggplot(serc.tree, aes(x = x, y = y, color = xy_dup_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() + theme_minimal() +
  labs(title = "SERC: trees at a duplicate x,y coordinate (red)")

serc.tree.5  <- NCI_phylo(serc.tree, radius = 5)
serc.tree.10 <- NCI_phylo(serc.tree, radius = 10)
serc.tree.15 <- NCI_phylo(serc.tree, radius = 15)
serc.tree.20 <- NCI_phylo(serc.tree, radius = 20)

write.csv(serc.tree.5,  "serc.tree.nci.5.csv", row.names = FALSE)
write.csv(serc.tree.10, "serc.tree.nci.10.csv", row.names = FALSE)
write.csv(serc.tree.15, "serc.tree.nci.15.csv", row.names = FALSE)
write.csv(serc.tree.20, "serc.tree.nci.20.csv", row.names = FALSE)

serc.recruit.10 <- recruit_neighborhood(
  focals = serc.tree,
  all_data = serc.tree.recruit_pool,
  radius = 10
) %>%
  rename(
    recruit_total.10 = recruit_total,
    recruit_AM.10 = recruit_AM,
    recruit_ECM.10 = recruit_ECM,
    recruit_consp.10 = recruit_consp
  )

serc.5mrg  <- make_nci_mrg(serc.tree.5, 5)
serc.10mrg <- make_nci_mrg(serc.tree.10, 10)
serc.15mrg <- make_nci_mrg(serc.tree.15, 15)
serc.20mrg <- make_nci_mrg(serc.tree.20, 20)

serc.tree.final <- serc.tree %>%
  left_join(serc.5mrg,  by = "stemID") %>%
  left_join(serc.10mrg, by = "stemID") %>%
  left_join(serc.15mrg, by = "stemID") %>%
  left_join(serc.20mrg, by = "stemID") %>%
  left_join(serc.recruit.10, by = "stemID")

serc.woody.10 <- NCI_phylo(serc.woody, radius = 10)
write.csv(serc.woody.10, "serc.woody.nci.10.csv", row.names = FALSE)
serc.woody.10mrg <- make_nci_mrg(serc.woody.10, 10)

serc.woody.final <- serc.woody %>%
  left_join(serc.woody.10mrg, by = "stemID")

sum(serc.tree$rec == 1, na.rm = TRUE)
sum(serc.tree$mort == 1, na.rm = TRUE)
nrow(serc.tree)
sum(serc.tree.final$rec == 1, na.rm = TRUE)
sum(serc.tree.final$mort == 1, na.rm = TRUE)
nrow(serc.tree.final)
summary(serc.tree.final$recruit_total.10)
sum(serc.tree.final$recruit_total.10 == 0, na.rm = TRUE)
sum(serc.tree.final$recruit_AM.10 == 0, na.rm = TRUE)
sum(serc.tree.final$recruit_ECM.10 == 0, na.rm = TRUE)
sum(serc.tree.final$recruit_consp.10 == 0, na.rm = TRUE)
sum(serc.tree.recruit_pool$rec == 1, na.rm = TRUE)
nrow(serc.tree.recruit_pool)
sum(serc.tree.final$rec == 1, na.rm = TRUE)
sum(serc.tree.final$recruit_total.10 > 0, na.rm = TRUE)
max(serc.tree.final$recruit_total.10, na.rm = TRUE)

serc.tree.final <- serc.tree.final %>%
  mutate(
    recruit_cmhs.10 = case_when(
      myco == "AM"  ~ recruit_AM.10  - recruit_consp.10,
      myco == "ECM" ~ recruit_ECM.10 - recruit_consp.10,
      TRUE ~ NA_real_
    )
  )

write.csv(serc.woody.final, "serc.woody.final.csv", row.names = FALSE)
write.csv(serc.tree.final, "serc.tree.final.csv", row.names = FALSE)

clear_site()

############################################## SITE: WIND #########################################################

#loading df
wind.dt1_raw <- read.csv(file.path(raw_dir, "wr_census.csv"))
wind.dt2_raw <- read.csv(file.path(raw_dir, "wr_census2.csv"))
species <- read.csv(file.path(species_dir, "site_spp_plus.csv")) 

wind.dt1_raw <- wind.dt1_raw %>%
  filter(!(
    (is.na(STEM_TAG) | trimws(STEM_TAG) == "") &
      (is.na(TREE_TAG) | trimws(TREE_TAG) == "") &
      (is.na(DBH)      | trimws(as.character(DBH)) == "")
  ))

wind.dt2_raw <- wind.dt2_raw %>%
  filter(!(
    (is.na(STEM_TAG) | trimws(STEM_TAG) == "") &
      (is.na(TREE_TAG) | trimws(TREE_TAG) == "") &
      (is.na(DBH)      | trimws(as.character(DBH)) == "")
  ))

potential_ids <- c("STEM_TAG", "TREE_TAG")
num_rows <- nrow(wind.dt2_raw)
unique_counts <- sapply(wind.dt2_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

wind.dt1_raw <- wind.dt1_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(UTM_X))),
    y   = suppressWarnings(as.numeric(str_trim(UTM_Y))),
    dbh = as.numeric(DBH)
  ) %>%
  filter(!is.na(x) & !is.na(y))

wind.dt2_raw <- wind.dt2_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(UTM_X))),
    y   = suppressWarnings(as.numeric(str_trim(UTM_Y))),
    dbh = as.numeric(DBH)
  ) %>%
  filter(!is.na(x) & !is.na(y))

sum(is.na(wind.dt1_raw$x) | is.na(wind.dt1_raw$y))
sum(is.na(wind.dt2_raw$x) | is.na(wind.dt2_raw$y))

# DBH check (before x10 conversion)

cat("WIND census 1 raw DBH:\n")
print(summary(wind.dt1_raw$dbh))

cat("WIND census 2 raw DBH:\n")
print(summary(wind.dt2_raw$dbh))

wind.dt1_raw <- wind.dt1_raw %>%
  mutate(dbh = as.numeric(DBH) * 10)

wind.dt2_raw <- wind.dt2_raw %>%
  mutate(dbh = as.numeric(DBH) * 10)

wind.dt1 <- wind.dt1_raw %>%
  group_by(TREE_TAG, QUADRAT) %>%
  summarise(
    stemID  = paste(TREE_TAG[1], QUADRAT[1], sep = "_"),
    quadrat = QUADRAT[1],
    spp     = first(SPECIES),
    x       = first(x),
    y       = first(y),
    status1 = first(CTFS_DA),
    date1   = mdy(first(DATE)),
    dbh1 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba1  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

wind.dt2 <- wind.dt2_raw %>%
  group_by(TREE_TAG, QUADRAT) %>%
  summarise(
    stemID  = paste(TREE_TAG[1], QUADRAT[1], sep = "_"),
    quadrat = QUADRAT[1],
    spp     = first(SPECIES),
    x       = first(x),
    y       = first(y),
    date2   = mdy(first(DATE)),
    status2 = first(CTFS_DA),
    dbh2 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba2  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

summary(wind.dt1$date1)
summary(wind.dt2$date2)
sum(duplicated(paste(wind.dt1_raw$TREE_TAG, wind.dt1_raw$QUADRAT)))
sum(duplicated(paste(wind.dt2_raw$TREE_TAG, wind.dt2_raw$QUADRAT)))
nrow(wind.dt1_raw) - nrow(wind.dt1)
nrow(wind.dt2_raw) - nrow(wind.dt2)
sum(duplicated(paste(wind.dt1_raw$TREE_TAG, wind.dt1_raw$QUADRAT))) == (nrow(wind.dt1_raw) - nrow(wind.dt1))
sum(duplicated(paste(wind.dt2_raw$TREE_TAG, wind.dt2_raw$QUADRAT))) == (nrow(wind.dt2_raw) - nrow(wind.dt2))
anyDuplicated(wind.dt1$stemID)
anyDuplicated(wind.dt2$stemID)
sum((wind.dt1_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(wind.dt1$ba1, na.rm = TRUE)
sum((wind.dt2_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(wind.dt2$ba2, na.rm = TRUE)

wind.all <- full_join(wind.dt1, wind.dt2, by = "stemID") %>%
  mutate(
    spp     = coalesce(spp.x, spp.y),
    quadrat = coalesce(quadrat.x, quadrat.y),
    x       = coalesce(x.x, x.y),
    y       = coalesce(y.x, y.y)
  ) %>%
  dplyr::select(
    stemID, spp, quadrat, x, y,
    dbh1, ba1, status1,
    dbh2, ba2, status2, date1, date2
  ) %>%
  mutate(site = "wind")

sum(!is.na(wind.all$dbh1) & !is.na(wind.all$dbh2))
sum(!is.na(wind.all$dbh1) &  is.na(wind.all$dbh2))
sum( is.na(wind.all$dbh1) & !is.na(wind.all$dbh2))

wind.all$spp <- tolower(wind.all$spp)
species_wind <- subset(species, site == "WIND")
species_wind %>% count(site, spp) %>% filter(n > 1)
wind.all <- merge(wind.all, species_wind, by = "spp", all.x = TRUE)

wind.all %>% count(status1, sort = TRUE)
wind.all %>% count(status2, sort = TRUE)

wind.all <- wind.all %>%
  mutate(
    dbh2 = ifelse(dbh2 == 0, NA, dbh2),
    ba2  = ifelse(dbh2 == 0, NA, ba2)
  )

wind.all <- wind.all %>%
  mutate(
    dbh2 = ifelse(status2 %in% c("D"), NA, dbh2),
    ba2  = ifelse(status2 %in% c("D"), NA, ba2)
  )

wind.all <- wind.all %>%
  mutate(
    alive1 = !status1 %in% c("D") & !is.na(dbh1) & dbh1 > 0,
    alive2 = !status2 %in% c("D") & !is.na(dbh2) & dbh2 > 0
  )

wind.all <- wind.all %>%
  mutate(
    med_date1 = median(date1, na.rm = TRUE),
    med_date2 = median(date2, na.rm = TRUE)
  ) %>%
  mutate(
    date1 = if_else(is.na(date1), med_date1, date1),
    date2 = if_else(is.na(date2), med_date2, date2)
  ) %>%
  select(-med_date1, -med_date2)

wind.all <- wind.all %>%
  mutate(
    years_between = as.numeric(date2 - date1) / 365.25
  )

wind.all <- wind.all %>%
  mutate(
    mort = case_when(
      alive1 & !alive2 ~ 1,
      alive1 & alive2 ~ 0,
      TRUE ~ NA_real_
    ),
    rec = case_when(
      !alive1 & alive2 ~ 1,
      alive1 ~ 0,
      TRUE ~ NA_real_
    ),
    rgr = case_when(
      alive1 & alive2 & years_between > 0 ~
        (log(dbh2) - log(dbh1)) / years_between,
      TRUE ~ NA_real_
    )
  )

write.csv(wind.all, "wind.all.final.csv", row.names = FALSE)

sum(wind.all$mort == 1, na.rm = TRUE)
sum(wind.all$mort == 0, na.rm = TRUE)
sum(wind.all$rec == 1, na.rm = TRUE)
summary(wind.all$years_between)
sum(!is.na(wind.all$rgr))

wind.tree <- wind.all %>%
  filter(growth_form == "tree", alive1 == TRUE)

wind.woody <- wind.all %>%
  filter(growth_form %in% c("tree", "shrub"),
         alive1 == TRUE)

wind.tree.recruit_pool <- wind.all %>%
  filter(growth_form == "tree", rec == 1)

write.csv(wind.tree.recruit_pool, "wind.tree.recruit_pool.csv", row.names = FALSE)

# check for trees sitting at the exact same x,y -- NCI is distance-based, so an
# exact duplicate location would break the dis > 0.01 self-exclusion in NCI_phylo
sum(duplicated(paste(wind.tree$x, wind.tree$y)) | duplicated(paste(wind.tree$x, wind.tree$y), fromLast = TRUE))

wind.tree$xy_dup_flagged <- duplicated(paste(wind.tree$x, wind.tree$y)) | duplicated(paste(wind.tree$x, wind.tree$y), fromLast = TRUE)
library(ggplot2)
ggplot(wind.tree, aes(x = x, y = y, color = xy_dup_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() + theme_minimal() +
  labs(title = "WIND: trees at a duplicate x,y coordinate (red)")

wind.tree.5  <- NCI_phylo(wind.tree, radius = 5)
wind.tree.10 <- NCI_phylo(wind.tree, radius = 10)
wind.tree.15 <- NCI_phylo(wind.tree, radius = 15)
wind.tree.20 <- NCI_phylo(wind.tree, radius = 20)

write.csv(wind.tree.5,  "wind.tree.nci.5.csv", row.names = FALSE)
write.csv(wind.tree.10, "wind.tree.nci.10.csv", row.names = FALSE)
write.csv(wind.tree.15, "wind.tree.nci.15.csv", row.names = FALSE)
write.csv(wind.tree.20, "wind.tree.nci.20.csv", row.names = FALSE)

wind.recruit.10 <- recruit_neighborhood(
  focals = wind.tree,
  all_data = wind.tree.recruit_pool,
  radius = 10
) %>%
  rename(
    recruit_total.10 = recruit_total,
    recruit_AM.10 = recruit_AM,
    recruit_ECM.10 = recruit_ECM,
    recruit_consp.10 = recruit_consp
  )

wind.5mrg  <- make_nci_mrg(wind.tree.5, 5)
wind.10mrg <- make_nci_mrg(wind.tree.10, 10)
wind.15mrg <- make_nci_mrg(wind.tree.15, 15)
wind.20mrg <- make_nci_mrg(wind.tree.20, 20)

wind.tree.final <- wind.tree %>%
  left_join(wind.5mrg,  by = "stemID") %>%
  left_join(wind.10mrg, by = "stemID") %>%
  left_join(wind.15mrg, by = "stemID") %>%
  left_join(wind.20mrg, by = "stemID") %>%
  left_join(wind.recruit.10, by = "stemID")

wind.woody.10 <- NCI_phylo(wind.woody, radius = 10)
write.csv(wind.woody.10, "wind.woody.nci.10.csv", row.names = FALSE)
wind.woody.10mrg <- make_nci_mrg(wind.woody.10, 10)

wind.woody.final <- wind.woody %>%
  left_join(wind.woody.10mrg, by = "stemID")

sum(wind.tree$rec == 1, na.rm = TRUE)
sum(wind.tree$mort == 1, na.rm = TRUE)
nrow(wind.tree)
sum(wind.tree.final$rec == 1, na.rm = TRUE)
sum(wind.tree.final$mort == 1, na.rm = TRUE)
nrow(wind.tree.final)
summary(wind.tree.final$recruit_total.10)
sum(wind.tree.final$recruit_total.10 == 0, na.rm = TRUE)
sum(wind.tree.final$recruit_AM.10 == 0, na.rm = TRUE)
sum(wind.tree.final$recruit_ECM.10 == 0, na.rm = TRUE)
sum(wind.tree.final$recruit_consp.10 == 0, na.rm = TRUE)
sum(wind.tree.recruit_pool$rec == 1, na.rm = TRUE)
nrow(wind.tree.recruit_pool)
sum(wind.tree.final$rec == 1, na.rm = TRUE)
sum(wind.tree.final$recruit_total.10 > 0, na.rm = TRUE)
max(wind.tree.final$recruit_total.10, na.rm = TRUE)

wind.tree.final <- wind.tree.final %>%
  mutate(
    recruit_cmhs.10 = case_when(
      myco == "AM"  ~ recruit_AM.10  - recruit_consp.10,
      myco == "ECM" ~ recruit_ECM.10 - recruit_consp.10,
      TRUE ~ NA_real_
    )
  )

write.csv(wind.woody.final, "wind.woody.final.csv", row.names = FALSE)
write.csv(wind.tree.final, "wind.tree.final.csv", row.names = FALSE)

clear_site()

############################################## SITE: WABIKON #########################################################

#loading df
df <- read.csv(file.path(raw_dir, "Wabikon_ctfs_Jan2024.csv"))

wab.dt1_raw <- df %>%
  filter(CensusID == "WAB2", status != "P")

wab.dt2_raw <- df %>%
  filter(CensusID == "WAB3", status != "P")

species <- read.csv(file.path(species_dir, "site_spp_plus.csv"))

potential_ids <- c("StemID", "treeID", "tag", "StemTag", "MeasureID")
num_rows <- nrow(wab.dt1_raw)
unique_counts <- sapply(wab.dt1_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

wab.dt1_raw <- wab.dt1_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(gx))),
    y   = suppressWarnings(as.numeric(str_trim(gy))),
    dbh = as.numeric(dbh)
  ) %>%
  filter(!is.na(x) & !is.na(y))

wab.dt2_raw <- wab.dt2_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(gx))),
    y   = suppressWarnings(as.numeric(str_trim(gy))),
    dbh = as.numeric(dbh)
  ) %>%
  filter(!is.na(x) & !is.na(y))

sum(is.na(wab.dt1_raw$x) | is.na(wab.dt1_raw$y))
sum(is.na(wab.dt2_raw$x) | is.na(wab.dt2_raw$y))

# DBH check

cat("WABIKON census 1 raw DBH:\n")
print(summary(wab.dt1_raw$dbh))

cat("WABIKON census 2 raw DBH:\n")
print(summary(wab.dt2_raw$dbh))

wab.dt1_raw <- wab.dt1_raw %>%
  mutate(
    ExactDate = str_trim(ExactDate),
    date1 = ymd(ExactDate)
  )

wab.dt2_raw <- wab.dt2_raw %>%
  mutate(
    ExactDate = str_trim(ExactDate),
    date2 = ymd(ExactDate)
  )

wab.dt1 <- wab.dt1_raw %>%
  group_by(tag, quadrat) %>%
  summarise(
    stemID  = paste(tag[1], quadrat[1], sep = "_"),
    quadrat = quadrat[1],
    spp     = first(sp),
    x       = first(x),
    y       = first(y),
    date1   = first(date1),
    status1 = first(status),
    dbh1 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba1  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

wab.dt2 <- wab.dt2_raw %>%
  group_by(tag, quadrat) %>%
  summarise(
    stemID  = paste(tag[1], quadrat[1], sep = "_"),
    quadrat = quadrat[1],
    spp     = first(sp),
    x       = first(x),
    y       = first(y),
    date2   = first(date2),
    status2 = first(status),
    dbh2 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba2  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

summary(wab.dt1$date1)
summary(wab.dt2$date2)
sum(duplicated(paste(wab.dt1_raw$tag, wab.dt1_raw$quadrat)))
sum(duplicated(paste(wab.dt2_raw$tag, wab.dt2_raw$quadrat)))
nrow(wab.dt1_raw) - nrow(wab.dt1)
nrow(wab.dt2_raw) - nrow(wab.dt2)
sum(duplicated(paste(wab.dt1_raw$tag, wab.dt1_raw$quadrat))) == (nrow(wab.dt1_raw) - nrow(wab.dt1))
sum(duplicated(paste(wab.dt2_raw$tag, wab.dt2_raw$quadrat))) == (nrow(wab.dt2_raw) - nrow(wab.dt2))
anyDuplicated(wab.dt1$stemID)
anyDuplicated(wab.dt2$stemID)
sum((wab.dt1_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(wab.dt1$ba1, na.rm = TRUE)
sum((wab.dt2_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(wab.dt2$ba2, na.rm = TRUE)

wab.all <- full_join(wab.dt1, wab.dt2, by = "stemID") %>%
  mutate(
    spp     = coalesce(spp.x, spp.y),
    quadrat = coalesce(quadrat.x, quadrat.y),
    x       = coalesce(x.x, x.y),
    y       = coalesce(y.x, y.y)
  ) %>%
  dplyr::select(
    stemID, spp, quadrat, x, y,
    dbh1, ba1, status1,
    dbh2, ba2, status2, date1, date2
  ) %>%
  mutate(site = "wab")

anyDuplicated(wab.all$stemID)
sum(!is.na(wab.all$dbh1) & !is.na(wab.all$dbh2))
sum(!is.na(wab.all$dbh1) &  is.na(wab.all$dbh2))
sum( is.na(wab.all$dbh1) & !is.na(wab.all$dbh2))

wab.all$spp <- tolower(wab.all$spp)
species_wab <- subset(species, site == "WAB")
species_wab %>% count(site, spp) %>% filter(n > 1)
wab.all <- merge(wab.all, species_wab, by = "spp", all.x = TRUE)

wab.all %>% count(status1, sort = TRUE)
wab.all %>% count(status2, sort = TRUE)

wab.all <- wab.all[!is.na(wab.all$stemID),]

wab.all <- wab.all %>%
  mutate(
    dbh2 = ifelse(dbh2 == 0, NA, dbh2),
    ba2  = ifelse(dbh2 == 0, NA, ba2)
  )

wab.all <- wab.all %>%
  mutate(
    dbh2 = ifelse(status2 %in% c("D"), NA, dbh2),
    ba2  = ifelse(status2 %in% c("D"), NA, ba2)
  )

wab.all <- wab.all %>%
  mutate(
    alive1 = !status1 %in% c("D") & !is.na(dbh1) & dbh1 > 0,
    alive2 = !status2 %in% c("D") & !is.na(dbh2) & dbh2 > 0
  )

wab.all <- wab.all %>%
  mutate(
    med_date1 = median(date1, na.rm = TRUE),
    med_date2 = median(date2, na.rm = TRUE)
  ) %>%
  mutate(
    date1 = if_else(is.na(date1), med_date1, date1),
    date2 = if_else(is.na(date2), med_date2, date2)
  ) %>%
  select(-med_date1, -med_date2)

wab.all <- wab.all %>%
  mutate(
    years_between = as.numeric(date2 - date1) / 365.25
  )

wab.all <- wab.all %>%
  mutate(
    mort = case_when(
      alive1 & !alive2 ~ 1,
      alive1 & alive2 ~ 0,
      TRUE ~ NA_real_
    ),
    rec = case_when(
      !alive1 & alive2 ~ 1,
      alive1 ~ 0,
      TRUE ~ NA_real_
    ),
    rgr = case_when(
      alive1 & alive2 & years_between > 0 ~
        (log(dbh2) - log(dbh1)) / years_between,
      TRUE ~ NA_real_
    )
  )

write.csv(wab.all, "wab.all.final.csv", row.names = FALSE)

sum(wab.all$mort == 1, na.rm = TRUE)
sum(wab.all$mort == 0, na.rm = TRUE)
sum(wab.all$rec == 1, na.rm = TRUE)
summary(wab.all$years_between)
sum(!is.na(wab.all$rgr))

wab.tree <- wab.all %>%
  filter(growth_form == "tree", alive1 == TRUE)

wab.woody <- wab.all %>%
  filter(growth_form %in% c("tree", "shrub"),
         alive1 == TRUE)

wab.tree.recruit_pool <- wab.all %>%
  filter(growth_form == "tree", rec == 1)

write.csv(wab.tree.recruit_pool, "wab.tree.recruit_pool.csv", row.names = FALSE)

# check for trees sitting at the exact same x,y -- NCI is distance-based, so an
# exact duplicate location would break the dis > 0.01 self-exclusion in NCI_phylo
sum(duplicated(paste(wab.tree$x, wab.tree$y)) | duplicated(paste(wab.tree$x, wab.tree$y), fromLast = TRUE))

wab.tree$xy_dup_flagged <- duplicated(paste(wab.tree$x, wab.tree$y)) | duplicated(paste(wab.tree$x, wab.tree$y), fromLast = TRUE)
library(ggplot2)
ggplot(wab.tree, aes(x = x, y = y, color = xy_dup_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() + theme_minimal() +
  labs(title = "WABIKON: trees at a duplicate x,y coordinate (red)")

wab.tree.5  <- NCI_phylo(wab.tree, radius = 5)
wab.tree.10 <- NCI_phylo(wab.tree, radius = 10)
wab.tree.15 <- NCI_phylo(wab.tree, radius = 15)
wab.tree.20 <- NCI_phylo(wab.tree, radius = 20)

write.csv(wab.tree.5,  "wab.tree.nci.5.csv", row.names = FALSE)
write.csv(wab.tree.10, "wab.tree.nci.10.csv", row.names = FALSE)
write.csv(wab.tree.15, "wab.tree.nci.15.csv", row.names = FALSE)
write.csv(wab.tree.20, "wab.tree.nci.20.csv", row.names = FALSE)

wab.recruit.10 <- recruit_neighborhood(
  focals = wab.tree,
  all_data = wab.tree.recruit_pool,
  radius = 10
) %>%
  rename(
    recruit_total.10 = recruit_total,
    recruit_AM.10 = recruit_AM,
    recruit_ECM.10 = recruit_ECM,
    recruit_consp.10 = recruit_consp
  )

wab.5mrg  <- make_nci_mrg(wab.tree.5, 5)
wab.10mrg <- make_nci_mrg(wab.tree.10, 10)
wab.15mrg <- make_nci_mrg(wab.tree.15, 15)
wab.20mrg <- make_nci_mrg(wab.tree.20, 20)

wab.tree.final <- wab.tree %>%
  left_join(wab.5mrg,  by = "stemID") %>%
  left_join(wab.10mrg, by = "stemID") %>%
  left_join(wab.15mrg, by = "stemID") %>%
  left_join(wab.20mrg, by = "stemID") %>%
  left_join(wab.recruit.10, by = "stemID")

wab.woody.10 <- NCI_phylo(wab.woody, radius = 10)
write.csv(wab.woody.10, "wab.woody.nci.10.csv", row.names = FALSE)
wab.woody.10mrg <- make_nci_mrg(wab.woody.10, 10)

wab.woody.final <- wab.woody %>%
  left_join(wab.woody.10mrg, by = "stemID")

sum(wab.tree$rec == 1, na.rm = TRUE)
sum(wab.tree$mort == 1, na.rm = TRUE)
nrow(wab.tree)
sum(wab.tree.final$rec == 1, na.rm = TRUE)
sum(wab.tree.final$mort == 1, na.rm = TRUE)
nrow(wab.tree.final)
summary(wab.tree.final$recruit_total.10)
sum(wab.tree.final$recruit_total.10 == 0, na.rm = TRUE)
sum(wab.tree.final$recruit_AM.10 == 0, na.rm = TRUE)
sum(wab.tree.final$recruit_ECM.10 == 0, na.rm = TRUE)
sum(wab.tree.final$recruit_consp.10 == 0, na.rm = TRUE)
sum(wab.tree.recruit_pool$rec == 1, na.rm = TRUE)
nrow(wab.tree.recruit_pool)
sum(wab.tree.final$rec == 1, na.rm = TRUE)
sum(wab.tree.final$recruit_total.10 > 0, na.rm = TRUE)
max(wab.tree.final$recruit_total.10, na.rm = TRUE)

wab.tree.final <- wab.tree.final %>%
  mutate(
    recruit_cmhs.10 = case_when(
      myco == "AM"  ~ recruit_AM.10  - recruit_consp.10,
      myco == "ECM" ~ recruit_ECM.10 - recruit_consp.10,
      TRUE ~ NA_real_
    )
  )

write.csv(wab.woody.final, "wab.woody.final.csv", row.names = FALSE)
write.csv(wab.tree.final, "wab.tree.final.csv", row.names = FALSE)

clear_site()

#################################### HALBURTION #########################################

# loading in census data
dat <- read.csv(file.path(raw_dir, "HAL_census.csv"))
species <- read.csv(file.path(species_dir, "site_spp_plus.csv"))

# HAL's raw file has a real data-entry duplication problem: many (tag, subplot)
# pairs contain two rows for what looks like the same physical tree -- same
# tag, species, coordinates, and (where both are non-NA) identical dbh in both
# 2014 and 2022. Real multi-stem trees don't share an exact diameter to the
# last mm, and HAL's own data key defines "tag" as identifying one tree (not a
# stem -- unlike SCBI/SERC/Tyson, HAL has no stem column at all), so these are
# compilation duplicates, not real second stems. Collapse them to one row per
# (tag, subplot), coalescing any one-sided NA gaps.
#
# Separately, a handful of tags (e.g. "AA10_") are placeholders reused across
# many genuinely different trees within a subplot -- those rows are real,
# distinct trees, so they're kept as-is rather than deduplicated.
dat$is_placeholder_tag <- grepl("_$", dat$tag)

dat_placeholder <- dat %>% filter(is_placeholder_tag)
dat_normal      <- dat %>% filter(!is_placeholder_tag)

cat("HAL placeholder-tag rows, left alone:", nrow(dat_placeholder), "\n")
cat("HAL normal-tag rows before dedup:", nrow(dat_normal), "\n")

dat_normal <- dat_normal %>%
  group_by(tag, subplot) %>%
  summarise(across(everything(), ~ .x[!is.na(.x)][1]), .groups = "drop")

cat("HAL normal-tag rows after dedup:", nrow(dat_normal), "\n")

dat <- bind_rows(dat_normal, dat_placeholder)

# because placeholder tags are reused across real, distinct trees, stemID below
# is built from unique_id (not tag) -- unique_id is a true per-tree identifier
# at HAL (51,709 of 51,712 rows distinct) and, unlike tag, isn't reused.

hal.dt1_raw <- dat %>%
  filter(!is.na(`dbh.2014`)) %>%
  mutate(
    dbh = `dbh.2014`,
    status1 = `codes.2014`,
    quadrat = subplot
  )

hal.dt2_raw <- dat %>%
  filter(!is.na(`dbh.2022`)) %>%
  mutate(
    dbh = `dbh.2022`,
    status2 = `codes.2022`,
    quadrat = subplot
  )

potential_ids <- c("unique_id", "tag")
num_rows <- nrow(hal.dt2_raw)
unique_counts <- sapply(hal.dt2_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

tag_dupes <- hal.dt2_raw %>%
  filter(tag %in% tag[duplicated(tag)])

id_dupes <- hal.dt2_raw %>%
  filter(unique_id %in% unique_id[duplicated(unique_id)])

tag_dupes_1 <- hal.dt1_raw %>%
  filter(tag %in% tag[duplicated(tag)])

id_dupes_1 <- hal.dt1_raw %>%
  filter(unique_id %in% unique_id[duplicated(unique_id)])


hal.dt1_raw <- hal.dt1_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(east.west.tree.coordinate))),
    y   = suppressWarnings(as.numeric(str_trim(north.south.tree.coordinate))),
    dbh = as.numeric(dbh.2014)
  ) %>%
  filter(!is.na(x) & !is.na(y))

hal.dt2_raw <- hal.dt2_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(east.west.tree.coordinate))),
    y   = suppressWarnings(as.numeric(str_trim(north.south.tree.coordinate))),
    dbh = as.numeric(dbh.2022)
  ) %>%
  filter(!is.na(x) & !is.na(y))

sum(is.na(hal.dt1_raw$x) | is.na(hal.dt1_raw$y))
sum(is.na(hal.dt2_raw$x) | is.na(hal.dt2_raw$y))

# DBH check

cat("HAL census 1 (2014) raw DBH:\n")
print(summary(hal.dt1_raw$dbh))

cat("HAL census 2 (2022) raw DBH:\n")
print(summary(hal.dt2_raw$dbh))

hal.dt1 <- hal.dt1_raw %>%
  group_by(unique_id, subplot) %>%
  summarise(
    stemID  = paste(unique_id[1], subplot[1], sep = "_"),
    quadrat = subplot[1],
    spp     = first(spp),
    x       = first(x),
    y       = first(y),
    status1 = first(status1),
    dbh1 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba1  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

hal.dt2 <- hal.dt2_raw %>%
  group_by(unique_id, subplot) %>%
  summarise(
    stemID  = paste(unique_id[1], subplot[1], sep = "_"),
    quadrat = subplot[1],
    spp     = first(spp),
    x       = first(x),
    y       = first(y),
    status2 = first(status2),
    dbh2 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba2  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

sum(duplicated(paste(hal.dt1_raw$unique_id, hal.dt1_raw$subplot)))
sum(duplicated(paste(hal.dt2_raw$unique_id, hal.dt2_raw$subplot)))
nrow(hal.dt1_raw) - nrow(hal.dt1)
nrow(hal.dt2_raw) - nrow(hal.dt2)
sum(duplicated(paste(hal.dt1_raw$unique_id, hal.dt1_raw$subplot))) == (nrow(hal.dt1_raw) - nrow(hal.dt1))
sum(duplicated(paste(hal.dt2_raw$unique_id, hal.dt2_raw$subplot))) == (nrow(hal.dt2_raw) - nrow(hal.dt2))
anyDuplicated(hal.dt1$stemID)
anyDuplicated(hal.dt2$stemID)

# spot-check: placeholder-tag trees should now survive as distinct rows/stemIDs
# instead of being silently merged into one tree per shared tag
sum(hal.dt1_raw$is_placeholder_tag)
sum(hal.dt1$stemID %in% paste(hal.dt1_raw$unique_id[hal.dt1_raw$is_placeholder_tag], hal.dt1_raw$subplot[hal.dt1_raw$is_placeholder_tag], sep = "_"))
sum((hal.dt1_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(hal.dt1$ba1, na.rm = TRUE)
sum((hal.dt2_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(hal.dt2$ba2, na.rm = TRUE)

hal.all <- full_join(hal.dt1, hal.dt2, by = "stemID") %>%
  mutate(
    spp     = coalesce(spp.x, spp.y),
    quadrat = coalesce(quadrat.x, quadrat.y),
    x       = coalesce(x.x, x.y),
    y       = coalesce(y.x, y.y)
  ) %>%
  dplyr::select(
    stemID, spp, quadrat, x, y,
    dbh1, ba1, status1,
    dbh2, ba2, status2
  ) %>%
  mutate(site = "hal")

sum(!is.na(hal.all$dbh1) & !is.na(hal.all$dbh2))
sum(!is.na(hal.all$dbh1) &  is.na(hal.all$dbh2))
sum( is.na(hal.all$dbh1) & !is.na(hal.all$dbh2))

hal.all$spp <- tolower(hal.all$spp)
species_hal <- subset(species, site == "HAL")
species_hal %>% count(site, spp) %>% filter(n > 1)
hal.all <- merge(hal.all, species_hal, by = "spp", all.x = TRUE)

hal.all <- hal.all[!is.na(hal.all$stemID),]

hal.all <- hal.all %>%
  mutate(
    dbh2 = ifelse(dbh2 == 0, NA, dbh2),
    ba2  = ifelse(dbh2 == 0, NA, ba2)
  )


# NOTE: HAL does not have exact dates, so leave it as the 2014 to 2022 interval.

hal.all <- hal.all %>%
  mutate(
    alive1 = !is.na(dbh1) & dbh1 > 0,
    alive2 = !is.na(dbh2) & dbh2 > 0,
    years_between = 2022 - 2014
  )

hal.all <- hal.all %>%
  mutate(
    mort = case_when(
      alive1 & !alive2 ~ 1,
      alive1 & alive2 ~ 0,
      TRUE ~ NA_real_
    ),
    rec = case_when(
      !alive1 & alive2 ~ 1,
      alive1 ~ 0,
      TRUE ~ NA_real_
    ),
    rgr = case_when(
      alive1 & alive2 & years_between > 0 ~
        (log(dbh2) - log(dbh1)) / years_between,
      TRUE ~ NA_real_
    )
  )

write.csv(hal.all, "hal.all.final.csv", row.names = FALSE)

sum(hal.all$mort == 1, na.rm = TRUE)
sum(hal.all$mort == 0, na.rm = TRUE)
sum(hal.all$rec == 1, na.rm = TRUE)
summary(hal.all$years_between)
sum(!is.na(hal.all$rgr))

hal.tree <- hal.all %>%
  filter(growth_form == "tree", alive1 == TRUE)

hal.woody <- hal.all %>%
  filter(growth_form %in% c("tree", "shrub"),
         alive1 == TRUE)

hal.tree.recruit_pool <- hal.all %>%
  filter(growth_form == "tree", rec == 1)

write.csv(hal.tree.recruit_pool, "hal.tree.recruit_pool.csv", row.names = FALSE)

# check for trees sitting at the exact same x,y -- NCI is distance-based, so an
# exact duplicate location would break the dis > 0.01 self-exclusion in NCI_phylo
sum(duplicated(paste(hal.tree$x, hal.tree$y)) | duplicated(paste(hal.tree$x, hal.tree$y), fromLast = TRUE))

hal.tree$xy_dup_flagged <- duplicated(paste(hal.tree$x, hal.tree$y)) | duplicated(paste(hal.tree$x, hal.tree$y), fromLast = TRUE)
library(ggplot2)
ggplot(hal.tree, aes(x = x, y = y, color = xy_dup_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() + theme_minimal() +
  labs(title = "HAL: trees at a duplicate x,y coordinate (red)")

hal.tree.5  <- NCI_phylo(hal.tree, radius = 5)
hal.tree.10 <- NCI_phylo(hal.tree, radius = 10)
hal.tree.15 <- NCI_phylo(hal.tree, radius = 15)
hal.tree.20 <- NCI_phylo(hal.tree, radius = 20)

write.csv(hal.tree.5,  "hal.tree.nci.5.csv", row.names = FALSE)
write.csv(hal.tree.10, "hal.tree.nci.10.csv", row.names = FALSE)
write.csv(hal.tree.15, "hal.tree.nci.15.csv", row.names = FALSE)
write.csv(hal.tree.20, "hal.tree.nci.20.csv", row.names = FALSE)

hal.recruit.10 <- recruit_neighborhood(
  focals = hal.tree,
  all_data = hal.tree.recruit_pool,
  radius = 10
) %>%
  rename(
    recruit_total.10 = recruit_total,
    recruit_AM.10 = recruit_AM,
    recruit_ECM.10 = recruit_ECM,
    recruit_consp.10 = recruit_consp
  )

hal.5mrg  <- make_nci_mrg(hal.tree.5, 5)
hal.10mrg <- make_nci_mrg(hal.tree.10, 10)
hal.15mrg <- make_nci_mrg(hal.tree.15, 15)
hal.20mrg <- make_nci_mrg(hal.tree.20, 20)

hal.tree.final <- hal.tree %>%
  left_join(hal.5mrg,  by = "stemID") %>%
  left_join(hal.10mrg, by = "stemID") %>%
  left_join(hal.15mrg, by = "stemID") %>%
  left_join(hal.20mrg, by = "stemID") %>%
  left_join(hal.recruit.10, by = "stemID")

hal.woody.10 <- NCI_phylo(hal.woody, radius = 10)
write.csv(hal.woody.10, "hal.woody.nci.10.csv", row.names = FALSE)
hal.woody.10mrg <- make_nci_mrg(hal.woody.10, 10)

hal.woody.final <- hal.woody %>%
  left_join(hal.woody.10mrg, by = "stemID")

sum(hal.tree$rec == 1, na.rm = TRUE)
sum(hal.tree$mort == 1, na.rm = TRUE)
nrow(hal.tree)
sum(hal.tree.final$rec == 1, na.rm = TRUE)
sum(hal.tree.final$mort == 1, na.rm = TRUE)
nrow(hal.tree.final)
summary(hal.tree.final$recruit_total.10)
sum(hal.tree.final$recruit_total.10 == 0, na.rm = TRUE)
sum(hal.tree.final$recruit_AM.10 == 0, na.rm = TRUE)
sum(hal.tree.final$recruit_ECM.10 == 0, na.rm = TRUE)
sum(hal.tree.final$recruit_consp.10 == 0, na.rm = TRUE)
sum(hal.tree.recruit_pool$rec == 1, na.rm = TRUE)
nrow(hal.tree.recruit_pool)
sum(hal.tree.final$rec == 1, na.rm = TRUE)
sum(hal.tree.final$recruit_total.10 > 0, na.rm = TRUE)
max(hal.tree.final$recruit_total.10, na.rm = TRUE)

hal.tree.final <- hal.tree.final %>%
  mutate(
    recruit_cmhs.10 = case_when(
      myco == "AM"  ~ recruit_AM.10  - recruit_consp.10,
      myco == "ECM" ~ recruit_ECM.10 - recruit_consp.10,
      TRUE ~ NA_real_
    )
  )

write.csv(hal.woody.final, "hal.woody.final.csv", row.names = FALSE)
write.csv(hal.tree.final, "hal.tree.final.csv", row.names = FALSE)

clear_site()

######## TYSON #########

# loading in census data
ty.dt2_raw <- read.csv(file.path(raw_dir, "tyson_2.csv"))
ty.dt1_raw <- read.csv(file.path(raw_dir, "tyson_1.csv"))
species <- read.csv(file.path(species_dir, "site_spp_plus.csv"))

potential_ids <- c("tag", "stemtag")
num_rows <- nrow(ty.dt1_raw)
unique_counts <- sapply(ty.dt1_raw[, potential_ids], function(x) length(unique(x)))
data.frame(Column = potential_ids,
           UniqueValues = unique_counts,
           MatchesRows = unique_counts == num_rows)

ty.dt1_raw <- ty.dt1_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(gx))),
    y   = suppressWarnings(as.numeric(str_trim(gy))),
    dbh = as.numeric(dbh)
  ) %>%
  filter(!is.na(x) & !is.na(y))

ty.dt2_raw <- ty.dt2_raw %>%
  mutate(
    x   = suppressWarnings(as.numeric(str_trim(gx))),
    y   = suppressWarnings(as.numeric(str_trim(gy))),
    dbh = as.numeric(dbh)
  ) %>%
  filter(!is.na(x) & !is.na(y))

sum(is.na(ty.dt1_raw$x) | is.na(ty.dt1_raw$y))
sum(is.na(ty.dt2_raw$x) | is.na(ty.dt2_raw$y))

# DBH check (before x10 conversion -- census 1 is already in mm, census 2 isn't,
# this is where that asymmetry should show up)

cat("Tyson census 1 raw DBH:\n")
print(summary(ty.dt1_raw$dbh))

cat("Tyson census 2 raw DBH:\n")
print(summary(ty.dt2_raw$dbh))

ty.dt2_raw <- ty.dt2_raw %>%
  mutate(dbh = dbh * 10)

ty.dt2_raw <- ty.dt2_raw %>%
  filter(status != "nc")

ty.dt1 <- ty.dt1_raw %>%
  group_by(tag, quadrat) %>%
  summarise(
    stemID  = paste(tag[1], quadrat[1], sep = "_"),
    quadrat = quadrat[1],
    spp     = first(spcode),
    x       = first(x),
    y       = first(y),
    date1   = ymd(first(date)),
    status1 = first(status),
    dbh1 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba1  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

ty.dt2 <- ty.dt2_raw %>%
  group_by(tag, quadrat) %>%
  summarise(
    stemID  = paste(tag[1], quadrat[1], sep = "_"),
    quadrat = quadrat[1],
    spp     = first(spcode),
    x       = first(x),
    y       = first(y),
    date2   = ymd(first(date)),
    status2 = first(status),
    dbh2 = if (all(is.na(dbh))) NA_real_ else sqrt(sum(dbh^2, na.rm = TRUE)),
    ba2  = if (all(is.na(dbh))) NA_real_ else sum((dbh / 2)^2 * pi, na.rm = TRUE),
    .groups = "drop"
  )

summary(ty.dt1$date1)
summary(ty.dt2$date2)
sum(duplicated(paste(ty.dt1_raw$tag, ty.dt1_raw$quadrat)))
sum(duplicated(paste(ty.dt2_raw$tag, ty.dt2_raw$quadrat)))
nrow(ty.dt1_raw) - nrow(ty.dt1)
nrow(ty.dt2_raw) - nrow(ty.dt2)
sum(duplicated(paste(ty.dt1_raw$tag, ty.dt1_raw$quadrat))) == (nrow(ty.dt1_raw) - nrow(ty.dt1))
sum(duplicated(paste(ty.dt2_raw$tag, ty.dt2_raw$quadrat))) == (nrow(ty.dt2_raw) - nrow(ty.dt2))
anyDuplicated(ty.dt1$stemID)
anyDuplicated(ty.dt2$stemID)
sum((ty.dt1_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(ty.dt1$ba1, na.rm = TRUE)
sum((ty.dt2_raw$dbh / 2)^2 * pi, na.rm = TRUE)
sum(ty.dt2$ba2, na.rm = TRUE)

ty.all <- full_join(ty.dt1, ty.dt2, by = "stemID") %>%
  mutate(
    spp     = coalesce(spp.x, spp.y),
    quadrat = coalesce(quadrat.x, quadrat.y),
    x       = coalesce(x.x, x.y),
    y       = coalesce(y.x, y.y)
  ) %>%
  dplyr::select(
    stemID, spp, quadrat, x, y,
    dbh1, ba1, status1,
    dbh2, ba2, status2, date1, date2
  ) %>%
  mutate(site = "ty")

sum(!is.na(ty.all$dbh1) & !is.na(ty.all$dbh2))
sum(!is.na(ty.all$dbh1) &  is.na(ty.all$dbh2))
sum( is.na(ty.all$dbh1) & !is.na(ty.all$dbh2))
anyDuplicated(ty.dt1$stemID)
anyDuplicated(ty.dt2$stemID)

ty.all$spp <- tolower(ty.all$spp)
species_ty <- subset(species, site == "TY")
species_ty %>% count(site, spp) %>% filter(n > 1)
ty.all <- merge(ty.all, species_ty, by = "spp", all.x = TRUE)

ty.all %>% count(status1, sort = TRUE)
ty.all %>% count(status2, sort = TRUE)

ty.all <- ty.all %>%
  mutate(
    dbh2 = ifelse(dbh2 == 0, NA, dbh2),
    ba2  = ifelse(dbh2 == 0, NA, ba2)
  )

ty.all <- ty.all %>%
  mutate(
    dbh2 = ifelse(status2 %in% c("tree dead", "stem dead", "missing", "dwr"), NA, dbh2),
    ba2  = ifelse(status2 %in% c("tree dead", "stem dead", "missing", "dwr"), NA, ba2)
  )

ty.all <- ty.all %>%
  mutate(
    alive1 = !status1 %in% c("tree dead", "stem dead", "missing", "dwr") & !is.na(dbh1) & dbh1 > 0,
    alive2 = !status2 %in% c("tree dead", "stem dead", "missing", "dwr") & !is.na(dbh2) & dbh2 > 0
  )

ty.all <- ty.all %>%
  mutate(
    med_date1 = median(date1, na.rm = TRUE),
    med_date2 = median(date2, na.rm = TRUE)
  ) %>%
  mutate(
    date1 = if_else(is.na(date1), med_date1, date1),
    date2 = if_else(is.na(date2), med_date2, date2)
  ) %>%
  select(-med_date1, -med_date2)

ty.all <- ty.all %>%
  mutate(
    years_between = as.numeric(date2 - date1) / 365.25
  )

ty.all <- ty.all %>%
  mutate(
    mort = case_when(
      alive1 & !alive2 ~ 1,
      alive1 & alive2 ~ 0,
      TRUE ~ NA_real_
    ),
    rec = case_when(
      !alive1 & alive2 ~ 1,
      alive1 ~ 0,
      TRUE ~ NA_real_
    ),
    rgr = case_when(
      alive1 & alive2 & years_between > 0 ~
        (log(dbh2) - log(dbh1)) / years_between,
      TRUE ~ NA_real_
    )
  )

write.csv(ty.all, "ty.all.final.csv", row.names = FALSE)

sum(ty.all$mort == 1, na.rm = TRUE)
sum(ty.all$mort == 0, na.rm = TRUE)
sum(ty.all$rec == 1, na.rm = TRUE)
summary(ty.all$years_between)
sum(!is.na(ty.all$rgr))

ty.tree <- ty.all %>%
  filter(growth_form == "tree", alive1 == TRUE)

ty.woody <- ty.all %>%
  filter(growth_form %in% c("tree", "shrub"),
         alive1 == TRUE)

ty.tree.recruit_pool <- ty.all %>%
  filter(growth_form == "tree", rec == 1)

write.csv(ty.tree.recruit_pool, "ty.tree.recruit_pool.csv", row.names = FALSE)

# check for trees sitting at the exact same x,y -- NCI is distance-based, so an
# exact duplicate location would break the dis > 0.01 self-exclusion in NCI_phylo
sum(duplicated(paste(ty.tree$x, ty.tree$y)) | duplicated(paste(ty.tree$x, ty.tree$y), fromLast = TRUE))

ty.tree$xy_dup_flagged <- duplicated(paste(ty.tree$x, ty.tree$y)) | duplicated(paste(ty.tree$x, ty.tree$y), fromLast = TRUE)
library(ggplot2)
ggplot(ty.tree, aes(x = x, y = y, color = xy_dup_flagged)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey80", "TRUE" = "red")) +
  coord_equal() + theme_minimal() +
  labs(title = "Tyson: trees at a duplicate x,y coordinate (red)")

ty.tree.5  <- NCI_phylo(ty.tree, radius = 5)
ty.tree.10 <- NCI_phylo(ty.tree, radius = 10)
ty.tree.15 <- NCI_phylo(ty.tree, radius = 15)
ty.tree.20 <- NCI_phylo(ty.tree, radius = 20)

write.csv(ty.tree.5,  "ty.tree.nci.5.csv", row.names = FALSE)
write.csv(ty.tree.10, "ty.tree.nci.10.csv", row.names = FALSE)
write.csv(ty.tree.15, "ty.tree.nci.15.csv", row.names = FALSE)
write.csv(ty.tree.20, "ty.tree.nci.20.csv", row.names = FALSE)

ty.recruit.10 <- recruit_neighborhood(
  focals = ty.tree,
  all_data = ty.tree.recruit_pool,
  radius = 10
) %>%
  rename(
    recruit_total.10 = recruit_total,
    recruit_AM.10 = recruit_AM,
    recruit_ECM.10 = recruit_ECM,
    recruit_consp.10 = recruit_consp
  )

ty.5mrg  <- make_nci_mrg(ty.tree.5, 5)
ty.10mrg <- make_nci_mrg(ty.tree.10, 10)
ty.15mrg <- make_nci_mrg(ty.tree.15, 15)
ty.20mrg <- make_nci_mrg(ty.tree.20, 20)

ty.tree.final <- ty.tree %>%
  left_join(ty.5mrg,  by = "stemID") %>%
  left_join(ty.10mrg, by = "stemID") %>%
  left_join(ty.15mrg, by = "stemID") %>%
  left_join(ty.20mrg, by = "stemID") %>%
  left_join(ty.recruit.10, by = "stemID")

ty.woody.10 <- NCI_phylo(ty.woody, radius = 10)
write.csv(ty.woody.10, "ty.woody.nci.10.csv", row.names = FALSE)
ty.woody.10mrg <- make_nci_mrg(ty.woody.10, 10)

ty.woody.final <- ty.woody %>%
  left_join(ty.woody.10mrg, by = "stemID")

sum(ty.tree$rec == 1, na.rm = TRUE)
sum(ty.tree$mort == 1, na.rm = TRUE)
nrow(ty.tree)
sum(ty.tree.final$rec == 1, na.rm = TRUE)
sum(ty.tree.final$mort == 1, na.rm = TRUE)
nrow(ty.tree.final)
summary(ty.tree.final$recruit_total.10)
sum(ty.tree.final$recruit_total.10 == 0, na.rm = TRUE)
sum(ty.tree.final$recruit_AM.10 == 0, na.rm = TRUE)
sum(ty.tree.final$recruit_ECM.10 == 0, na.rm = TRUE)
sum(ty.tree.final$recruit_consp.10 == 0, na.rm = TRUE)
sum(ty.tree.recruit_pool$rec == 1, na.rm = TRUE)
nrow(ty.tree.recruit_pool)
sum(ty.tree.final$rec == 1, na.rm = TRUE)
sum(ty.tree.final$recruit_total.10 > 0, na.rm = TRUE)
max(ty.tree.final$recruit_total.10, na.rm = TRUE)

ty.tree.final <- ty.tree.final %>%
  mutate(
    recruit_cmhs.10 = case_when(
      myco == "AM"  ~ recruit_AM.10  - recruit_consp.10,
      myco == "ECM" ~ recruit_ECM.10 - recruit_consp.10,
      TRUE ~ NA_real_
    )
  )

write.csv(ty.woody.final, "ty.woody.final.csv", row.names = FALSE)
write.csv(ty.tree.final, "ty.tree.final.csv", row.names = FALSE)

clear_site()


###########################################################################################################
###########################################################################################################
# Recruit-centered adult NCI pipeline
# Calculates adult neighborhood NCI around recruits
# 10 m only
# No edge filtering here; buffer later in a separate script
###########################################################################################################

library(dplyr)

radius <- 10

################################################################################
############################ LOAD FILES ########################################
################################################################################

hal_all  <- read.csv("hal.all.final.csv")
hf_all   <- read.csv("hf.all.final.csv")
ldw_all  <- read.csv("ldw.all.final.csv")
scbi_all <- read.csv("scbi.all.final.csv")
serc_all <- read.csv("serc.all.final.csv")
wab_all  <- read.csv("wab.all.final.csv")
wind_all <- read.csv("wind.all.final.csv")
ty_all   <- read.csv("ty.all.final.csv")

################################################################################
############################ CLEAN SITE NAMES ##################################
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
      x = as.numeric(x),
      y = as.numeric(y),
      dbh1 = as.numeric(dbh1),
      dbh2 = as.numeric(dbh2),
      alive1 = as.logical(alive1),
      rec = as.numeric(rec),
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

################################################################################
############################ NCI FUNCTION ######################################
################################################################################

recruit_adult_nci <- function(focals, neighbors, radius = 10) {
  
  out <- vector("list", nrow(focals))
  
  for (i in seq_len(nrow(focals))) {
    
    focal <- focals[i, ]
    
    pass <- neighbors[
      neighbors$x >= focal$x - radius &
        neighbors$x <= focal$x + radius &
        neighbors$y >= focal$y - radius &
        neighbors$y <= focal$y + radius,
    ]
    
    if (nrow(pass) > 0) {
      
      pass$dis <- sqrt((pass$x - focal$x)^2 + (pass$y - focal$y)^2)
      
      neighbs_use <- pass %>%
        filter(
          dis <= radius,
          dis > 0.01,
          !is.na(dbh1),
          dbh1 > 0
        )
      
    } else {
      
      neighbs_use <- pass
      neighbs_use$dis <- numeric(0)
    }
    
    NCI <- sum((neighbs_use$dbh1^nci_alpha / neighbs_use$dis^nci_beta), na.rm = TRUE)

    conmycNCI <- sum(
      (neighbs_use$dbh1[neighbs_use$myco == focal$myco]^nci_alpha) /
        (neighbs_use$dis[neighbs_use$myco == focal$myco]^nci_beta),
      na.rm = TRUE
    )

    conspNCI <- sum(
      (neighbs_use$dbh1[neighbs_use$spp == focal$spp]^nci_alpha) /
        (neighbs_use$dis[neighbs_use$spp == focal$spp]^nci_beta),
      na.rm = TRUE
    )

    cmhsNCI <- sum(
      (neighbs_use$dbh1[neighbs_use$spp != focal$spp & neighbs_use$myco == focal$myco]^nci_alpha) /
        (neighbs_use$dis[neighbs_use$spp != focal$spp & neighbs_use$myco == focal$myco]^nci_beta),
      na.rm = TRUE
    )
    
    out[[i]] <- data.frame(
      site = focal$site,
      quadrat = focal$quadrat,
      recruit_stemID = focal$stemID,
      recruit_spp = focal$spp,
      recruit_myco = focal$myco,
      recruit_x = focal$x,
      recruit_y = focal$y,
      recruit_dbh2 = focal$dbh2,
      recruit_rec = focal$rec,
      NCI.10 = NCI,
      conmycNCI.10 = conmycNCI,
      conspNCI.10 = conspNCI,
      cmhsNCI.10 = cmhsNCI,
      heteromycoNCI.10 = NCI - conmycNCI,
      n_adult_neighbors_10 = nrow(neighbs_use)
    )
  }
  
  bind_rows(out)
}

################################################################################
############################ MAKE FOCALS / NEIGHBORS ############################
################################################################################

hal_focals <- hal_all %>%
  filter(growth_form == "tree", rec == 1, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp))

hal_neighbors <- hal_all %>%
  filter(growth_form == "tree", alive1 == TRUE, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp), !is.na(dbh1), dbh1 > 0)

hf_focals <- hf_all %>%
  filter(growth_form == "tree", rec == 1, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp))

hf_neighbors <- hf_all %>%
  filter(growth_form == "tree", alive1 == TRUE, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp), !is.na(dbh1), dbh1 > 0)

ldw_focals <- ldw_all %>%
  filter(growth_form == "tree", rec == 1, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp))

ldw_neighbors <- ldw_all %>%
  filter(growth_form == "tree", alive1 == TRUE, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp), !is.na(dbh1), dbh1 > 0)

scbi_focals <- scbi_all %>%
  filter(growth_form == "tree", rec == 1, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp))

scbi_neighbors <- scbi_all %>%
  filter(growth_form == "tree", alive1 == TRUE, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp), !is.na(dbh1), dbh1 > 0)

serc_focals <- serc_all %>%
  filter(growth_form == "tree", rec == 1, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp))

serc_neighbors <- serc_all %>%
  filter(growth_form == "tree", alive1 == TRUE, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp), !is.na(dbh1), dbh1 > 0)

wab_focals <- wab_all %>%
  filter(growth_form == "tree", rec == 1, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp))

wab_neighbors <- wab_all %>%
  filter(growth_form == "tree", alive1 == TRUE, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp), !is.na(dbh1), dbh1 > 0)

wind_focals <- wind_all %>%
  filter(growth_form == "tree", rec == 1, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp))

wind_neighbors <- wind_all %>%
  filter(growth_form == "tree", alive1 == TRUE, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp), !is.na(dbh1), dbh1 > 0)

ty_focals <- ty_all %>%
  filter(growth_form == "tree", rec == 1, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp))

ty_neighbors <- ty_all %>%
  filter(growth_form == "tree", alive1 == TRUE, myco %in% c("AM", "ECM"),
         !is.na(x), !is.na(y), !is.na(spp), !is.na(dbh1), dbh1 > 0)

################################################################################
############################ RUN NCI ###########################################
################################################################################

hal_recruit_nci  <- recruit_adult_nci(hal_focals,  hal_neighbors,  radius)
hf_recruit_nci   <- recruit_adult_nci(hf_focals,   hf_neighbors,   radius)
ldw_recruit_nci  <- recruit_adult_nci(ldw_focals,  ldw_neighbors,  radius)
scbi_recruit_nci <- recruit_adult_nci(scbi_focals, scbi_neighbors, radius)
serc_recruit_nci <- recruit_adult_nci(serc_focals, serc_neighbors, radius)
wab_recruit_nci  <- recruit_adult_nci(wab_focals,  wab_neighbors,  radius)
wind_recruit_nci <- recruit_adult_nci(wind_focals, wind_neighbors, radius)
ty_recruit_nci   <- recruit_adult_nci(ty_focals,   ty_neighbors,   radius)

################################################################################
############################ COMBINE ###########################################
################################################################################

all_recruits_adult_nci_10m_UNBUFFERED <- bind_rows(
  hal_recruit_nci,
  hf_recruit_nci,
  ldw_recruit_nci,
  scbi_recruit_nci,
  serc_recruit_nci,
  wab_recruit_nci,
  wind_recruit_nci,
  ty_recruit_nci
)

all_recruits_adult_nci_10m_UNBUFFERED <- all_recruits_adult_nci_10m_UNBUFFERED %>%
  mutate(
    conmyc_perc_NCI.10 = ifelse(NCI.10 == 0, NA_real_, conmycNCI.10 / NCI.10 * 100),
    consp_perc_NCI.10 = ifelse(NCI.10 == 0, NA_real_, conspNCI.10 / NCI.10 * 100),
    cmhs_perc_NCI.10 = ifelse(NCI.10 == 0, NA_real_, cmhsNCI.10 / NCI.10 * 100),
    heteromyco_perc_NCI.10 = ifelse(NCI.10 == 0, NA_real_, heteromycoNCI.10 / NCI.10 * 100)
  )

write.csv(
  all_recruits_adult_nci_10m_UNBUFFERED,
  "all_recruits_adult_nci_10m_UNBUFFERED.csv",
  row.names = FALSE
)

################################################################################
############################ CHECKS ############################################
################################################################################

recruit_nci_checks <- all_recruits_adult_nci_10m_UNBUFFERED %>%
  group_by(site) %>%
  summarise(
    n_recruits = n(),
    n_AM_recruits = sum(recruit_myco == "AM", na.rm = TRUE),
    n_ECM_recruits = sum(recruit_myco == "ECM", na.rm = TRUE),
    n_no_adult_neighbors_10 = sum(n_adult_neighbors_10 == 0, na.rm = TRUE),
    median_NCI10 = median(NCI.10, na.rm = TRUE),
    median_conmycNCI10 = median(conmycNCI.10, na.rm = TRUE),
    median_conspNCI10 = median(conspNCI.10, na.rm = TRUE),
    median_cmhsNCI10 = median(cmhsNCI.10, na.rm = TRUE),
    max_NCI10 = max(NCI.10, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  recruit_nci_checks,
  "recruit_adult_nci_10m_UNBUFFERED_checks.csv",
  row.names = FALSE
)

print(recruit_nci_checks)

all_recruits_adult_nci_10m_UNBUFFERED %>%
  filter(
    n_adult_neighbors_10 > 0
  ) %>%
  group_by(recruit_myco) %>%
  summarise(
    n = n(),
    med_NCI = median(NCI.10),
    med_conmyc = median(conmycNCI.10),
    med_consp = median(conspNCI.10),
    med_cmhs = median(cmhsNCI.10),
    med_hetero = median(heteromycoNCI.10)
  )

