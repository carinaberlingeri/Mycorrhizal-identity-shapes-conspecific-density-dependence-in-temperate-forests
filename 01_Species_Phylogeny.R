# Author: Carina Berlingeri
# Purpose: cleans up each site's raw species list, assigns each species its
# mycorrhizal type (via the FungalRoot database plus manual fixes for
# species it doesn't cover), and classifies growth form (tree/shrub/vine)
# and clade (angiosperm/gymnosperm). writes site_spp_plus.csv, which
# Code_individual reads to assign myco/growth_form/major_clade to every stem.

# Costum Functions:
# 1) clean_spp --> standardizes one site's species table (lowercases/trims
#    genera-species-spp, builds the latin binomial) before all 8 sites get
#    combined into one table

# raw_dir is only for the genuine raw census/species files; output_dir is
# where everything this script writes goes, including the final
# site_spp_plus.csv.
# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
raw_dir    <- file.path(project_root, "data", "raw")
output_dir <- file.path(project_root, "data", "pipeline_outputs", "00_Species_Phylo")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

library(dplyr)
library(stringr)
library(data.table)

############################################## SITE: SCBI #########################################################

scbi.dt1_raw <- read.table(file.path(raw_dir, "SCBI_ALL_STEM_1.txt"), header = TRUE, sep = "\t", fill = TRUE, stringsAsFactors = FALSE)
scbi.dt2_raw <- read.table(file.path(raw_dir, "SCBI_ALL_STEM_2.txt"), header = TRUE, sep = "\t", fill = TRUE, stringsAsFactors = FALSE)
fungal <- read.csv(file.path(raw_dir, "fungalROOT.csv"), stringsAsFactors = FALSE)

spp.scbi.dt1 <- unique(scbi.dt1_raw$Latin)
spp.scbi.dt2 <- unique(scbi.dt2_raw$Latin)

spp.scbi <- data.frame(
  spp = unique(c(spp.scbi.dt1, spp.scbi.dt2)),
  stringsAsFactors = FALSE
)

spp.scbi$genera <- word(spp.scbi$spp, 1)
spp.scbi$species <- word(spp.scbi$spp, 2)

spp.scbi <- merge(spp.scbi, fungal, by = "genera", all.x = TRUE)
spp.scbi <- spp.scbi[, c("spp", "genera", "species", "myco")]

write.csv(spp.scbi, "spp.scbi.csv")


############################################## SITE: LDW #########################################################

#loading df
load(file.path(raw_dir, "lillydickey.stem1.rdata"))
load(file.path(raw_dir, "lillydickey.stem2.rdata"))
load(file.path(raw_dir, "lillydickey.spptable.rdata"))
myco.table <- fread(file.path(raw_dir, "LDW_spp_myco.txt")) #species and myco code


spp.ldw <- merge(lillydickey.spptable,myco.table, by="sp", all.x = TRUE )
spp.ldw <- spp.ldw[, c("sp", "Genus", "Species", "myco")]
colnames(spp.ldw) <- c("spp", "genera", "species", "myco")

write.csv(spp.ldw, "spp.ldw.csv")

############################################## SITE: HF #########################################################
#loading df
hf.dt1_raw <- read.csv(file.path(raw_dir, "hf253-04-stems-2014.csv"))
hf.dt2_raw <- read.csv(file.path(raw_dir, "hf253-05-stems-2019.csv"))
species <- read.csv(file.path(raw_dir, "species.csv"))
fungal <- read.csv(file.path(raw_dir, "fungalROOT.csv"))


spp.hf.dt1 <- unique(hf.dt1_raw$sp)
spp.hf.dt2 <- unique(hf.dt2_raw$sp)

spp.hf <- data.frame(
  spp = unique(c(spp.hf.dt1, spp.hf.dt2)),
  stringsAsFactors = FALSE
)


hf.myco <- merge(species, fungal, by = "genera", all.x = TRUE) %>%
  mutate(
    spp = tolower(paste0(substr(genera, 1, 4), substr(species, 1, 2)))
  ) %>%
  dplyr::select(spp, myco, genera, species)


# add manual species fixes
new_myco <- data.frame(
  spp = c("acerxx", "betuxx", "deadhw", "deadsw", "larila", "nemomu", "picexx",
          "pinuxx", "prunpe", "querxx", "uniden", "vibual", "vibuac", "vibuca", "vibula",
          "vibunu", "ilexmu"),
  
  myco = c("AM", "EcM", NA, NA, "EcM", "AM", "EcM", "EcM", "AM", "EcM", NA, "AM", "AM", "AM", "AM", "AM", "AM"),
  
  genera = c("Acer", "Betula", NA, NA, "Larix", "Ilex", "Picea",
             "Pinus", "Prunus", "Quercus", NA, "Viburnum", "Viburnum",
             "Viburnum", "Viburnum", "Viburnum", "Ilex"),
  species=c(NA, NA, NA, NA, "laricina", "mucronata", NA, NA,"pensylvanica", NA, NA, "lantanoides", "acerifolium", "acerifolium", "lantanoides", "nudum","mucronata"), 
  
  stringsAsFactors = FALSE
)

hf.myco <- bind_rows(hf.myco, new_myco) %>%
  distinct(spp, .keep_all = TRUE)

spp.hf <- merge(spp.hf, hf.myco, by="spp", all.x = TRUE)

spp.hf <- spp.hf[, c("spp", "genera", "species", "myco")]

write.csv(spp.hf, "spp.hf.csv")



############################################## SITE: SERC #########################################################

serc.dt2_raw <- read.table(file.path(raw_dir, "SERC_2_ALL STEMS.txt"), header = TRUE, sep = "\t", fill = TRUE)
serc.dt1_raw <- read.table(file.path(raw_dir, "SERC_1_ALL_STEM.txt"), header=TRUE, sep="\t", fill= TRUE)
fungal <- read.csv(file.path(raw_dir, "fungalROOT.csv"))

spp.serc.dt1 <- unique(serc.dt1_raw$Latin)
spp.serc.dt2 <- unique(serc.dt2_raw$Latin)

spp.serc <- data.frame(
  spp = unique(c(spp.serc.dt1, spp.serc.dt2)),
  stringsAsFactors = FALSE
)

spp.serc$genera <- word(spp.serc$spp, 1)
spp.serc$species <- word(spp.serc$spp, 2)

spp.serc <- merge(spp.serc, fungal, by = "genera", all.x = TRUE)
spp.serc <- spp.serc[, c("spp", "genera", "species", "myco")]

write.csv(spp.serc, "spp.serc.csv")

############################################## SITE: WIND #########################################################
#loading df
wind.dt1_raw <- read.csv(file.path(raw_dir, "wr_census.csv"))
wind.dt2_raw <- read.csv(file.path(raw_dir, "wr_census2.csv"))
fungal <- read.csv(file.path(raw_dir, "fungalROOT.csv"))
species <- read.csv(file.path(raw_dir, "Species_WR.csv"))


spp.wind.dt1 <- unique(wind.dt1_raw$SPECIES)
spp.wind.dt2 <- unique(wind.dt2_raw$SPECIES)

spp.wind <- data.frame(
  spp = unique(c(spp.wind.dt1, spp.wind.dt2)),
  stringsAsFactors = FALSE
)


species <- species %>%        # getting mycorrhizal type for each tree species
  mutate(species_list = paste0(substr(Genera, 1, 2), substr(Species, 1, 2)))

species$species_list <- toupper(species$species_list)

species <- species[,c("Genera", "Species", "species_list")]
colnames(species) <- c("genera", "species", "spp")

species <- merge(species, fungal, by="genera", all.x = TRUE)


# add manual species fixes
new_myco <- data.frame(
  spp = c("COCOC", "FRPU","LOCI", "RULE"),
  
  myco = c("EcM", NA, "AM", "AM"),
  genera = c("Corylus",NA, "Lonicera", "Rubus" ),
  species=c("cornuta", NA, "ciliosa", "leucodermis"), 
  
  stringsAsFactors = FALSE
)

species <- bind_rows(species, new_myco) %>%
  distinct(spp, .keep_all = TRUE)

spp.wind <- merge(spp.wind, species, by = 'spp', all.x = TRUE)

write.csv(spp.wind, "spp.wind.csv")



############################################## SITE: WABIKON #########################################################
#loading df
df <- read.csv(file.path(raw_dir, "Wabikon_ctfs_Jan2024.csv"))
species <- read.csv(file.path(raw_dir, "Wabikon_myco+spp_genera.csv"))

wab.dt1_raw <- df %>%
  filter(CensusID == "WAB2", status != "P")

wab.dt2_raw <- df %>%
  filter(CensusID == "WAB3", status != "P")

spp.wab.dt1 <- unique(wab.dt1_raw$sp)
spp.wab.dt2 <- unique(wab.dt2_raw$sp)

spp.wab <- data.frame(
  spp = unique(c(spp.wab.dt1, spp.wab.dt2)),
  stringsAsFactors = FALSE
)

species<- species %>%
  dplyr::select(
    spp,
    genera = Genera,
    species = Species,
    myco
  )

# add manual species fixes
new_myco <- data.frame(
  spp = c("ACESUG", "AME sp.", "AMESAN", "PRUPEN", "PRUVIR"),
  
  myco = c("AM", "AM", "AM", "AM", "AM"),
  genera = c("Acer","Amelanchier", "Amelanchier", "Prunus", "Prunus" ),
  species=c("saccharum", NA, "saguinea", "pensylvanica", "virginiana"), 
  
  stringsAsFactors = FALSE
)

species <- bind_rows(species, new_myco) %>%
  distinct(spp, .keep_all = TRUE)


spp.wab <- merge(spp.wab, species, by="spp", all.x = TRUE )

write.csv(spp.wab,"spp.wab.csv")

###################################### HALBURTION ##########################################

# loading in census data
dat <- read.csv(file.path(raw_dir, "HAL_census.csv"))
species <- read.csv(file.path(raw_dir, "halburtion_species.csv"))
fungal <- read.csv(file.path(raw_dir, "fungalROOT.csv"))

spp.hal <- data.frame(spp= unique(dat$spp))
spp.hal$spp <- tolower(spp.hal$spp)



species <- species %>%        # getting mycorrhizal type for each tree species
  mutate(spp = paste0(substr(genus, 1, 2), substr(species, 1, 2)))
species <- species[, c("genus", "spp", "species")]
colnames(species) <- c("genera", "spp", "species")
species<- merge(species, fungal, by="genera", all.x = TRUE) # merging the two files together to get the mycorrhizal type for the trees
species$spp <- tolower(species$spp)



# New species to add
new_myco <- data.frame(
  spp = c("acsp", "acst", "acsu", "amxx", "apce", "asca", "bafi",
          "bepa", "bexx", "coam", "frpe", "frxx", "hcsa", "nemu",
          "nmhu", "pigl", "pist", "pixx", "vial"),
  
  myco = c("AM", "AM", "AM", "AM", "AM", "AM", "EcM",
           "EcM", "EcM", NA, "AM", "AM", NA, "AM",
           "AM", "EcM", "EcM", "EcM", "AM"), 
  
  genera = c("Acer", "Acer", "Acer", "Amelanchier", "Acer", "Acer", "Abies",
             "Betula", "Betula", NA, "Fraxinus", "Fraxinus", NA, "Ilex",
             "Amelanchier", "Picea", "Picea", "Picea", "Viburnum"),
  
  species = c(NA, NA, "saccharum", NA, "pensylvanicum", "saccharum", "balsamea", NA, NA, NA,
              "pennsylvanica", NA, NA, "mucronata", "humilis",
              NA, NA, NA, "lantanoides"), 
  
  stringsAsFactors = FALSE
)
species <- bind_rows(species, new_myco) %>%
  distinct(spp, .keep_all = TRUE)

spp.hal <- merge(spp.hal, species, by="spp", all.x = TRUE)

write.csv(spp.hal, "spp.hal.csv")


################################### TYSON ########################################

# loading in census data
ty.dt2_raw <- read.csv(file.path(raw_dir, "tyson_2.csv"))
ty.dt1_raw <- read.csv(file.path(raw_dir, "tyson_1.csv"))
fungal <- read.csv(file.path(raw_dir, "fungalROOT.csv"))
spp_list <- read.csv(file.path(raw_dir, "tyson_species_list.csv"))

spp.ty.dt1 <- unique(ty.dt1_raw$spcode)
spp.ty.dt2 <- unique(ty.dt2_raw$spcode)

spp.ty <- data.frame(
  spp = unique(c(spp.ty.dt1, spp.ty.dt2)),
  stringsAsFactors = FALSE
)

species <- spp_list %>%
  mutate(
    spp = paste0(substr(genus, 1, 3), substr(species, 1, 3)),
    spp = str_to_lower(spp),
    spp = str_trim(spp)
  ) %>%
  dplyr::select(genera = genus, species, spp)

species <- merge(species, fungal, by="genera", all.x = TRUE)

new_myco <- tibble(
  spp = c("carsp", "crasp", "elaang", "elaumb", "euoala", "frasp",
          "prusp", "quesp", "rhuaro", "rosmul"),
  myco = c("AM", "AM", NA, NA, NA, "AM",
           "AM", "EcM", NA, NA), 
  genera = c("Carya", "Carya", NA, NA, NA, "Fraxinus",
             "Prunus", "Quercus", NA, NA), 
  
  species= c(NA, NA, NA, NA, NA, NA,
             NA, NA, NA, NA), 
) %>%
  mutate(spp = str_trim(spp))

species <- bind_rows(species, new_myco) %>%
  distinct(spp, .keep_all = TRUE)

spp.ty <- merge(spp.ty, species, by="spp", all.x = TRUE)

write.csv(spp.ty, "spp.ty.csv")

############################################################################################################################


spp.hal <- read.csv("spp.hal.csv")
spp.hf <- read.csv("spp.hf.csv")
spp.ty <- read.csv("spp.ty.csv")
spp.scbi <- read.csv("spp.scbi.csv")
spp.serc <- read.csv("spp.serc.csv")
spp.ldw <- read.csv("spp.ldw.csv")
spp.wab <- read.csv("spp.wab.csv")
spp.wind <- read.csv("spp.wind.csv")


clean_spp <- function(df, site_name) {
  df %>%
    mutate(
      site = site_name,
      
      genera = str_to_lower(str_trim(genera)),
      species = str_to_lower(str_trim(species)),
      spp = str_to_lower(str_trim(spp)),
      myco = str_to_upper(str_trim(myco)),
      
      latin = if_else(
        !is.na(genera) & !is.na(species),
        paste(genera, species),
        NA_character_
      )
    ) %>%
    select(site, spp, genera, species, latin, myco) %>%
    distinct()
}


spp_all <- bind_rows(
  clean_spp(spp.hal,  "HAL"),
  clean_spp(spp.hf,   "HF"),
  clean_spp(spp.ty,   "TY"),
  clean_spp(spp.scbi, "SCBI"),
  clean_spp(spp.serc, "SERC"),
  clean_spp(spp.ldw,  "LDW"),
  clean_spp(spp.wab,  "WAB"),
  clean_spp(spp.wind, "WIND")
)

# canonicalizing known misspellings from the raw census/manual-fix data so a
# single species doesn't fragment into multiple `latin` values downstream --
# same class of bug as the spp-vs-latin random-effect fix, just upstream of
# it here. found these by going through genus/species spellings against the
# growth-form audit below.
spp_all <- spp_all %>%
  mutate(
    genera = if_else(genera == "vibrunum", "viburnum", genera),
    species = case_when(
      genera == "ostrya" & species %in% c("viginiana", "virginiata") ~ "virginiana",
      genera == "carpinus" & species == "carolina" ~ "caroliniana",
      genera == "robinia" & species == "psuedoacacia" ~ "pseudoacacia",
      genera == "amelanchier" & species == "humulis" ~ "humilis",
      genera == "amelanchier" & species == "saguinea" ~ "sanguinea",
      TRUE ~ species
    )
  )

spp_all %>% count(site)
spp_all %>% filter(is.na(latin))

spp_all <- spp_all %>%
  mutate(
    latin = case_when(
      !is.na(genera) & !is.na(species) ~ paste(genera, species),
      !is.na(genera) & is.na(species) ~ paste(genera, "sp."),
      TRUE ~ NA_character_
    )
  )
spp_all %>% filter(is.na(latin))

spp_all <- spp_all %>%
  mutate(
    drop_junk = case_when(
      is.na(spp) ~ TRUE,
      is.na(latin) ~ TRUE,
      spp %in% c("unknown", "unk", "xxxx", "deadhw", "deadsw", "uniden", "1", "2") ~ TRUE,
      str_trim(spp) == "" ~ TRUE,
      TRUE ~ FALSE
    )
  )

spp_clean <- spp_all %>%
  filter(!drop_junk)

spp_clean %>% filter(is.na(latin))

spp_clean %>% count(site)
spp_clean %>% filter(str_detect(latin, "sp\\.$")) %>% arrange(site, latin)

spp_clean %>% filter(is.na(myco))

# need to clean those?

spp_clean %>% distinct(myco)
spp_clean %>% distinct(genera)

gymno_genera <- c(
  "abies",
  "picea",
  "pinus",
  "thuja",
  "tsuga",
  "juniperus",
  "larix",
  "pseudotsuga",
  "taxus"
)

spp_clean <- spp_clean %>%
  mutate(
    major_clade = case_when(
      genera %in% gymno_genera ~ "gymnosperm",
      !is.na(genera) ~ "angiosperm",
      TRUE ~ NA_character_
    ),
    conifer_flag = case_when(
      major_clade == "gymnosperm" ~ 1L,
      major_clade == "angiosperm" ~ 0L,
      TRUE ~ NA_integer_
    )
  )

spp_clean %>% count(major_clade)

spp_clean %>%
  filter(major_clade == "gymnosperm") %>%
  arrange(genera, latin)

spp_clean %>%
  filter(major_clade == "angiosperm") %>%
  arrange(genera, latin)



spp_clean <- spp_clean[,c("site", "spp","genera", "species", "latin","myco",
                          "major_clade")]

shrub_genera <- c(
  # original list -- these genera are already fully absent from the final
  # adult tree dataset, i.e. the growth_form == "tree" filter downstream
  # correctly removes them
  "vaccinium",
  "rubus",
  "viburnum",
  "rosa",
  "smilax",
  "lonicera",
  "kalmia",
  "gaultheria",
  "lyonia",
  "ribes",
  "aronia",
  "berberis",
  "euonymus",
  "hedera",
  "parthenocissus",
  "vitis",
  "sambucus",
  "cephalanthus",
  # went through every genus in the 8-site dataset against standard
  # field-guide growth habit -- these were missing from the original list
  # and were passing through misclassified as "tree".
  "lindera",
  "frangula",
  "corylus",
  "hamamelis",
  "rhododendron",
  "ligustrum",
  "dirca",
  "holodiscus",
  "elaeagnus",
  "menziesia",
  "chionanthus",
  "rhus",
  "aralia",
  "oemleria"
  # note: amelanchier, taxus, ilex, crataegus, and alnus are deliberately not
  # genus-level here -- each is a mixed genus (some species tree, some
  # shrub, checked against USFS/Kew per-species accounts) and gets a
  # species-level override below instead.
)

# Woody vines -- not shrubs, but not free-standing canopy competitors either,
# so they get their own category instead of being folded into "tree" or
# "shrub". Both downstream filters in Code_individual_6_10_26.R select on
# growth_form == "tree" or %in% c("tree", "shrub"), so "vine" is cleanly
# excluded from both without any further changes there.
vine_genera <- c("toxicodendron", "campsis")

spp_clean <- spp_clean %>%
  mutate(
    genus = tolower(word(latin, 1)),

    growth_form = case_when(
      genus %in% shrub_genera ~ "shrub",
      genus %in% vine_genera ~ "vine",
      genus == "unidentified" ~ NA_character_,
      !is.na(genus) ~ "tree",
      TRUE ~ NA_character_
    ),

    # alnus, amelanchier, cornus, ilex, prunus, crataegus, and taxus are
    # genuinely mixed genera in this dataset -- some species are canopy
    # trees, others are shrubs -- so genus-level classification gets these
    # wrong regardless of which list they're on. overriding at the species
    # level instead, checked against USFS/Kew per-species accounts.
    # amelanchier humulis/saguinea are misspellings of humilis/sanguinea,
    # already canonicalized upstream, so only the correct spellings appear
    # here.
    growth_form = case_when(
      latin %in% c(
        "alnus incana",
        "alnus viridis",

        "amelanchier alnifolia",
        "amelanchier canadensis",
        "amelanchier humilis",
        "amelanchier sanguinea",
        "amelanchier sp.",

        "cornus drummondii",

        "ilex laevigata",
        "ilex mucronata",
        "ilex verticillata",

        "prunus americana",
        "prunus virginiana"
      ) ~ "shrub",

      latin %in% c(
        "alnus rubra",

        "amelanchier arborea",
        "amelanchier laevis",

        "cornus alternifolia",
        "cornus florida",
        "cornus nuttallii",

        "crataegus pruinosa",
        "crataegus sp",
        "crataegus sp.",
        "crataegus spp.",

        "ilex opaca",

        "prunus avium",
        "prunus pensylvanica",
        "prunus persica",
        "prunus serotina",
        "prunus sp",
        "prunus sp.",

        "taxus brevifolia"
      ) ~ "tree",

      TRUE ~ growth_form
    )
  )

spp_clean %>% count(growth_form)
spp_clean <- spp_clean[,c("site", "spp","genera", "species", "latin","myco",
                          "major_clade", "growth_form")]


write.csv(spp_clean, "site_spp_plus.csv", row.names = FALSE)

