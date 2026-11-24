# Author: Carina Berlingeri
# Purpose: builds the site-level continental environmental variables i use
# elsewhere in the pipeline (envi_sites_pc.csv) -- AET (TerraClimate) as a
# moderator in the models, soil N/C at depth (SoilGrids 2.0, for the C:N
# ratio moderator), and a few site-level topo/pH values that fall back in
# whenever a site's quadrat-level kriged value is missing.
#
# aet is a live extraction below -- rerunning it reproduces the same values
# i've been using the whole time. the soilgrids/topo numbers aren't
# re-pulled live though: i originally got these in 2023, and soilgrids has
# updated its models since then, so querying it again now doesn't give back
# the same numbers. rather than let that quietly change every downstream
# model, i'm keeping the 2023 values fixed below. what's still live code is
# the actual derivation -- the C:N ratios by depth and the 0-30cm means --
# so that math stays fully visible even with the raw inputs frozen.

# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()

library(terra)
library(dplyr)

################################################################################
############################# SITE COORDINATES ##################################
################################################################################
# plot-centroid coordinates for each site -- same coordinates already stored
# in envi_sites_pc.csv.

site_coords <- data.frame(
  site = c("hf", "ldw", "wab", "wind", "serc", "scbi", "tyson", "hal"),
  lon  = c(-72.1755, -86.2181, -88.7945, -121.9558, -76.5594, -78.1454, -90.5575, -78.6377),
  lat  = c(42.5388, 39.2359, 45.5546, 45.8197, 38.8891, 38.8935, 38.5178, 45.2901)
)

################################################################################
############################# AET (TerraClimate) #################################
################################################################################
# source: Terraclimate_aet_2000_2020.nc -- a pre-computed mean-annual actual
# evapotranspiration climatology (2000-2020) from TerraClimate
# (climatologylab.org). not in this repo -- the raw file is ~150MB, over
# github's limit -- so download it from terraclimate and point
# continental_dir at wherever you put it.
#
# extracted as a 5km buffer mean around each site's centroid -- same
# approach i used originally, reproduces the same aet values site by site.

continental_dir <- file.path(project_root, "data", "raw", "continental")

pts <- vect(site_coords, geom = c("lon", "lat"), crs = "EPSG:4326")
site_buffers <- buffer(pts, width = 5000) # 5 km radius

aet_rast <- rast(file.path(continental_dir, "Terraclimate_aet_2000_2020.nc"))
site_coords$aet <- extract(aet_rast, site_buffers, fun = mean, na.rm = TRUE)[, 2]

################################################################################
################## SOIL N/C AT DEPTH + TOPO/pH FALLBACK (frozen, 2023) ##########
################################################################################
# originally pulled from SoilGrids 2.0 (nitrogen, organic carbon, each at
# 0-5/5-15/15-30/30-60cm) and a continental DEM (elevation/slope/northness/
# eastness) plus SoilGrids pH (phh2o_0_5), back in 2023. kept fixed here --
# soilgrids has updated since, so a fresh pull wouldn't match what's already
# in every model that's been run so far.

site_raw <- data.frame(
  site = c("hf", "ldw", "wab", "wind", "serc", "scbi", "tyson", "hal"),

  elevation = c(373, 275, 515.5, 394.5, 14.5, 314, 217, 411),
  slope     = c(1.34420216083527, 2.87960386276245, 2.83939647674561, 2.29685688018799, 0.967407822608948, 5.20473194122314, 3.21882200241089, 2.56645154953003),
  northness = c(0.113925918936729, 0.134097456932068, 0.0359017588198185, 0.259676426649094, -0.544156789779663, 0.149145796895027, 0.063333623111248, -0.0714071989059448),
  eastness  = c(0.0191644728183746, 0.136490002274513, 0.233221650123596, 0.358654886484146, -0.291820794343948, 0.141769871115685, 0.280524611473083, 0.101419240236282),
  phh2o_0_5 = c(4.5, 5.09999990463257, 5.19999980926514, 5.30000019073486, 4.59999990463257, 4.90000009536743, 5.90000009536743, 5.30000019073486),

  nitrogen_0_5   = c(13.6000003814697, 5.40000009536743, 6.69999980926514, 9.39999961853027, 5.90000009536743, 5.69999980926514, 4.5, 7.90000009536743),
  nitrogen_5_15  = c(4.30000019073486, 1.89999997615814, 2.5, 3.09999990463257, 1.79999995231628, 2.20000004768372, 1.5, 3.59999990463257),
  nitrogen_15_30 = c(2, 1, 1.29999995231628, 1.89999997615814, 0.899999976158142, 0.899999976158142, 0.899999976158142, 2.70000004768372),
  nitrogen_30_60 = c(1.70000004768372, 0.699999988079071, 0.899999976158142, 1.10000002384186, 0.600000023841858, 0.5, 0.600000023841858, 2.09999990463257),

  soc_0_5   = c(255.300003051758, 48.7999992370605, 63.4000015258789, 195.100006103516, 97.9000015258789, 118.400001525879, 50.5, 115.5),
  soc_5_15  = c(55.7999992370605, 16.6000003814697, 32.4000015258789, 64.5, 30.5, 37.7999992370605, 16.8999996185303, 65.0999984741211),
  soc_15_30 = c(17.3999996185303, 7.09999990463257, 16.6000003814697, 27, 12.5, 14.3999996185303, 7.30000019073486, 35.2999992370605),
  soc_30_60 = c(9.69999980926514, 3.59999990463257, 7.80000019073486, 15.1999998092651, 7.19999980926514, 5.19999980926514, 4.09999990463257, 20.5)
)

################################################################################
######################## DERIVATION (live, re-executable) #######################
################################################################################
# C:N ratio by depth, and the mean soil C/N + C:N ratio across 0-30cm --
# same formula i use everywhere else: an unweighted mean of the
# 0-5/5-15/15-30cm bands (30-60cm is deeper than 0-30cm, so it's not part
# of this average).

site_soil <- site_raw %>%
  mutate(
    CN_0_5   = soc_0_5   / nitrogen_0_5,
    CN_5_15  = soc_5_15  / nitrogen_5_15,
    CN_15_30 = soc_15_30 / nitrogen_15_30,
    CN_30_60 = soc_30_60 / nitrogen_30_60,

    mean_C_0_30 = rowMeans(cbind(soc_0_5, soc_5_15, soc_15_30), na.rm = TRUE),
    mean_N_0_30 = rowMeans(cbind(nitrogen_0_5, nitrogen_5_15, nitrogen_15_30), na.rm = TRUE),

    CN_0_30 = mean_C_0_30 / mean_N_0_30
  )

################################################################################
############################# COMBINE + SAVE ####################################
################################################################################

envi_sites_pc <- site_coords %>%
  left_join(site_soil, by = "site")

# quick check -- these should match what i've already been using
envi_sites_pc %>%
  select(site, aet, CN_0_30, mean_N_0_30, mean_C_0_30)

write.csv(
  envi_sites_pc,
  file.path(project_root, "data", "raw", "envi_sites_pc.csv"),
  row.names = FALSE
)
