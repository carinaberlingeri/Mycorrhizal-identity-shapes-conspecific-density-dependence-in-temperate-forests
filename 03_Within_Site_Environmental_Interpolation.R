# Author: Carina Berlingeri
# Purpose: builds the within-site environmental covariates (soil chemistry +
# topography) for each of the 8 sites, kriging/interpolating point samples up
# to the quadrat/grid level where needed, then standardizes and combines all
# 8 sites into one table (env_all_standardized.csv)

# Custom Functions:
# 1) krige_to_grid --> kriges one soil variable from point samples onto a set
#    of target locations (a grid or quadrat centers), using an exponential
#    variogram
# 2) read_wab_20m --> reads one of Wabikon's pre-kriged 20m raster CSVs and
#    renames its value column

################################################################################
############## WITHIN SITE ENVIRONMENTAL VARIABLES #############################
################################################################################
library(dplyr)
library(readr)
library(sf)
library(gstat)
library(terra)

# Run this script with your working directory set to the repository root
# (e.g. open the project folder in RStudio, or setwd() to wherever you cloned it).
project_root <- getwd()
cleaning_output_dir <- file.path(project_root, "data", "pipeline_outputs", "03_Individual_cleaning")
env_output_dir <- file.path(project_root, "data", "pipeline_outputs", "02_Within_Site_Environmental")
dir.create(env_output_dir, recursive = TRUE, showWarnings = FALSE)

setwd(file.path(project_root, "data", "environmental"))

krige_to_grid <- function(soil_sf, grid_sf, varname) {

  soil_use <- soil_sf %>%
    filter(!is.na(.data[[varname]]))

  vgm_emp <- variogram(as.formula(paste(varname, "~ 1")), data = soil_use)

  vgm_fit <- fit.variogram(
    vgm_emp,
    model = vgm(
      psill = var(soil_use[[varname]], na.rm = TRUE),
      model = "Exp",
      nugget = 0
    )
  )

  kr <- krige(
    formula = as.formula(paste(varname, "~ 1")),
    locations = soil_use,
    newdata = grid_sf,
    model = vgm_fit
  )

  grid_sf[[paste0(varname, "_krig")]] <- kr$var1.pred
  grid_sf[[paste0(varname, "_var")]]  <- kr$var1.var

  grid_sf
}


##############################
# HALIBURTION 
##############################

hal_elev <- read.csv("Hal_elevation.csv")
hal_soil <- read.csv("hal_soil_etc.csv") #has soil and elevation data in the perfect format (bless Adam)
glimpse(hal_soil)

hal_soil <- hal_soil %>%
  mutate(
    northness = cos(asp * pi / 180),
    eastness  = sin(asp * pi / 180)
  )

hal_env20 <- hal_soil %>%
  transmute(
    quadrat = as.character(p20),
    x = X,
    y = Y,
    
    elevation = ele,
    slope = slp,
    aspect = asp,
    northness = northness,
    eastness = eastness,
    topindx = topindx,
    
    Ca = Ca,
    Mn = Mn,
    Mg = Mg,
    K = K,
    Zn = Zn,
    Cd = Cd,
    pH = pH,
    GWC = GWC
  )

# checks

glimpse(hal_env20)

hal_env20 %>%
  summarize(
    n_quadrats = n(),
    x_min = min(x, na.rm = TRUE),
    x_max = max(x, na.rm = TRUE),
    y_min = min(y, na.rm = TRUE),
    y_max = max(y, na.rm = TRUE),
    elev_min = min(elevation, na.rm = TRUE),
    elev_max = max(elevation, na.rm = TRUE),
    slope_min = min(slope, na.rm = TRUE),
    slope_max = max(slope, na.rm = TRUE),
    north_min = min(northness, na.rm = TRUE),
    north_max = max(northness, na.rm = TRUE),
    east_min = min(eastness, na.rm = TRUE),
    east_max = max(eastness, na.rm = TRUE)
  )

write.csv(hal_env20, "hal_env20.csv", row.names = FALSE)

##############################
# SCBI
##############################
library(readr)
library(dplyr)
library(terra)
library(sf)
library(ggplot2)

scbi_all <- read.csv("CRC_soil nutrients.csv") # soil data on a 10 m grid
scbi_elev <- read.csv("scbi_elev.csv") # elevation data
all_tree  <- read.csv(file.path(cleaning_output_dir, "all_tree.csv")) # tree data, NCI calculations 
dem <- rast("plot_elevation.tif") # SCBI DEM raster
grid20 <- st_read("shapefiles_SCBI/20m_grid.shp") # quadrat grid shapefile

## SCBI grid
# The shapefile gives the official 20 m quadrat polygons.
# STAKE_X and STAKE_Y define the quadrat position in the plot.
# We will use these to create the same quadrat ID format used in the tree data.

names(grid20)
glimpse(grid20)
plot(st_geometry(grid20))
range(scbi_elev$x, na.rm = TRUE)
range(scbi_elev$y, na.rm = TRUE)


## getting x/y  into UTMs (taken off SCBI GitHub)
# known plot corners in UTM 
E_sw <- 747383.614
N_sw <- 4308503.857

E_se <- 747784.399
N_se <- 4308515.935

E_nw <- 747365.051
N_nw <- 4309138.440

# how one meter in local x or y maps into UTM
vx_e <- (E_se - E_sw) / 400
vx_n <- (N_se - N_sw) / 400

vy_e <- (E_nw - E_sw) / 640
vy_n <- (N_nw - N_sw) / 640

# convert local coordinates to UTM
scbi_pts <- scbi_elev %>%
  mutate(
    easting  = E_sw + x * vx_e + y * vy_e,
    northing = N_sw + x * vx_n + y * vy_n
  )

#  visual check
plot(dem)
points(scbi_pts$easting, scbi_pts$northing, pch = 16, col = "red") 

# slope and aspect from the DEM
slope_r  <- terrain(dem, v = "slope", unit = "degrees")
aspect_r <- terrain(dem, v = "aspect", unit = "degrees")

# convert aspect into northness/eastness rasters
north_r <- cos(aspect_r * pi / 180)
east_r  <- sin(aspect_r * pi / 180)

# extract DEM-derived topo values at xy points
# Convert transformed rebar points to a terra vector object
pts <- vect(scbi_pts, geom = c("easting", "northing"))

# extract DEM values at each point
scbi_topo <- scbi_pts %>%
  mutate(
    elevation_dem = extract(dem, pts)[,2],
    slope         = extract(slope_r, pts)[,2],
    aspect        = extract(aspect_r, pts)[,2],
    northness     = extract(north_r, pts)[,2],
    eastness      = extract(east_r, pts)[,2]
  )


# validate DEM elevation against measured elevation
scbi_topo %>%
  summarize(
    elev_cor = cor(elev, elevation_dem, use = "complete.obs"),
    elev_mae = mean(abs(elev - elevation_dem), na.rm = TRUE)
  )

# visual check (soild 1-1)
ggplot(scbi_topo, aes(elev, elevation_dem)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  coord_equal()



# topo table

# use measured elevation from the field survey.
# keep DEM-derived slope, aspect, northness, eastness.
scbi_topo_points <- scbi_topo %>%
  transmute(
    rebar_id,
    x,
    y,
    easting,
    northing,
    elevation = elev,
    slope,
    aspect,
    northness,
    eastness
  )


# quadrat lookup table from the 20 m grid shapefile

# Create centroids for each 20 m quadrat polygon
grid20_cent <- st_centroid(grid20)

# Extract centroid coordinates
xy <- st_coordinates(grid20_cent)

# Build a lookup table matching the tree-data quadrat format
scbi_lookup <- grid20_cent %>%
  mutate(
    quadrat  = as.character(paste0(STAKE_X, sprintf("%02d", STAKE_Y))),
    x_center = xy[,1],
    y_center = xy[,2]
  ) %>%
  st_drop_geometry() %>%
  select(quadrat, STAKE_X, STAKE_Y, PLOT, x_center, y_center)


# get the quadrat IDs used in the tree data
scbi_quadrat <- all_tree %>%
  filter(site == "scbi") %>%
  distinct(quadrat) %>%
  mutate(quadrat = as.character(quadrat)) %>%
  arrange(quadrat)

# merging
scbi_quadrat_coords <- scbi_quadrat %>%
  left_join(scbi_lookup, by = "quadrat")

# check
sum(is.na(scbi_quadrat_coords$x_center))


# aggregate the 10 m soil data up to 20 m quadrats
scbi_soil20 <- scbi_all %>%
  mutate(
    STAKE_X = floor(x / 20) + 1,
    STAKE_Y = floor(y / 20) + 1,
    quadrat = as.character(paste0(STAKE_X, sprintf("%02d", STAKE_Y)))
  ) %>%
  group_by(quadrat, STAKE_X, STAKE_Y) %>%
  summarize(
    Total_N_mean = mean(Total_N_mean, na.rm = TRUE),
    NH4_mean     = mean(NH4_mean, na.rm = TRUE),
    P            = mean(P, na.rm = TRUE),
    pH2          = mean(pH2, na.rm = TRUE),
    pH1          = mean(pH1, na.rm = TRUE),
    Al           = mean(Al, na.rm = TRUE),
    Ca           = mean(Ca, na.rm = TRUE),
    K            = mean(K, na.rm = TRUE),
    Mg           = mean(Mg, na.rm = TRUE),
    Mn           = mean(Mn, na.rm = TRUE),
    ECEC         = mean(ECEC, na.rm = TRUE),
    BS           = mean(BS, na.rm = TRUE),
    .groups = "drop"
  )

# check
nrow(scbi_soil20)


# summarize DEM-derived topo to 20 m quadrat polygons

grid20_vect <- vect(grid20)

elev_mean  <- extract(dem,      grid20_vect, fun = mean, na.rm = TRUE)
slope_mean <- extract(slope_r,  grid20_vect, fun = mean, na.rm = TRUE)
north_mean <- extract(north_r,  grid20_vect, fun = mean, na.rm = TRUE)
east_mean  <- extract(east_r,   grid20_vect, fun = mean, na.rm = TRUE)

scbi_topo20 <- scbi_lookup %>%
  mutate(
    elevation = elev_mean[,2],
    slope     = slope_mean[,2],
    northness = north_mean[,2],
    eastness  = east_mean[,2]
  ) %>%
  select(quadrat, STAKE_X, STAKE_Y, x_center, y_center,
         elevation, slope, northness, eastness)


# build mega table

scbi_env20 <- scbi_topo20 %>%
  left_join(scbi_soil20, by = c("quadrat", "STAKE_X", "STAKE_Y"))

write.csv(scbi_env20, "scbi_env20.csv", row.names = FALSE)


##############################
# TYSON
##############################
ty_env <- read.csv("TRCP_Env_20x20_edited.csv")
colnames(ty_env)

ty_env %>%
  summarise(
    n = n(),
    
    NH4_missing = sum(is.na(NH4_13)),
    NO3_missing = sum(is.na(NO3_13)),
    TIN_missing = sum(is.na(TotN_13)),
    
    NH4min_missing = sum(is.na(NH4min_13)),
    NO3min_missing = sum(is.na(NO3min_13)),
    TotNmin_missing = sum(is.na(TotNmin_13))
  )

glimpse(ty_env)
names(ty_env)

ty_env_clean <- ty_env %>%
  mutate(
    quadrat = as.character(quadrat),
    x = gx25ha,
    y = gy25ha
  ) %>%
  transmute(
    quadrat,
    x, y,
    
    elevation = elev_mean,
    slope = slope,
    northness = cos_aspect,
    eastness = sin_aspect,
    convexity = convexity,
    
    TotN = TotN_13,
    NH4 = NH4_13,
    NO3 = NO3_13,
    
    NH4min = NH4min_13,
    NO3min = NO3min_13,
    TotNmin = TotNmin_13,
    
    P = P_13,
    pH = pHWater_13,
    Al = Al_13,
    Ca = Ca_13,
    K = K_13,
    Mg = Mg_13,
    Mn = Mn_13,
    ECEC = ECEC_13,
    BS = BS_13
  )
# quick na check (tyson is ideal)
data.frame(
  variable = names(ty_env_clean),
  prop_na = sapply(ty_env_clean, function(x) mean(is.na(x)))
) %>%
  arrange(desc(prop_na))


write.csv(ty_env_clean, "tyson_env20.csv", row.names = FALSE)


############
# LDW
############

library(readr)
library(dplyr)
library(sf)
library(gstat)
library(terra)
library(tidyr)

all_tree <- read.csv(file.path(cleaning_output_dir, "all_tree.csv"))
ldw_raw  <- read.csv("ldw_dat_raw.csv")
load("CTFSElev_ldw.rdata") # 5m DEM 
names(CTFSElev_ldw$col)
str(CTFSElev_ldw$col)

# getting quadrats
ldw_quadrat <- all_tree %>%
  filter(site == "ldw") %>%
  distinct(quadrat) %>%
  mutate(
    quadrat_num = as.integer(quadrat),
    quadrat = sprintf("%04d", quadrat_num)   # fix leading zeros
  ) %>%
  arrange(quadrat_num)

ldw_quadrats <- ldw_quadrat %>%
  mutate(
    x_ll = as.numeric(substr(quadrat, 1, 2)) * 20,
    y_ll = as.numeric(substr(quadrat, 3, 4)) * 20,
    x = x_ll + 10,  #getting center
    y = y_ll + 10
  )

# sanity check
ldw_quadrats %>%
  summarize(
    x_min = min(x), x_max = max(x),
    y_min = min(y), y_max = max(y),
    n = n()
  )

# convert soil + quadrats to sf
ldw_soil_sf <- st_as_sf(ldw_raw, coords = c("X", "Y"), remove = FALSE)
ldw_quadrats_sf <- st_as_sf(ldw_quadrats, coords = c("x", "y"), remove = FALSE)

# visual check
plot(st_geometry(ldw_soil_sf), pch = 16, col = "grey")
plot(st_geometry(ldw_quadrats_sf), pch = 16, col = "red", add = TRUE)

# Kriging -- krige_to_grid() is defined at the top of the script
ldw_quadrats_soil <- ldw_quadrats_sf

soil_vars <- c(
  "pH_CaCl","pH_BaCl2","Nmineralization","Nitrification",
  "BrayP","Al","Ca","Fe","K","Mg","Mn","Na","pN","pC"
)

for (v in soil_vars) {
  ldw_quadrats_soil <- krige_to_grid(ldw_soil_sf, ldw_quadrats_soil, v)
}

ldw_quadrats_soil_df <- ldw_quadrats_soil %>% st_drop_geometry()

# check for broken variables (Mg isnt usable)
ldw_quadrats_soil_df %>%
  summarize(across(ends_with("_krig"), ~ sd(.x, na.rm = TRUE))) %>%
  pivot_longer(everything(), names_to = "var", values_to = "sd") %>%
  arrange(sd)

# DEM + topo layers

ldw_dem <- rast(CTFSElev_ldw$col, type = "xyz")

ldw_slope  <- terrain(ldw_dem, "slope", unit = "degrees")
ldw_aspect <- terrain(ldw_dem, "aspect", unit = "degrees")

ldw_north <- cos(ldw_aspect * pi/180)
ldw_east  <- sin(ldw_aspect * pi/180)


# extract topo at quadrat centers
ldw_vect <- vect(ldw_quadrats, geom = c("x","y"))

ldw_topo20 <- ldw_quadrats %>%
  mutate(
    elevation = terra::extract(ldw_dem, ldw_vect)[,2],
    slope     = terra::extract(ldw_slope, ldw_vect)[,2],
    aspect    = terra::extract(ldw_aspect, ldw_vect)[,2],
    northness = terra::extract(ldw_north, ldw_vect)[,2],
    eastness  = terra::extract(ldw_east, ldw_vect)[,2]
  ) %>%
  select(quadrat, elevation, slope, aspect, northness, eastness)

# check
sum(is.na(ldw_topo20$elevation))
sum(is.na(ldw_topo20$slope))


# fixin quadrat IDs before merge

ldw_soil20 <- ldw_quadrats_soil_df %>%
  mutate(quadrat = sprintf("%04d", as.integer(quadrat)))

ldw_topo20 <- ldw_topo20 %>%
  mutate(quadrat = sprintf("%04d", as.integer(quadrat)))

# Merge soil + topo
ldw_env20 <- ldw_soil20 %>%
  left_join(ldw_topo20, by = "quadrat")

# check merge worked
sum(is.na(ldw_env20$elevation))
sum(is.na(ldw_env20$slope))


ldw_env20_clean <- ldw_env20 %>%
  select(
    quadrat,
    x, y,
    elevation,
    slope,
    aspect,
    northness,
    eastness,
    everything()
  )

glimpse(ldw_env20_clean)

write.csv(ldw_env20_clean, "ldw_env20.csv", row.names = FALSE)
ldw_env20 <- read.csv("ldw_env20.csv")
names(ldw_env20)
ldw_env20$Mg_krig <- NA

write.csv(ldw_env20, "ldw_env20.csv", row.names = FALSE)

###########
# WIND
###########
library(readr)
library(dplyr)
library(tidyr)
library(sf)
library(gstat)

wfdp_soil <- read.csv("WFDP_SOIL_NUTRIENTS.csv")
wfdp_grid <- read.csv("WFDP_Grid.csv")


wfdp_na_summary <- wfdp_soil %>%
  summarise(
    across(
      everything(),
      ~ if (is.character(.)) {
        sum(is.na(.) | . == "NULL")
      } else {
        sum(is.na(.))
      }
    )
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "variable",
    values_to = "n_missing"
  ) %>%
  arrange(desc(n_missing))

print(wfdp_na_summary, n = Inf)


wfdp_soil_clean <- wfdp_soil %>%
  select(
    SAMPLE_NUM,
    SAMPLE_ID,
    TYPE,
    PLOT_X,
    PLOT_Y,
    SURVEY_YEAR,
    pH_water,
    pH_CaCl2,
    pH_BaCl2,
    BrayP_mg_per_kg,
    NH4_mgN_per_kg,
    NO3_mgN_per_kg,
    Inorg_N_mgN_per_kg,
    Al_mg_per_kg,
    Ca_mg_per_kg,
    Fe_mg_per_kg,
    K_mg_per_kg,
    Mg_mg_per_kg,
    Mn_mg_per_kg,
    Na_mg_per_kg,
    TEB_cmolc_per_kg,
    ECEC_cmolc_per_kg,
    Base_sat_percent
  ) %>%
  filter(!is.na(PLOT_X), !is.na(PLOT_Y))

# weird grid empty rows (same for WR census dat)
wfdp_grid_clean <- wfdp_grid %>%
  filter(
    !is.na(PLOT_X),
    !is.na(PLOT_Y),
    !is.na(POINT),
    POINT != ""
  )

# checks
glimpse(wfdp_grid_clean)
summary(wfdp_grid_clean$UTM_Z)
nrow(wfdp_grid_clean)

range(wfdp_grid_clean$PLOT_X, na.rm = TRUE)
range(wfdp_grid_clean$PLOT_Y, na.rm = TRUE)
head(wfdp_grid_clean$POINT, 20)

# spatial objects
wfdp_soil_sf <- st_as_sf(
  wfdp_soil_clean,
  coords = c("PLOT_X", "PLOT_Y"),
  remove = FALSE
)

wfdp_grid_sf <- st_as_sf(
  wfdp_grid_clean,
  coords = c("PLOT_X", "PLOT_Y"),
  remove = FALSE
)

# Optional visual check
plot(st_geometry(wfdp_soil_sf), pch = 16, col = "grey")
plot(st_geometry(wfdp_grid_sf), pch = 16, col = "red", add = TRUE)


# kriging -- krige_to_grid() is defined at the top of the script

wfdp_grid_soil <- wfdp_grid_sf

soil_vars <- c(
  "pH_water",
  "pH_CaCl2",
  "pH_BaCl2",
  "BrayP_mg_per_kg",
  "NH4_mgN_per_kg",
  "NO3_mgN_per_kg",
  "Inorg_N_mgN_per_kg",
  "Al_mg_per_kg",
  "Ca_mg_per_kg",
  "Fe_mg_per_kg",
  "K_mg_per_kg",
  "Mg_mg_per_kg",
  "Mn_mg_per_kg",
  "Na_mg_per_kg",
  "TEB_cmolc_per_kg",
  "ECEC_cmolc_per_kg",
  "Base_sat_percent"
)

failed_vars <- character(0)

for (v in soil_vars) {
  out <- try(
    krige_to_grid(
      soil_sf = wfdp_soil_sf,
      grid_sf = wfdp_grid_soil,
      varname = v
    ),
    silent = TRUE
  )
  
  if (!inherits(out, "try-error")) {
    wfdp_grid_soil <- out
    message("Finished: ", v)
  } else {
    failed_vars <- c(failed_vars, v)
    message("Failed: ", v)
  }
}

failed_vars #(Mg, same with LDW)

wfdp_grid_soil_df <- wfdp_grid_soil %>%
  st_drop_geometry()

# Mn_mg_per_kg doesn't throw an error like Mg/Fe do, but its kriged output is
# completely flat (sd = 0 across all grid cells) -- a degenerate result, not a
# real interpolation. try() doesn't catch this since kriging "succeeds"
# technically, so overriding it to NA here -- same treatment as the variables
# that fail outright. checked this against the real data.
wfdp_grid_soil_df$Mn_mg_per_kg_krig <- NA_real_

#check

wfdp_grid_soil_df %>%
  summarise(
    across(ends_with("_krig"), ~ sum(is.na(.)))
  )

# spread of kriged variables
wfdp_grid_soil_df %>%
  summarise(
    across(ends_with("_krig"), ~ sd(.x, na.rm = TRUE))
  ) %>%
  pivot_longer(
    everything(),
    names_to = "variable",
    values_to = "sd"
  ) %>%
  arrange(sd)


wfdp_grid_soil_df %>%
  summarise(
    pH_min = min(pH_CaCl2_krig, na.rm = TRUE),
    pH_max = max(pH_CaCl2_krig, na.rm = TRUE),
    BrayP_min = min(BrayP_mg_per_kg_krig, na.rm = TRUE),
    BrayP_max = max(BrayP_mg_per_kg_krig, na.rm = TRUE),
    InorgN_min = min(Inorg_N_mgN_per_kg_krig, na.rm = TRUE),
    InorgN_max = max(Inorg_N_mgN_per_kg_krig, na.rm = TRUE)
  )


# building soil df
wind_env20 <- wfdp_grid_soil_df %>%
  transmute(
    quadrat = as.character(POINT),
    x = PLOT_X,
    y = PLOT_Y,
    utm_x = UTM_X,
    utm_y = UTM_Y,
    utm_z = UTM_Z,
    
    pH_water = if ("pH_water_krig" %in% names(wfdp_grid_soil_df)) pH_water_krig else NA_real_,
    pH_CaCl2 = if ("pH_CaCl2_krig" %in% names(wfdp_grid_soil_df)) pH_CaCl2_krig else NA_real_,
    pH_BaCl2 = if ("pH_BaCl2_krig" %in% names(wfdp_grid_soil_df)) pH_BaCl2_krig else NA_real_,
    
    BrayP_mg_per_kg = if ("BrayP_mg_per_kg_krig" %in% names(wfdp_grid_soil_df)) BrayP_mg_per_kg_krig else NA_real_,
    NH4_mgN_per_kg = if ("NH4_mgN_per_kg_krig" %in% names(wfdp_grid_soil_df)) NH4_mgN_per_kg_krig else NA_real_,
    NO3_mgN_per_kg = if ("NO3_mgN_per_kg_krig" %in% names(wfdp_grid_soil_df)) NO3_mgN_per_kg_krig else NA_real_,
    Inorg_N_mgN_per_kg = if ("Inorg_N_mgN_per_kg_krig" %in% names(wfdp_grid_soil_df)) Inorg_N_mgN_per_kg_krig else NA_real_,
    
    Al_mg_per_kg = if ("Al_mg_per_kg_krig" %in% names(wfdp_grid_soil_df)) Al_mg_per_kg_krig else NA_real_,
    Ca_mg_per_kg = if ("Ca_mg_per_kg_krig" %in% names(wfdp_grid_soil_df)) Ca_mg_per_kg_krig else NA_real_,
    Fe_mg_per_kg = if ("Fe_mg_per_kg_krig" %in% names(wfdp_grid_soil_df)) Fe_mg_per_kg_krig else NA_real_,
    K_mg_per_kg = if ("K_mg_per_kg_krig" %in% names(wfdp_grid_soil_df)) K_mg_per_kg_krig else NA_real_,
    Mg_mg_per_kg = if ("Mg_mg_per_kg_krig" %in% names(wfdp_grid_soil_df)) Mg_mg_per_kg_krig else NA_real_,
    Mn_mg_per_kg = if ("Mn_mg_per_kg_krig" %in% names(wfdp_grid_soil_df)) Mn_mg_per_kg_krig else NA_real_,
    Na_mg_per_kg = if ("Na_mg_per_kg_krig" %in% names(wfdp_grid_soil_df)) Na_mg_per_kg_krig else NA_real_,
    
    TEB_cmolc_per_kg = if ("TEB_cmolc_per_kg_krig" %in% names(wfdp_grid_soil_df)) TEB_cmolc_per_kg_krig else NA_real_,
    ECEC_cmolc_per_kg = if ("ECEC_cmolc_per_kg_krig" %in% names(wfdp_grid_soil_df)) ECEC_cmolc_per_kg_krig else NA_real_,
    Base_sat_percent = if ("Base_sat_percent_krig" %in% names(wfdp_grid_soil_df)) Base_sat_percent_krig else NA_real_
  )

# checks

glimpse(wind_env20)

wind_env20 %>%
  summarise(
    x_min = min(x, na.rm = TRUE),
    x_max = max(x, na.rm = TRUE),
    y_min = min(y, na.rm = TRUE),
    y_max = max(y, na.rm = TRUE),
    pH_min = min(pH_CaCl2, na.rm = TRUE),
    pH_max = max(pH_CaCl2, na.rm = TRUE)
  )

write.csv(wind_env20, "wind_env20.csv", row.names = FALSE)

# Topographic variables 
wind_grid_topo <- wfdp_grid_clean %>%
  mutate(
    x20 = round(PLOT_X / 20) * 20,
    y20 = round(PLOT_Y / 20) * 20
  ) %>%
  select(POINT, PLOT_X, PLOT_Y, UTM_X, UTM_Y, UTM_Z, x20, y20)

# checks
sort(unique(wind_grid_topo$x20))[1:10]
sort(unique(wind_grid_topo$y20))[1:10]


# building a  20 m elevation raster from the rounded grid

wind_dem20 <- rast(
  wind_grid_topo %>% select(x20, y20, UTM_Z),
  type = "xyz",
  crs = ""
)

plot(wind_dem20)


# slope and aspect from the 20 m elevation grid
wind_slope20  <- terrain(wind_dem20, v = "slope", unit = "degrees")
wind_aspect20 <- terrain(wind_dem20, v = "aspect", unit = "degrees")

wind_north20 <- cos(wind_aspect20 * pi / 180)
wind_east20  <- sin(wind_aspect20 * pi / 180)

plot(wind_slope20)
plot(wind_aspect20)



# Extract topo at the rounded 20 m grid point locations

wind_pts20 <- vect(
  wind_grid_topo,
  geom = c("x20", "y20")
)

wind_topo20 <- wind_grid_topo %>%
  mutate(
    elevation = terra::extract(wind_dem20, wind_pts20)[,2],
    slope     = terra::extract(wind_slope20, wind_pts20)[,2],
    aspect    = terra::extract(wind_aspect20, wind_pts20)[,2],
    northness = terra::extract(wind_north20, wind_pts20)[,2],
    eastness  = terra::extract(wind_east20, wind_pts20)[,2]
  ) %>%
  transmute(
    quadrat = as.character(POINT),
    x = PLOT_X,
    y = PLOT_Y,
    utm_x = UTM_X,
    utm_y = UTM_Y,
    elevation,
    slope,
    aspect,
    northness,
    eastness
  )

# Quick checks
wind_topo20 %>%
  summarize(
    elev_min = min(elevation, na.rm = TRUE),
    elev_max = max(elevation, na.rm = TRUE),
    slope_min = min(slope, na.rm = TRUE),
    slope_max = max(slope, na.rm = TRUE),
    aspect_min = min(aspect, na.rm = TRUE),
    aspect_max = max(aspect, na.rm = TRUE)
  )

sum(is.na(wind_topo20$elevation))
sum(is.na(wind_topo20$slope))
sum(is.na(wind_topo20$aspect))

wind_env20 <- read.csv("wind_env20.csv")

wind_env20 <- wind_env20 %>%
  mutate(quadrat = as.character(quadrat)) %>%
  left_join(
    wind_topo20 %>%
      mutate(quadrat = as.character(quadrat)) %>%
      select(quadrat, elevation, slope, aspect, northness, eastness),
    by = "quadrat"
  )

glimpse(wind_env20)

wind_env20 %>%
  summarize(
    elev_min = min(elevation, na.rm = TRUE),
    elev_max = max(elevation, na.rm = TRUE),
    slope_min = min(slope, na.rm = TRUE),
    slope_max = max(slope, na.rm = TRUE),
    aspect_min = min(aspect, na.rm = TRUE),
    aspect_max = max(aspect, na.rm = TRUE)
  )

sum(is.na(wind_env20$elevation))
sum(is.na(wind_env20$slope)) # probs bc i dervived it from the neighboring points and these are the values along the edge, shouldnt be an issue with the edge effect situation.
sum(is.na(wind_env20$aspect))

write.csv(wind_env20, "wind_env20.csv", row.names = FALSE)
########
# SERC
########

library(readr)
library(dplyr)
library(tidyr)
library(sf)
library(gstat)
library(terra)

all_tree <- read.csv(file.path(cleaning_output_dir, "all_tree.csv"))
serc_elev_tree <- read.csv("SERC_census3_elev_apr_2026.csv")
serc_soil <- read.csv("SERCnutrients_coords.csv")

############################################
# DEM topo
############################################

serc_dem <- rast("SERC_MD_LiDAR_DEM_m.tif")

serc_slope  <- terrain(serc_dem, v = "slope", unit = "degrees")
serc_aspect <- terrain(serc_dem, v = "aspect", unit = "degrees")

serc_north <- cos(serc_aspect * pi / 180)
serc_east  <- sin(serc_aspect * pi / 180)

############################################
# Build topo grid
############################################

# IMPORTANT:
# quadrat = the real SERC tree quadrat ID used in all_tree
# quadrat20 = spatial 20 m cell used for topo/soil interpolation
# We keep BOTH, but final merge uses quadrat.

serc_topo_tree <- serc_elev_tree %>%
  mutate(
    quadrat = as.character(QuadratNam),
    x20_ll = floor(PX / 20) * 20,
    y20_ll = floor(PY / 20) * 20,
    quadrat20 = paste0(x20_ll, "_", y20_ll)
  )

serc_topo20 <- serc_topo_tree %>%
  group_by(quadrat, quadrat20, x20_ll, y20_ll) %>%
  summarize(
    x = first(x20_ll) + 10,
    y = first(y20_ll) + 10,
    utm_x = mean(UTMX_TREES, na.rm = TRUE),
    utm_y = mean(UTMY_TREES, na.rm = TRUE),
    lon = mean(Longitude, na.rm = TRUE),
    lat = mean(Latitude, na.rm = TRUE),
    elevation = mean(Elevation, na.rm = TRUE),
    n_trees = n(),
    .groups = "drop"
  )

serc_topo20_sf <- st_as_sf(
  serc_topo20,
  coords = c("lon", "lat"),
  crs = 4326,
  remove = FALSE
)

serc_topo20_sf_md <- st_transform(serc_topo20_sf, crs(serc_dem))

plot(serc_dem)
plot(st_geometry(serc_topo20_sf_md), add = TRUE, col = "red", pch = 16)

serc_pts_md <- vect(serc_topo20_sf_md)

serc_topo20 <- serc_topo20 %>%
  mutate(
    elevation_dem = terra::extract(serc_dem, serc_pts_md)[,2],
    slope         = terra::extract(serc_slope, serc_pts_md)[,2],
    aspect        = terra::extract(serc_aspect, serc_pts_md)[,2],
    northness     = terra::extract(serc_north, serc_pts_md)[,2],
    eastness      = terra::extract(serc_east, serc_pts_md)[,2]
  )

serc_topo20 %>%
  summarize(
    n_cells = n(),
    elev_field_missing = sum(is.na(elevation)),
    elev_dem_missing = sum(is.na(elevation_dem)),
    slope_missing = sum(is.na(slope)),
    aspect_missing = sum(is.na(aspect)),
    northness_missing = sum(is.na(northness)),
    eastness_missing = sum(is.na(eastness))
  )

############################################
# Soil
############################################

serc_soil_raw <- serc_soil %>%
  mutate(
    quadrat_soil = as.character(QUADRAT),
    x20_ll = floor(Correct_X / 20) * 20,
    y20_ll = floor(Correct_Y / 20) * 20,
    quadrat20 = paste0(x20_ll, "_", y20_ll)
  )

serc_soil_krig_input <- serc_soil_raw %>%
  group_by(Correct_X, Correct_Y) %>%
  summarize(
    PH_H20_SE = mean(PH_H20_SE, na.rm = TRUE),
    PH_CALC2_SE = mean(PH_CALC2_SE, na.rm = TRUE),
    BRAY_P_SE = mean(BRAY_P_SE, na.rm = TRUE),
    NH4_SE = mean(NH4_SE, na.rm = TRUE),
    NO3_SE = mean(NO3_SE, na.rm = TRUE),
    TIN_SE = mean(TIN_SE, na.rm = TRUE),
    NH4_MIN_SE = mean(NH4_MIN_SE, na.rm = TRUE),
    NO3_MIN_SE = mean(NO3_MIN_SE, na.rm = TRUE),
    TOTAL_N_MIN_SE = mean(TOTAL_N_MIN_SE, na.rm = TRUE),
    AL_SE = mean(AL_SE, na.rm = TRUE),
    CA_SE = mean(CA_SE, na.rm = TRUE),
    FE_SE = mean(FE_SE, na.rm = TRUE),
    K_SE = mean(K_SE, na.rm = TRUE),
    MG_SE = mean(MG_SE, na.rm = TRUE),
    MN_SE = mean(MN_SE, na.rm = TRUE),
    NA_SE = mean(NA_SE, na.rm = TRUE),
    TEB_SE = mean(TEB_SE, na.rm = TRUE),
    ECEC_SE = mean(ECEC_SE, na.rm = TRUE),
    BS_SE = mean(BS_SE, na.rm = TRUE),
    n_raw = n(),
    .groups = "drop"
  )

serc_soil_sf <- st_as_sf(
  serc_soil_krig_input,
  coords = c("Correct_X", "Correct_Y"),
  remove = FALSE
)

serc_grid20_sf <- st_as_sf(
  serc_topo20,
  coords = c("x", "y"),
  remove = FALSE
)

plot(st_geometry(serc_soil_sf), pch = 16, col = "grey")
plot(st_geometry(serc_grid20_sf), pch = 16, col = "red", add = TRUE)

############################################
# Krige soil variables -- krige_to_grid() is defined at the top of the script
############################################

serc_grid20_soil <- serc_grid20_sf

soil_vars <- c(
  "PH_H20_SE",
  "PH_CALC2_SE",
  "BRAY_P_SE",
  "NH4_SE",
  "NO3_SE",
  "TIN_SE",
  "NH4_MIN_SE",
  "NO3_MIN_SE",
  "TOTAL_N_MIN_SE",
  "AL_SE",
  "CA_SE",
  "FE_SE",
  "K_SE",
  "MG_SE",
  "MN_SE",
  "NA_SE",
  "TEB_SE",
  "ECEC_SE",
  "BS_SE"
)

failed_vars <- character(0)

for (v in soil_vars) {
  out <- try(
    krige_to_grid(
      soil_sf = serc_soil_sf,
      grid_sf = serc_grid20_soil,
      varname = v
    ),
    silent = TRUE
  )
  
  if (!inherits(out, "try-error")) {
    serc_grid20_soil <- out
    message("Finished: ", v)
  } else {
    failed_vars <- c(failed_vars, v)
    message("Failed: ", v)
  }
}

failed_vars

serc_grid20_soil_df <- serc_grid20_soil %>%
  st_drop_geometry()

# AL_SE doesn't throw an error like the variables in failed_vars, but its
# variogram fit fails to converge ("singular model in variogram fit") despite
# real raw data existing (149 real measurements, genuine spatial structure in
# the empirical variogram) -- the fit collapses to a degenerate psill=0 model,
# producing a completely empty (all-NA) kriged column. leaving it as NA
# rather than fixing the fit -- same treatment as a failed_vars variable,
# just caught manually since try() didn't catch it.
serc_grid20_soil_df$AL_SE_krig <- NA_real_

serc_grid20_soil_df %>%
  summarize(across(ends_with("_krig"), ~ sum(is.na(.))))

serc_grid20_soil_df %>%
  summarize(across(ends_with("_krig"), ~ sd(.x, na.rm = TRUE))) %>%
  pivot_longer(everything(), names_to = "var", values_to = "sd") %>%
  arrange(sd)

############################################
# Final SERC environmental table
############################################

serc_env20 <- serc_grid20_soil_df %>%
  transmute(
    site = "serc",
    quadrat = as.character(quadrat),
    quadrat20 = quadrat20,
    x = x,
    y = y,
    
    elevation = elevation,
    elevation_dem = elevation_dem,
    slope = slope,
    aspect = aspect,
    northness = northness,
    eastness = eastness,
    
    pH_H2O = PH_H20_SE_krig,
    pH_CaCl2 = PH_CALC2_SE_krig,
    Bray_P = BRAY_P_SE_krig,
    NH4 = NH4_SE_krig,
    NO3 = NO3_SE_krig,
    TIN = TIN_SE_krig,
    NH4_min = NH4_MIN_SE_krig,
    NO3_min = NO3_MIN_SE_krig,
    Total_N_min = TOTAL_N_MIN_SE_krig,
    
    Al = AL_SE_krig,
    Ca = CA_SE_krig,
    Fe = FE_SE_krig,
    K = K_SE_krig,
    Mg = MG_SE_krig,
    Mn = MN_SE_krig,
    Na = NA_SE_krig,
    TEB = TEB_SE_krig,
    ECEC = ECEC_SE_krig,
    BS = BS_SE_krig
  )




write.csv(serc_env20, "serc_env20.csv", row.names = FALSE)

############################################
# Standardized SERC table
############################################

serc_env_std <- serc_env20 %>%
  transmute(
    site = "serc",
    quadrat = as.character(quadrat),
    x = x,
    y = y,
    
    elevation = elevation,
    elevation_dem = elevation_dem,
    slope = slope,
    aspect = aspect,
    northness = northness,
    eastness = eastness,
    
    pH = pH_CaCl2,
    pH_H2O = pH_H2O,
    pH_CaCl2 = pH_CaCl2,
    pH_BaCl2 = NA_real_,
    
    TotN = NA_real_,
    NH4 = NH4,
    NO3 = NO3,
    TIN = TIN,
    NH4_min = NH4_min,
    NO3_min = NO3_min,
    Total_N_min = Total_N_min,
    
    P = Bray_P,
    Al = Al,
    Ca = Ca,
    Fe = Fe,
    K = K,
    Mg = Mg,
    Mn = Mn,
    Na = Na,
    TEB = TEB,
    ECEC = ECEC,
    BS = BS,
    
    convexity = NA_real_,
    topindx = NA_real_,
    GWC = NA_real_,
    Zn = NA_real_,
    Cd = NA_real_
  )


# SERC must be one row per real tree quadrat before joining to all_tree
serc_env_std <- serc_env_std %>%
  group_by(site, quadrat) %>%
  summarise(
    across(where(is.numeric), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    across(where(is.numeric), ~ ifelse(is.nan(.x), NA_real_, .x))
  )

# check: should be no duplicates
serc_env_std %>%
  count(site, quadrat) %>%
  filter(n > 1)

# check match to tree quadrats
all_tree %>%
  filter(site == "serc") %>%
  distinct(quadrat) %>%
  mutate(quadrat = as.character(quadrat)) %>%
  anti_join(
    serc_env_std %>% distinct(quadrat),
    by = "quadrat"
  )

############################################
# checks
############################################

serc_env_std %>%
  summarize(
    n_quadrats = n(),
    pH_missing = sum(is.na(pH)),
    elev_missing = sum(is.na(elevation)),
    elev_dem_missing = sum(is.na(elevation_dem)),
    slope_missing = sum(is.na(slope)),
    P_missing = sum(is.na(P)),
    Ca_missing = sum(is.na(Ca))
  )

# Does this now match all_tree SERC quadrats?

serc_tree_quads <- all_tree %>%
  filter(site == "serc") %>%
  distinct(quadrat) %>%
  mutate(quadrat = as.character(quadrat))

serc_env_quads <- serc_env_std %>%
  distinct(quadrat) %>%
  mutate(quadrat = as.character(quadrat))

inner_join(serc_tree_quads, serc_env_quads, by = "quadrat") %>%
  nrow()

anti_join(serc_tree_quads, serc_env_quads, by = "quadrat") %>%
  slice_head(n = 30)


############################################
# save
############################################

write.csv(serc_env_std, "serc_env_std.csv", row.names = FALSE)


################################################################################
# WABIKON
################################################################################

wab_dir <- "Berlingeri/Wabikon kriged values"

read_wab_20m <- function(filename, new_name) {
  read.csv(file.path(wab_dir, filename)) %>%
    transmute(
      x = x,
      y = y,
      !!new_name := z
    )
}

wab_soil20 <- read_wab_20m("pHCaCl2-20m.csv", "pH_CaCl2") %>%
  left_join(read_wab_20m("pHH2O-20m.csv", "pH_H2O"), by = c("x", "y")) %>%
  left_join(read_wab_20m("pHBaCl2-20m.csv", "pH_BaCl2"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BrayP-20m.csv", "P"), by = c("x", "y")) %>%
  left_join(read_wab_20m("NH4-20m.csv", "NH4"), by = c("x", "y")) %>%
  left_join(read_wab_20m("NO3-20m.csv", "NO3"), by = c("x", "y")) %>%
  left_join(read_wab_20m("TotalinorganicN-20m.csv", "TIN"), by = c("x", "y")) %>%
  left_join(read_wab_20m("TotalNmin-20m.csv", "Total_N_min"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BaCl2Al-20m.csv", "Al"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BaCl2Ca-20m.csv", "Ca"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BaCl2Fe-20m.csv", "Fe"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BaCl2K-20m.csv", "K"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BaCl2Mg-20m.csv", "Mg"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BaCl2Mn-20m.csv", "Mn"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BaCl2Na-20m.csv", "Na"), by = c("x", "y")) %>%
  left_join(read_wab_20m("TEB-20m.csv", "TEB"), by = c("x", "y")) %>%
  left_join(read_wab_20m("ECEC-20m.csv", "ECEC"), by = c("x", "y")) %>%
  left_join(read_wab_20m("BS-20m.csv", "BS"), by = c("x", "y"))

wab_topo_raw <- read.csv("Berlingeri/Wabikon_Quads_topo.csv")
names(wab_topo_raw) <- make.names(names(wab_topo_raw))

wab_topo20 <- wab_topo_raw %>%
  transmute(
    site = "wab",
    quadrat = as.character(Quad),
    
    x = Column * 20 + 10,
    y = Row * 20 + 10,
    
    elevation = Elevation,
    slope_n = Slope.N,
    slope_e = Slope.E,
    slope = sqrt(slope_n^2 + slope_e^2),
    aspect = (atan2(slope_e, slope_n) * 180 / pi + 360) %% 360,
    northness = cos(aspect * pi / 180),
    eastness = sin(aspect * pi / 180),
    
    utm_northing = UTM.Z16.Northing,
    utm_easting = UTM.Z16.Easting,
    latitude = Latitude,
    longitude = Longitude
  )

wab_env20 <- wab_topo20 %>%
  left_join(wab_soil20, by = c("x", "y"))

wab_env20 %>%
  summarise(
    n = n(),
    missing_pH = sum(is.na(pH_CaCl2)),
    missing_TIN = sum(is.na(TIN)),
    missing_elevation = sum(is.na(elevation))
  )

wab_env20 %>%
  filter(is.na(TIN)) %>%
  select(quadrat, x, y) %>%
  head(20)

range(wab_env20$x[is.na(wab_env20$TIN)])
range(wab_env20$y[is.na(wab_env20$TIN)])

wab_env_std <- wab_env20 %>%
  transmute(
    site = "wab",
    quadrat = as.character(quadrat),
    x = x,
    y = y,
    
    elevation = elevation,
    slope = slope,
    aspect = aspect,
    northness = northness,
    eastness = eastness,
    
    pH = pH_CaCl2,
    pH_H2O = pH_H2O,
    pH_CaCl2 = pH_CaCl2,
    pH_BaCl2 = pH_BaCl2,
    
    TotN = NA_real_,
    NH4 = NH4,
    NO3 = NO3,
    TIN = TIN,
    NH4_min = NA_real_,
    NO3_min = NA_real_,
    Total_N_min = Total_N_min,
    
    P = P,
    Al = Al,
    Ca = Ca,
    Fe = Fe,
    K = K,
    Mg = Mg,
    Mn = Mn,
    Na = Na,
    TEB = TEB,
    ECEC = ECEC,
    BS = BS,
    
    convexity = NA_real_,
    topindx = NA_real_,
    GWC = NA_real_,
    Zn = NA_real_,
    Cd = NA_real_
  )

write.csv(wab_env20, "wab_env20.csv", row.names = FALSE)
write.csv(wab_env_std, "wab_env_std.csv", row.names = FALSE)



######################################################################################################

wind_env20 <- read.csv("wind_env20.csv")
serc_env_std <- read.csv("serc_env_std.csv")
scbi_env20 <- read.csv("scbi_env20.csv")
hal_env20 <- read.csv("hal_env20.csv")
tyson_env20 <- read.csv("tyson_env20.csv")
ldw_env20 <- read.csv("ldw_env20.csv")
topo_subplots <- read.csv("topo_subplots.csv") # HF fallback only

# HF has no soil-chemistry source and used to be left out of env_all
# entirely, meaning every HF tree silently dropped out of any model requiring
# env_pH/env_elevation/env_slope. topo_subplots.csv actually has real,
# non-degenerate topography for HF (875 quadrats -- checked it against the
# real HF tree data, all 799 real HF tree quadrats have a match). HF still
# won't have soil chemistry (pH, N, P, etc. -- no source exists for those),
# but it can at least get real within-site elevation/slope/aspect instead of
# nothing at all.
hf_env20 <- topo_subplots %>%
  filter(site == "hf") %>%
  transmute(
    quadrat = as.character(quadrat),
    x = x,
    y = y,
    elevation = elevation,
    slope = slope,
    aspect = aspect,
    northness = northness,
    eastness = eastness
  )

cat("HF topo quadrats built from topo_subplots.csv:", nrow(hf_env20), "\n")
wab_env_std <- read.csv("wab_env_std.csv")
all_tree <- read.csv(file.path(cleaning_output_dir, "all_tree.csv")) # main df with all NCI components & all sites

names(wind_env20)
glimpse(wind_env20)


names(scbi_env20)
glimpse(scbi_env20)

names(hal_env20)
glimpse(hal_env20)

names(tyson_env20)
glimpse(tyson_env20)

names(ldw_env20)
glimpse(ldw_env20)

names(topo_subplots)
glimpse(topo_subplots)

names(all_tree)
glimpse(all_tree)




################################################################################
# STANDARDIZE SITE ENV TABLES
################################################################################

library(dplyr)
##############
# WIND
##############

wind_env_std <- wind_env20 %>%
  transmute(
    site = "wind",
    quadrat = as.character(quadrat),
    x = x,
    y = y,
    
    elevation = elevation,
    slope = slope,
    aspect = aspect,
    northness = northness,
    eastness = eastness,
    
    pH = pH_CaCl2,
    pH_H2O = pH_water,
    pH_CaCl2 = pH_CaCl2,
    pH_BaCl2 = pH_BaCl2,
    
    TotN = NA_real_,
    NH4 = NH4_mgN_per_kg,
    NO3 = NO3_mgN_per_kg,
    TIN = Inorg_N_mgN_per_kg,
    NH4_min = NA_real_,
    NO3_min = NA_real_,
    Total_N_min = NA_real_,
    
    P = BrayP_mg_per_kg,
    Al = Al_mg_per_kg,
    Ca = Ca_mg_per_kg,
    Fe = Fe_mg_per_kg,
    K = K_mg_per_kg,
    Mg = Mg_mg_per_kg,
    Mn = Mn_mg_per_kg,
    Na = Na_mg_per_kg,
    TEB = TEB_cmolc_per_kg,
    ECEC = ECEC_cmolc_per_kg,
    BS = Base_sat_percent,
    
    convexity = NA_real_,
    topindx = NA_real_,
    GWC = NA_real_,
    Zn = NA_real_,
    Cd = NA_real_
  )

# failed variables
wind_env_std$Fe <- NA
wind_env_std$Mg <- NA

#------------------------------------------------------------------------------
# 2. SERC ALREADY DONE
#------------------------------------------------------------------------------

#------------------------------------------------------------------------------
# 3. SCBI
#------------------------------------------------------------------------------

scbi_env_std <- scbi_env20 %>%
  transmute(
    site = "scbi",
    quadrat = as.character(quadrat),
    x = x_center,
    y = y_center,
    
    elevation = elevation,
    slope = slope,
    aspect = NA_real_,
    northness = northness,
    eastness = eastness,
    
    pH = pH2,
    pH_H2O = pH1,
    pH_CaCl2 = pH2,
    pH_BaCl2 = NA_real_,
    
    TotN = NA_real_,
    NH4 = NH4_mean,
    NO3 = NA_real_,
    TIN = Total_N_mean,
    NH4_min = NA_real_,
    NO3_min = NA_real_,
    Total_N_min = NA_real_,
    
    P = P,
    Al = Al,
    Ca = Ca,
    Fe = NA_real_,
    K = K,
    Mg = Mg,
    Mn = Mn,
    Na = NA_real_,
    TEB = NA_real_,
    ECEC = ECEC,
    BS = BS,
    
    convexity = NA_real_,
    topindx = NA_real_,
    GWC = NA_real_,
    Zn = NA_real_,
    Cd = NA_real_
  )

#------------------------------------------------------------------------------
# 4. HAL
#------------------------------------------------------------------------------

hal_env_std <- hal_env20 %>%
  transmute(
    site = "hal",
    quadrat = as.character(quadrat),
    x = x,
    y = y,
    
    elevation = elevation,
    slope = slope,
    aspect = aspect,
    northness = northness,
    eastness = eastness,
    
    pH = pH,
    pH_H2O = NA_real_,
    pH_CaCl2 = pH,
    pH_BaCl2 = NA_real_,
    
    TotN = NA_real_,
    NH4 = NA_real_,
    NO3 = NA_real_,
    TIN = NA_real_,
    NH4_min = NA_real_,
    NO3_min = NA_real_,
    Total_N_min = NA_real_,
    
    P = NA_real_,
    Al = NA_real_,
    Ca = Ca,
    Fe = NA_real_,
    K = K,
    Mg = Mg,
    Mn = Mn,
    Na = NA_real_,
    TEB = NA_real_,
    ECEC = NA_real_,
    BS = NA_real_,
    
    convexity = NA_real_,
    topindx = topindx,
    GWC = GWC,
    Zn = Zn,
    Cd = Cd
  )

#------------------------------------------------------------------------------
# 5. TYSON
#------------------------------------------------------------------------------

tyson_env_std <- tyson_env20 %>%
  transmute(
    site = "tyson",
    quadrat = as.character(quadrat),
    x = x,
    y = y,
    
    elevation = elevation,
    slope = slope,
    aspect = NA_real_,
    northness = northness,
    eastness = eastness,
    
    pH = pH,
    pH_H2O = NA_real_,
    pH_CaCl2 = pH,
    pH_BaCl2 = NA_real_,
    
    TIN = TotN, 
    TotN = NA_real_,
    NH4 = NH4,
    NO3 = NO3,
    NH4_min = NH4min,
    NO3_min = NO3min,
    Total_N_min = TotNmin,
    
    P = P,
    Al = Al,
    Ca = Ca,
    Fe = NA_real_,
    K = K,
    Mg = Mg,
    Mn = Mn,
    Na = NA_real_,
    TEB = NA_real_,
    ECEC = ECEC,
    BS = BS,
    
    convexity = convexity,
    topindx = NA_real_,
    GWC = NA_real_,
    Zn = NA_real_,
    Cd = NA_real_
  )

#------------------------------------------------------------------------------
# 6. LDW
#------------------------------------------------------------------------------

ldw_env_std <- ldw_env20 %>%
  transmute(
    site = "ldw",
    quadrat = as.character(quadrat),
    x = x,
    y = y,
    
    elevation = elevation,
    slope = slope,
    aspect = aspect,
    northness = northness,
    eastness = eastness,
    
    pH = pH_CaCl_krig,
    pH_H2O = NA_real_,
    pH_CaCl2 = pH_CaCl_krig,
    pH_BaCl2 = pH_BaCl2_krig,
    
    TotN = pN_krig,
    NH4 = NA_real_,
    NO3 = NA_real_,
    TIN = NA_real_,
    NH4_min = NA_real_,
    NO3_min = Nitrification_krig,
    Total_N_min = Nmineralization_krig,
    
    P = BrayP_krig,
    Al = Al_krig,
    Ca = Ca_krig,
    Fe = Fe_krig,
    K = K_krig,
    Mg = Mg_krig,
    Mn = Mn_krig,
    Na = Na_krig,
    TEB = NA_real_,
    ECEC = NA_real_,
    BS = NA_real_,
    
    convexity = NA_real_,
    topindx = NA_real_,
    GWC = NA_real_,
    Zn = NA_real_,
    Cd = NA_real_
  )

# failed variable
ldw_env_std$Mg <- NA

#------------------------------------------------------------------------------
# 7. HF (topo only -- no soil chemistry source exists for this site)
#------------------------------------------------------------------------------

hf_env_std <- hf_env20 %>%
  transmute(
    site = "hf",
    quadrat = as.character(quadrat),
    x = x,
    y = y,

    elevation = elevation,
    slope = slope,
    aspect = aspect,
    northness = northness,
    eastness = eastness,

    pH = NA_real_,
    pH_H2O = NA_real_,
    pH_CaCl2 = NA_real_,
    pH_BaCl2 = NA_real_,

    TotN = NA_real_,
    NH4 = NA_real_,
    NO3 = NA_real_,
    TIN = NA_real_,
    NH4_min = NA_real_,
    NO3_min = NA_real_,
    Total_N_min = NA_real_,

    P = NA_real_,
    Al = NA_real_,
    Ca = NA_real_,
    Fe = NA_real_,
    K = NA_real_,
    Mg = NA_real_,
    Mn = NA_real_,
    Na = NA_real_,
    TEB = NA_real_,
    ECEC = NA_real_,
    BS = NA_real_,

    convexity = NA_real_,
    topindx = NA_real_,
    GWC = NA_real_,
    Zn = NA_real_,
    Cd = NA_real_
  )

#------------------------------------------------------------------------------
# 8. BIND ALL SITE ENV TABLES
#------------------------------------------------------------------------------
env_all <- bind_rows(
  wind_env_std  %>% mutate(quadrat = as.character(quadrat)),
  serc_env_std  %>% mutate(quadrat = as.character(quadrat)),
  scbi_env_std  %>% mutate(quadrat = as.character(quadrat)),
  hal_env_std   %>% mutate(quadrat = as.character(quadrat)),
  hf_env_std    %>% mutate(quadrat = as.character(quadrat)),
  tyson_env_std %>% mutate(quadrat = as.character(quadrat)),
  ldw_env_std   %>% mutate(quadrat = as.character(quadrat)),
  wab_env_std   %>% mutate(quadrat = as.character(quadrat))
)

env_all <- env_all %>%
  mutate(
    N_pool_NH4 = NH4,
    N_pool_NO3 = NO3,
    N_pool_TIN = TIN,
    
    N_min_total = Total_N_min,
    N_min_NO3 = NO3_min,
    
    N_total_percent = case_when(
      site == "ldw" ~ TotN,
      TRUE ~ NA_real_
    )
  )
#------------------------------------------------------------------------------
# 8. CHECKS
#------------------------------------------------------------------------------

glimpse(env_all)

env_all %>%
  count(site)

env_all %>%
  summarize(
    n_rows = n(),
    elev_missing = sum(is.na(elevation)),
    slope_missing = sum(is.na(slope)),
    pH_missing = sum(is.na(pH))
  )

# optional: inspect missingness by site
env_all %>%
  group_by(site) %>%
  summarize(
    n = n(),
    elev_missing = sum(is.na(elevation)),
    slope_missing = sum(is.na(slope)),
    pH_missing = sum(is.na(pH)),
    TIN_missing = sum(is.na(TIN)),
    Total_N_min_missing = sum(is.na(Total_N_min)),
    .groups = "drop"
  )


env_all %>%
  group_by(site) %>%
  summarise(
    NH4 = sum(!is.na(N_pool_NH4)),
    NO3 = sum(!is.na(N_pool_NO3)),
    TIN = sum(!is.na(N_pool_TIN)),
    N_min = sum(!is.na(N_min_total)),
    .groups = "drop"
  )

#------------------------------------------------------------------------------
# 9. SAVE
#------------------------------------------------------------------------------

write.csv(env_all, file.path(env_output_dir, "env_all_standardized.csv"), row.names = FALSE)



