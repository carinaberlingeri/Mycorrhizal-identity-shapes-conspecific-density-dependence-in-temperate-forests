# Mycorrhizal identity shapes conspecific density dependence in temperate forests

This repository contains the analysis code for the manuscript "Mycorrhizal
identity shapes conspecific density dependence in temperate forests"
(Carina Berlingeri). It computes a Neighbor Competition Index (NCI) around
each tree at 8 temperate forest sites, splits that index by neighbor
mycorrhizal identity (arbuscular mycorrhizal, AM, vs. ectomycorrhizal, EcM),
and tests how neighborhood composition affects tree growth, survival, and
recruitment.

## What's in this repository

Only the analysis code is included here (`scripts/`). The raw forest census
data are **not** included: they are each governed by their own site's data-
sharing agreement and are not ours to redistribute. See **Getting the data**
below for how to request access.

## Sites

HAL (Haliburton), HF (Harvard Forest), SERC (Smithsonian Environmental
Research Center), SCBI (Smithsonian Conservation Biology Institute), WIND
(Wind River), LDW (Lilly-Dickey Woods), TYSON (Tyson Research Center), WAB
(Wabikon).

## Getting the data

Most of the forest census plots used here are part of the ForestGEO network.
Data requests go through ForestGEO directly:
**https://ctfs.si.edu/datarequest/**

A few data types (within-site soil/topographic layers, continental climate
and soil covariates) are compiled separately -- see each script's header
comment for exactly what it expects and where that kind of data typically
comes from.

## Running the pipeline

There is no build system -- each script is run with R, in order, with the
working directory set to the root of this repository (wherever you've
cloned or downloaded it):

```r
setwd("/path/to/this/repository")
```

Each script computes `project_root <- getwd()` from that working directory
and writes its own output into `data/pipeline_outputs/<NN_folder>/`,
creating that folder if it doesn't already exist. Place the raw census and
environmental files you obtain (see above) into `data/raw/` and
`data/environmental/` before running script 01 -- each script's own header
comment lists exactly which input filenames it expects.

Scripts are numbered in the order they must be run:

| Script | Purpose | Writes to |
|---|---|---|
| `00_Continental_Environmental_Variables.R` | Compiles site-level climate (TerraClimate) and soil (SoilGrids) covariates into one per-site table | `data/raw/envi_sites_pc.csv` |
| `01_Species_Phylogeny.R` | Builds the per-site species list and clade (angiosperm/gymnosperm) assignment | `00_Species_Phylo/` |
| `02_NCI_Calculation.R` | Computes NCI and its mycorrhizal-identity components per stem, per site | `01_Code_individual/` |
| `03_Within_Site_Environmental_Interpolation.R` | Interpolates within-site soil/topographic variables (pH, nutrients, elevation, slope) per quadrat | `02_Within_Site_Environmental/` |
| `04_Edge_Filtering_And_Merge.R` | Applies edge-effect filters, merges all sites, joins environmental data into the main analysis files | `03_Individual_cleaning/` |
| `05_Main_Models_And_Figures.R` | Fits all main-text growth/survival/recruitment models and figures | `04_Main_models_and_figures/` |
| `06_Supplementary_Models_And_Figures.R` | Supplementary robustness checks: total NCI, radius sensitivity, clade robustness, environmental-moderator screen (incl. BH-corrected tables) | `05_Supplements/` |
| `07_Sensitivity_Analyses.R` | NCI functional-form (exponent) sensitivity | `06_Sensitivity_Analyses/` |
| `08_Extended_Data_Figures.R` | Joint-model environmental-moderation Extended Data figures | `07_Extended_Data/` |
| `09_Supplement_Table_Assembly.R` | Assembles final supplementary table workbooks from the outputs of scripts 05-08 | `05_Supplements/` |

**Script 04 has one genuine two-pass dependency with script 03**, documented
inline at the `>>> STOP HERE <<<` comment in `04_Edge_Filtering_And_Merge.R`:
on a first, from-scratch run, that script must be run once to produce
`all_tree.csv`, then script 03 run using that file, then script 04 run again
in full. Every other script runs start-to-finish in one pass.

Model objects are cached as `.rds` files alongside each script's other
outputs; rerunning a script reuses the cached model instead of refitting it.
Delete a specific `.rds` file (or the whole output folder) to force a refit.

## Key variables

- `myco`: mycorrhizal type -- `"AM"` (arbuscular) or `"EcM"` (ectomycorrhizal)
- `NCI.10`, `NCI.15`, etc.: total Neighbor Competition Index at radius *r*
- `mycpercnci.10`: % of NCI within 10m from con-mycorrhizal neighbors
- `conspNCI`, `conmycNCI`, `cmhsNCI`: conspecific, con-mycorrhizal, and
  con-mycorrhizal-heterospecific NCI components
- `rgr`: relative growth rate; `alive1`/`alive2`: survival at census 1/2;
  `rec`: recruitment indicator
- `env_pH`, `env_elevation`, `env_slope`, `env_P`, `env_N_pool_TIN`, etc.:
  within-site, quadrat-level environmental covariates
- `site_aet`, `site_mean_N_0_30`, `site_CN_0_30`: site-level covariates
  (one value per site)
- `major_clade`: `"angiosperm"` or `"gymnosperm"`

## Key packages

```r
library(lme4); library(lmerTest); library(glmmTMB); library(survival)
library(performance); library(broom.mixed); library(emmeans)
library(ggplot2); library(patchwork)
library(dplyr); library(tidyr); library(data.table); library(writexl)
```
