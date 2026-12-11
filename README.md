# `WB_LichenBiomass`

## Introduction

`WB_LichenBiomass` is a [SpaDES](https://spades.predictiveecology.org/) module complementing the [`LandR`](https://landr-manual.predictiveecology.org/) ecosystem of modules for forest biomass and succession simulation. It is part of an ensemble of modules that provide to `LandR` the statistical prediction of terrestrial lichen biomass from stand type, time-since fire, and terrestrial ecoprovince.

These modules are an implementatiom of [Greuel and Degré-Timmons et al (2021)](https://esajournals-onlinelibrary-wiley-com.acces.bibl.ulaval.ca/doi/full/10.1002/ecs2.3481), developed to support lichen biomass modelling for woodland caribou conservation in the Northwest Territories. The geographical area wherein the model may reasonably be applied should be assessed from Figure 2 of the cited paper. 

The components of the module ensemble are:

- [`WB_HartJohnstoneForestClasses`](https://github.com/pedrogit/WB_HartJohnstoneForestClasses) - Generates a map classifying `LandR` forested pixels to 6 (or 7) classes.
- [`WB_VegBasedDrainage`](https://github.com/pedrogit/WB_VegBasedDrainage) - Generates a map of two drainage classes.
- [`WB_NonForestedVegClasses`](https://github.com/pedrogit/WB_NonForestedVegClasses) - Generates a map of land cover classes for areas `LandR` considers to be non-forested.
- [`WB_LichenBiomass`](https://github.com/pedrogit/WB_LichenBiomass) - This module. Generates a wall-to-wall map of predicted lichen biomass density for forested and non-forested pixels.

These modules are derived from extensive empirical research in the northwest boreal of North America, as described in [Greuel and Degré-Timmons et al (2021)](https://esajournals-onlinelibrary-wiley-com.acces.bibl.ulaval.ca/doi/full/10.1002/ecs2.3481), Casheiro-Guilhem et. al (in prep.) and foundational papers by [Hart and Johnstone et al. (2018)](https://onlinelibrary.wiley.com/doi/abs/10.1111/gcb.14550).

## WB_LichenBiomass Module Overview

At each simulation step, `WB_LichenBiomass` generate a raster map of lichen density (kg/ha) using a statistical model for forested areas and a reference table of observed lichen biomass for different classes of non-forested areas. The statistical model takes ecoprovince, forest type (from the `WB_HartJohnstoneForestClasses` module) and age (provided by the biomass_core module) into account. The reference table used for the non-forested area takes only the vegetation classes (provided by the `WB_NonForestedVegClasses` module) into account.

Areas not covered by `Biomass_core` and the land cover raster are set to NA.

By default, the lichen, forest and nonforest map intervals follow the
`Biomass_core` succession interval. At shared times,
lichen runs at priority `8.8`, after nonforest mapping (`8.4`) and coupled
spruce refinement (`8.7`). Different intervals are allowed; between upstream
updates lichen uses the latest available maps.

`WB_LichenBiomass` is dynamic because it depends on inputs by the biomass_core module, the `WB_HartJohnstoneForestClasses` module and the `WB_NonForestedVegClasses` module which are themself dynamic.

### Authors and Citation

* Pierre Racine <pierre.racine@sbf.ulaval.ca> [aut, cre]
* Andres Caseiro Guilhem <andres.caseiro-guilhem.1@ulaval.ca> [aut]
* Steven G. Cumming <stevec.boreal@gmail.com> [aut]
* Ruth J. Greuel [aut]
* Geneviève É. Degré-Timmons [aut]

Racine, P., Caseiro Guilhem, A., Cumming, S.G., Greuel, Ruth J., Degré-Timmons, Geneviève É. (2026) *WB_LichenBiomass: A SpaDES module to compute lichen biomass density in western boreal forests of Canada.* SpaDES Module.

### Module Parameters

| Parameter | Class | Default | Description |
| --- | --- | --- | --- |
| `WB_LichenBiomassTimeStep` | `numeric` | `NA` | Years between lichen biomass map updates. `NA` follows `Biomass_core`, or uses 10 years when run standalone. |
| `fillPixelGroupZero` | `logical` | `TRUE` | Fill only missing biomass at `pixelGroupMap == 0` using the active land-cover lookup. |
| `useGVAClassMeans` | `logical` | `FALSE` | Use supplied GVA-derived means with a matching SCANFI nonforest map. This changes lookup-based biomass values. |
| `gvaLandCoverName` | `character` | `"SCANFI"` | Product name or suffix when selecting a table from a named list. |
| `gvaMinPlots` | `numeric` | `3` | Minimum plot count before using a GVA estimate instead of the fallback. |
| `computeAgeExtrapolationRisk` | `logical` | `FALSE` | Report whether direct model predictions use ages outside the observed training range. |
| `computeLichenBiomassUncertainty` | `logical` | `FALSE` | Report plot-bootstrap standard errors and, with GVA enabled, available class-mean standard errors. |
| `lichenBiomassBootstrapB` | `numeric` | `100` | Number of plot-bootstrap refits attempted once per initialization when uncertainty is enabled. |
| `saveLichenModelFit` | `logical` | `FALSE` | Export freshly fitted coefficients to the SpaDES output directory at initialization. |


### Expected Module Inputs

At every initialization, the module reads `data/lichenFieldData/LichenData_NT.csv`
and `data/lichenFieldData/LichenData_SK.csv` from the module directory and fits
a fresh model. Both semicolon-delimited files are required. The module reuses
that fit at subsequent timesteps and stops if the files cannot be read or the
model cannot be fitted.

Set `params$WB_LichenBiomass$saveLichenModelFit <- TRUE` before `simInit()` to
write `WB_LichenModelFit_<time>.rds` in the SpaDES output directory. The file uses
Andres's four coefficient fields; it does not contain full fitted model objects
or training provenance. An existing file is not overwritten. The module never
reads this export back in and still fits a fresh model at every initialization.

| Input Object | Class | Description |
| --- | --- | --- |
| `WB_HartJohnstoneForestClassesMap` | `SpatRast` | Forest classification map produced by the `WB_HartJohnstoneForestClasses` modules or equivalent. |
| `WB_NonForestedVegClassesMap` | `SpatRast` | Nonforest vegetation classes from `WB_NonForestedVegClasses` or an equivalent input. |
| `WB_NonForestedVegClassesBaseLCCMap` | `SpatRast` | Required only when `fillPixelGroupZero` is enabled. Use the base land cover before forest masking, on the biomass grid and with codes matching the active lookup. |
| `EcoProvincesMap` | `SpatVector` | `SpatVector` of the North American ecoprovinces level III or equivalent. |
| `cohortData` | `data.table` | LandD main state of the vegetation table or equivalent. |
| `pixelGroupMap` | `SpatRast` | LandD raster of active forested pixel groups. |
| `WB_MeanBiomassPerVegClasses` | `data.table` | Table of lichen biomass by vegetation classes used for non-forested areas. |
| `weighted_mean_results` | Named list or data frame | Required only when GVA means are enabled. Supply GVA results for the same SCANFI product as the nonforest map, in kg/ha, with `land_cover_class`, `wtd_mean`, `N`, and optionally `wtd_se`. Results must be available by the first lichen map update. |

### Module Outputs

| Output Object | Class | Description |
| --- | --- | --- |
| `WB_LichenBiomassMap` | `SpatRast` | Raster map lichen biomass densities (kg/ha). |
| `WB_LichenAgeExtrapolationRiskMap` | `SpatRaster` | Optional flag: `1` outside the observed age bounds for the ecoprovince and stand class, `0` inside (including endpoints), `NA` when not applicable or no bounds are available. |
| `WB_LichenBiomassUncertaintyMap` | `SpatRaster` | Optional standard error (kg/ha) of estimated biomass, not a prediction interval. `NA` means no estimate, not zero uncertainty. |

Enabling either diagnostic does not change the biomass prediction. The age bounds come from
the positive conifer observations used to fit the biomass curve. The bootstrap
resamples whole plots, refits the same model, and reports the standard deviation
across successful predictions; it can add substantial initialization time.

The fill is enabled by default. For standalone runs without base land cover,
supply the aligned map or set `params$WB_LichenBiomass$fillPixelGroupZero <- FALSE`
before `simInit()`. Existing biomass values, including zeros, are preserved. Missing,
unclassified, or unmatched land cover stays missing; the fill uses explicit
zero class means but does not use zeros synthesized for absent GVA lookup classes.
It does not recode or resample land cover. Fills receive no age flag and only
receive a standard error when the active lookup supplies one.

With GVA enabled, sparse or missing classes use the existing lookup (zero if no
land-cover fallback exists). As in Andres's SCANFI lookup, water is `NA`, disturbed
class `240` borrows shrub, deciduous and mixed forest borrow SCANFI classes `220`
and `230`, and larch keeps its existing lookup. GVA standard errors are included
only for estimates that have them. This option does not download SCANFI data or
replace the default NTEMS workflow. The caller must ensure the table and raster
use the same product; shared class codes alone cannot establish that.

### Code

The code is available here: https://github.com/pedrogit/WB_LichenBiomass

### Minimal Self Contained Workflow Example

Soon...



