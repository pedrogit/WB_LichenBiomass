#' Read both regional field tables and fit a fresh lichen biomass model.
#' @param dataDir Directory containing `LichenData_NT.csv` and
#'   `LichenData_SK.csv`. Both files must be semicolon-delimited.
#' @return A list with `presence` (a fitted `glm`) and `biomass` (a fitted `nlme`).
#' @details Reads both files on every call without modifying them. Stops if a
#'   file is missing, required values are invalid, or fitting fails. Never uses
#'   a cached model or falls back to hard-coded coefficients.
fitLichenBiomassFromFiles <- function(dataDir) {
  # Read only the current regional tables, not old copies or exports.
  paths <- file.path(dataDir, c("LichenData_NT.csv", "LichenData_SK.csv"))
  required <- c("kgha.volperm2", "non_zero", "TSSRF", "standtype", "ecoprovince", "plot", "design")
  # Read and validate one file at a time so errors identify the source file.
  readPlots <- function(path) {
    if (!file.exists(path)) stop("Missing lichen field data: ", path, call. = FALSE)
    tryCatch({
      plots <- utils::read.csv(path, sep = ";", fileEncoding = "UTF-8-BOM")
      missing <- setdiff(required, names(plots))
      if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
      plots <- plots[required]
      if (!nrow(plots) || anyNA(plots)) stop("Required fields must contain complete observations.")
      for (column in c("kgha.volperm2", "non_zero", "TSSRF")) {
        if (!is.numeric(plots[[column]]) || any(!is.finite(plots[[column]]))) {
          stop(column, " must contain finite numeric values.")
        }
      }
      if (any(plots$TSSRF < 0 | plots$kgha.volperm2 < 0) ||
          any(!plots$non_zero %in% 0:1 | plots$non_zero != (plots$kgha.volperm2 > 0))) {
        stop("Check ages, biomass values, and non_zero flags.")
      }
      plots
    }, error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
  }
  plots <- do.call(rbind, lapply(paths, readPlots))

  # Fit in memory and include both source paths in any fit error.
  tryCatch(
    fitLichenBiomassModel(plots),
    error = function(e) stop("Could not fit the lichen model from ",
                             paste(paths, collapse = " and "), ": ",
                             conditionMessage(e), call. = FALSE)
  )
}

#' Fit the two components of the Greuel lichen biomass model.
#' @param plotData Validated data frame with one row per field observation:
#'   `plot` (plot ID), `design` (sampling design), `standtype`, `ecoprovince`,
#'   `TSSRF` (years since fire), `kgha.volperm2` (kg/ha), and `non_zero`
#'   (1 for positive biomass, 0 otherwise).
#' @return A list with a binomial `presence` model fitted to all observations
#'   and a nonlinear mixed-effects `biomass` model fitted to positive observations
#'   from the four supported conifer classes.
fitLichenBiomassModel <- function(plotData) {
  # Keep the original field labels and fit presence to both zero and positive observations.
  plotData$standtype <- factor(plotData$standtype)
  plotData$ecoprovince <- factor(plotData$ecoprovince)
  presence <- stats::glm(
    non_zero ~ ecoprovince * standtype + TSSRF,
    data = plotData, family = stats::binomial()
  )
  if (!presence$converged) stop("The presence model did not converge.")

  # Estimate starting values from positive conifer observations.
  positive <- droplevels(subset(plotData, non_zero == 1 &
    standtype %in% c("Conifer mix", "Jack pine", "Well-drained spruce", "Poorly-drained spruce")))
  simple <- stats::nls(
    kgha.volperm2 ~ alpha / (1 + exp((xmid - TSSRF) / scal)),
    data = positive,
    start = list(alpha = max(positive$kgha.volperm2), xmid = stats::median(positive$TSSRF), scal = 5),
    control = stats::nls.control(maxiter = 200)
  )
  initial <- stats::coef(simple)

  # Fit plot-level random effects and allow residual variance to differ by sampling design.
  # Map predictions use fixed effects only because grid cells do not have field plot IDs.
  biomass <- nlme::nlme(
    kgha.volperm2 ~ alpha / (1 + exp((xmid - TSSRF) / scal)),
    data = positive,
    fixed = list(alpha ~ ecoprovince * standtype, xmid ~ ecoprovince, scal ~ 1),
    random = alpha ~ 1 | plot,
    weights = nlme::varIdent(form = ~ 1 | design),
    start = c(
      rep(initial[["alpha"]], ncol(stats::model.matrix(~ ecoprovince * standtype, positive))),
      rep(initial[["xmid"]], nlevels(positive$ecoprovince)),
      initial[["scal"]]
    ),
    control = nlme::nlmeControl(tolerance = 100, opt = "nlm")
  )
  list(presence = presence, biomass = biomass)
}

#' Predict expected lichen biomass for forest classes supported by the fitted model.
#' @param ecoprov Numeric map codes; 10–12 identify NWT provinces. Other
#'   non-missing codes use the Saskatchewan reference, as in the previous model.
#' @param standtype Numeric Hart–Johnstone forest class codes: 3 (conifer mix),
#'   4 (jack pine), 6 (well-drained spruce), and 7 (poorly drained spruce).
#' @param TSSRF Numeric time since fire in years.
#' @param model List with the fitted `presence` and `biomass` models.
#' @return Numeric vector of expected biomass in kg/ha, in input order. Missing
#'   inputs, non-finite ages, and unsupported stand types return `NA`.
#' @details Supply equal-length vectors for the three predictors. Predictions
#'   are not restricted to the age ranges observed in the field data.
predict_lichen_biomass <- function(ecoprov, standtype, TSSRF, model) {
  # Translate map codes to the field labels used in the fit.
  stands <- c(`3` = "Conifer mix", `4` = "Jack pine", `6` = "Well-drained spruce", `7` = "Poorly-drained spruce")
  provinces <- c(`10` = "Coppermine River and Tazin Lake Uplands",
                 `11` = "Great Bear Plains", `12` = "Hay and Slave River Lowlands")
  valid <- !is.na(ecoprov) & standtype %in% as.integer(names(stands)) & is.finite(TSSRF)
  expected <- rep(NA_real_, length(standtype))
  if (!any(valid)) return(expected)
  province <- unname(provinces[as.character(ecoprov[valid])])
  province[is.na(province)] <- "Athabasca Plain and Churchill River Uplands"
  newdata <- data.frame(ecoprovince = province,
                        standtype = unname(stands[as.character(standtype[valid])]),
                        TSSRF = TSSRF[valid])

  # Combine the presence probability with biomass conditional on presence.
  expected[valid] <- stats::predict(model$presence, newdata, type = "response") *
    stats::predict(model$biomass, newdata, level = 0)
  expected
}

#' Map expected lichen biomass on the simulation grid.
#' @param cohortData Current cohort table passed to LandR to derive stand ages.
#' @param pixelGroupMap `SpatRaster` of pixel-group IDs used to map cohort ages.
#' @param ecoProvincesMap Aligned `SpatRaster` with a layer named `ecoprov`.
#' @param HJForestclassesMap Aligned `SpatRaster` of Hart–Johnstone forest classes.
#' @param nonForestedVegClassesMap Aligned `SpatRaster` used where forest class
#'   values are missing. The merged vegetation layer must be named `standtype`.
#' @param biomassMeansPerVegClassesDT Lookup table with `veg_class` and
#'   `mean_lichen_biomass` (kg/ha). Matching entries replace model predictions.
#' @param model List with the fitted `presence` and `biomass` models.
#' @return `SpatRaster` named `lichenBiomass`, in kg/ha, on the pixel-group grid.
#' @details Input rasters must share a grid. Cells with neither a model prediction
#'   nor a matching class mean remain missing.
computeLichenBiomassMap <- function(
    cohortData,
    pixelGroupMap,
    ecoProvincesMap,
    HJForestclassesMap,
    nonForestedVegClassesMap,
    biomassMeansPerVegClassesDT,
    model
){
  # Get a current age map from cohortData 
  currentCohortAgeMap <- LandR::standAgeMapGenerator(
    cohortData,
    pixelGroupMap
  )
  names(currentCohortAgeMap) <- "current_age"
  
  # Merge the HJForestclassesMap and the nonForestedVegClassesMap together 
  # so we have to deal with only one raster. HJForestclassesMap have precedence
  # over nonForestedVegClassesMap.
  mergedVegMap <- cover(HJForestclassesMap, nonForestedVegClassesMap)

  # Group cells by age, ecoprovince, and vegetation class.
  stackedMap <- c(currentCohortAgeMap, ecoProvincesMap, mergedVegMap)
  
  # Create a unique ID for each combination of unique values
  allVals <- as.data.table(values(stackedMap))
  allVals[, id := .GRP, by = .(current_age, ecoprov, standtype)]
  
  # Assign the IDs back to a new raster
  IDMap <- setValues(currentCohortAgeMap, allVals$id)
  names(IDMap) <- c("id")
  
  # Add the Id raster to the stack
  stackedMap <- c(stackedMap, IDMap)
  # Determine the unique values for which to compute the biomass values 
  # (this is much faster than computing the biomass for every raster pixels)
  uniqueValsDT <- as.data.table(unique(values(stackedMap)))
  names(uniqueValsDT) <- c("age", "eco_prov", "veg_class", "id")
  
  # Compute the biomass for forested areas
  uniqueValsDT[, biomass := predict_lichen_biomass(eco_prov, veg_class, age, model = model)]

  # Apply class means wherever the lookup matches, including unsupported forest
  # classes (deciduous, deciduous-conifer mix, and larch) and nonforest classes.
  uniqueValsDT[biomassMeansPerVegClassesDT, on = "veg_class", biomass := i.mean_lichen_biomass]

  # Expand the grouped predictions to cells, retaining density in kg/ha.
  lichenBiomassMap <- SpaDES.tools::rasterizeReduced(
    reduced = uniqueValsDT,
    fullRaster = IDMap,
    mapcode = "id", 
    newRasterCols = "biomass"
  )

  # Assign it a name 
  names(lichenBiomassMap) <- "lichenBiomass"

  return(lichenBiomassMap)
}