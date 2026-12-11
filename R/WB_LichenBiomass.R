#' Read both regional field tables and fit a fresh lichen biomass model.
#' @param dataDir Directory containing `LichenData_NT.csv` and
#'   `LichenData_SK.csv`. Both files must be semicolon-delimited.
#' @param plots Validated observations, read from `dataDir` by default.
#' @return A list with `presence` (a fitted `glm`) and `biomass` (a fitted `nlme`).
#' @details With the default `plots` argument, reads both files without modifying them. Stops if a
#'   file is missing, required values are invalid, or fitting fails. Never uses
#'   a cached model or falls back to hard-coded coefficients.
fitLichenBiomassFromFiles <- function(dataDir, plots = readLichenBiomassPlots(dataDir)) {
  force(plots)
  tryCatch(
    fitLichenBiomassModel(plots),
    error = function(e) stop("Could not fit the lichen model from ", dataDir,
                             ": ", conditionMessage(e), call. = FALSE)
  )
}

#' Read and validate the two regional lichen field tables for fitting.
#' @param dataDir Directory containing both current field CSVs.
#' @return Combined observation data frame; does not modify inputs.
readLichenBiomassPlots <- function(dataDir) {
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
  do.call(rbind, lapply(paths, readPlots))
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
  list(presence = presence, biomass = biomass,
       trainingAgeRange = lichenTrainingAgeRange(positive))
}

#' Extract the fitted coefficients in Andres's lichen export format.
#' @param model List with the fitted `presence` and `biomass` models.
#' @return Named list of presence, alpha and midpoint coefficient lists and a
#'   numeric scale. Does not read or write files.
lichenCoefficientExport <- function(model) {
  # Match Andres's province aliases and coefficient names without changing the fit.
  clean <- function(coefs) {
    keys <- names(coefs)
    keys <- gsub("Coppermine River and Tazin Lake Uplands", "Coppermine", keys, fixed = TRUE)
    keys <- gsub("Hay and Slave River Lowlands", "Hay Slave River", keys, fixed = TRUE)
    keys <- gsub("(Intercept)", "Intercept", keys, fixed = TRUE)
    names(coefs) <- gsub("[ .:-]", "_", keys)
    coefs
  }
  fixed <- nlme::fixef(model$biomass)
  part <- function(prefix) {
    out <- clean(fixed[startsWith(names(fixed), paste0(prefix, "."))])
    names(out) <- substring(names(out), nchar(prefix) + 2L)
    as.list(out)
  }
  list(lichen_prob_coefs = as.list(clean(stats::coef(model$presence))),
       predicted_biomass_alpha = part("alpha"),
       predicted_biomass_xmid = part("xmid"),
       predicted_biomass_scal = unname(fixed[["scal"]]))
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
#' @param computeAgeExtrapolationRisk Include a training-age flag raster.
#' @param computeLichenBiomassUncertainty Include a standard-error raster.
#' @param bootstrapFits Successful plot-bootstrap fits, or NULL.
#' @return Biomass `SpatRaster` in kg/ha, followed by any requested diagnostic layers.
#' @details Input rasters must share a grid. Cells with neither a model prediction
#'   nor a matching class mean remain missing.
computeLichenBiomassMap <- function(
    cohortData,
    pixelGroupMap,
    ecoProvincesMap,
    HJForestclassesMap,
    nonForestedVegClassesMap,
    biomassMeansPerVegClassesDT,
    model,
    computeAgeExtrapolationRisk = FALSE,
    computeLichenBiomassUncertainty = FALSE,
    bootstrapFits = NULL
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
  mergedVegMap <- terra::cover(HJForestclassesMap, nonForestedVegClassesMap)

  # Group cells by age, ecoprovince, and vegetation class.
  stackedMap <- c(currentCohortAgeMap, ecoProvincesMap, mergedVegMap)
  
  # Create a unique ID for each combination of unique values
  allVals <- data.table::as.data.table(terra::values(stackedMap))
  allVals[, id := .GRP, by = .(current_age, ecoprov, standtype)]
  
  # Assign the IDs back to a new raster
  IDMap <- terra::setValues(currentCohortAgeMap, allVals$id)
  names(IDMap) <- c("id")
  
  # Add the Id raster to the stack
  stackedMap <- c(stackedMap, IDMap)
  # Determine the unique values for which to compute the biomass values 
  # (this is much faster than computing the biomass for every raster pixels)
  uniqueValsDT <- data.table::as.data.table(unique(terra::values(stackedMap)))
  names(uniqueValsDT) <- c("age", "eco_prov", "veg_class", "id")
  
  # Compute the biomass for forested areas
  uniqueValsDT[, biomass := predict_lichen_biomass(eco_prov, veg_class, age, model = model)]

  # Apply class means wherever the lookup matches, including unsupported forest
  # classes (deciduous, deciduous-conifer mix, and larch) and nonforest classes.
  uniqueValsDT[biomassMeansPerVegClassesDT, on = "veg_class", biomass := i.mean_lichen_biomass]

  # Diagnose only age-dependent estimates; class means override the curve.
  if (computeAgeExtrapolationRisk || computeLichenBiomassUncertainty) {
    direct <- !is.na(uniqueValsDT$biomass) &
      !uniqueValsDT$veg_class %in% biomassMeansPerVegClassesDT$veg_class
  }
  if (computeAgeExtrapolationRisk) {
    uniqueValsDT[, ageFlag := lichenAgeFlags(uniqueValsDT, model$trainingAgeRange, direct)]
  }
  if (computeLichenBiomassUncertainty) {
    uniqueValsDT[, biomassSE := lichenBootstrapSE(uniqueValsDT, bootstrapFits, direct)]
    if ("se_lichen_biomass" %in% names(biomassMeansPerVegClassesDT)) {
      uniqueValsDT[biomassMeansPerVegClassesDT, on = "veg_class", biomassSE := i.se_lichen_biomass]
    }
    uniqueValsDT[is.na(biomass), biomassSE := NA_real_]
  }

  # Expand the grouped predictions to cells, retaining density in kg/ha.
  lichenBiomassMap <- SpaDES.tools::rasterizeReduced(
    reduced = uniqueValsDT,
    fullRaster = IDMap,
    mapcode = "id", 
    newRasterCols = "biomass"
  )

  # Assign it a name 
  names(lichenBiomassMap) <- "lichenBiomass"
  for (column in c(if (computeAgeExtrapolationRisk) "ageFlag",
                   if (computeLichenBiomassUncertainty) "biomassSE")) {
    layer <- SpaDES.tools::rasterizeReduced(uniqueValsDT, IDMap, mapcode = "id", newRasterCols = column)
    names(layer) <- c(ageFlag = "lichenAgeExtrapolationRisk", biomassSE = "lichenBiomassSE")[[column]]
    lichenBiomassMap <- c(lichenBiomassMap, layer)
  }

  return(lichenBiomassMap)
}

# Fill only otherwise missing biomass, not missing vegetation classes in general.
fillLichenGroupZero <- function(biomass, groups, baseLCC, lookup, se = NULL) {
  if (is.null(baseLCC)) {
    stop("fillPixelGroupZero requires WB_NonForestedVegClassesBaseLCCMap by the lichen map update.")
  }
  aligned <- function(x) {
    inherits(x, "SpatRaster") && terra::nlyr(x) == 1L &&
      terra::compareGeom(biomass, x, stopOnError = FALSE) &&
      all(abs(as.vector(terra::ext(biomass)) - as.vector(terra::ext(x))) <=
            min(terra::res(biomass)) * 1e-6)
  }
  if (!aligned(baseLCC) || !aligned(groups)) {
    stop("fillPixelGroupZero requires single-layer base land cover and pixel groups aligned to the lichen biomass grid.")
  }
  out <- list(biomass = biomass, se = se)
  values <- as.numeric(terra::values(biomass))
  cells <- which(is.na(values) & terra::values(groups) == 0)
  if (!length(cells)) return(out)

  codes <- as.numeric(terra::extract(baseLCC, cells, raw = TRUE))
  # Zero is unclassified; 1–7 are Hart–Johnstone stand codes, not land cover.
  land <- !is.na(lookup$veg_class) & !lookup$veg_class %in% 0:7
  if (anyDuplicated(lookup$veg_class[land])) {
    stop("fillPixelGroupZero requires unique land-cover lookup codes.")
  }
  if ("is_implicit_zero" %in% names(lookup)) land <- land & !lookup$is_implicit_zero
  rows <- which(land)
  matched <- rows[match(codes, lookup$veg_class[rows])]
  means <- lookup$mean_lichen_biomass[matched]
  good <- which(is.finite(means) & means >= 0)
  if (!length(good)) return(out)

  values[cells[good]] <- means[good]
  out$biomass <- terra::setValues(biomass, values)
  if (!is.null(se) && "se_lichen_biomass" %in% names(lookup)) {
    errors <- lookup$se_lichen_biomass[matched[good]]
    errors[!is.finite(errors) | errors < 0] <- NA_real_
    seValues <- as.numeric(terra::values(se))
    seValues[cells[good]] <- errors
    out$se <- terra::setValues(se, seValues)
  }
  out
}

#' Adapt Andres's GVA class means to the local lookup for SCANFI maps.
#' @param results GVA table or named list of product tables (kg/ha).
#' @param product Product suffix in the list names, default SCANFI.
#' @param base Existing biomass lookup used as the fallback.
#' @param minPlots Minimum plot count for a GVA estimate.
#' @return Lookup including GVA standard errors where available.
lichenGVAClassMeans <- function(results, product, base, minPlots = 3) {
  if (is.null(results)) stop("useGVAClassMeans requires weighted_mean_results by the first lichen map update.")
  if (!is.data.frame(results)) {
    keys <- names(results)
    if (!is.character(product) || length(product) != 1L || is.na(product) || !nzchar(product) || is.null(keys)) {
      stop("Supply a named GVA product list and a non-empty gvaLandCoverName.")
    }
    matches <- which(keys == product | endsWith(keys, paste0("_", product)))
    if (length(matches) != 1L) stop("Expected one GVA table for land-cover product: ", product)
    results <- results[[matches]]
  }
  needed <- c("land_cover_class", "wtd_mean", "N")
  if (!is.data.frame(results) || !all(needed %in% names(results))) {
    stop("GVA results require land_cover_class, wtd_mean and N columns.")
  }
  if (!is.numeric(minPlots) || length(minPlots) != 1L || !is.finite(minPlots) || minPlots < 1 || minPlots != floor(minPlots)) {
    stop("gvaMinPlots must be a positive integer.")
  }
  classes <- c(0, 20, 30, 40, 50, 100, 210, 220, 230, 240)
  codes <- suppressWarnings(as.numeric(as.character(results$land_cover_class)))
  if (anyDuplicated(codes[!is.na(codes)]) || any(!is.na(results$land_cover_class) & !codes %in% classes)) {
    stop("GVA results must contain unique SCANFI class codes.")
  }
  if (!is.numeric(results$wtd_mean) || !is.numeric(results$N) ||
      ("wtd_se" %in% names(results) && !is.numeric(results$wtd_se))) {
    stop("GVA wtd_mean, N and optional wtd_se must be numeric.")
  }
  out <- data.table::data.table(veg_class = c(classes, 1, 2, 5), se_lichen_biomass = NA_real_)
  out$mean_lichen_biomass <- base$mean_lichen_biomass[match(out$veg_class, base$veg_class)]
  # Apply Andres's zero fallback for missing land-cover means, not for larch.
  out$is_implicit_zero <- is.na(out$mean_lichen_biomass) & out$veg_class %in% classes &
    !out$veg_class %in% base$veg_class
  out$mean_lichen_biomass[out$is_implicit_zero] <- 0
  i <- match(out$veg_class, codes)
  usable <- which(is.finite(results$wtd_mean[i]) & is.finite(results$N[i]) & results$N[i] >= minPlots)
  out$mean_lichen_biomass[usable] <- results$wtd_mean[i[usable]]
  out$is_implicit_zero[usable] <- FALSE
  if ("wtd_se" %in% names(results)) out$se_lichen_biomass[usable] <- results$wtd_se[i[usable]]
  # Preserve upstream water exclusion and the disturbed-to-shrub safety net.
  out[veg_class == 20, c("mean_lichen_biomass", "se_lichen_biomass") := NA_real_]
  out[veg_class == 240, `:=`(mean_lichen_biomass = out$mean_lichen_biomass[out$veg_class == 50],
                            se_lichen_biomass = NA_real_, is_implicit_zero = out$is_implicit_zero[out$veg_class == 50])]
  # Upstream borrows broadleaf/mixedwood for Hart–Johnstone 1/2; larch stays fixed.
  from <- match(c(220, 230), out$veg_class)
  to <- match(c(1, 2), out$veg_class)
  out$mean_lichen_biomass[to] <- out$mean_lichen_biomass[from]
  out$se_lichen_biomass[to] <- out$se_lichen_biomass[from]
  out
}

#' Summarize observed ages of the positive conifer observations used in the fit.
#' @param positive Training rows used for the conditional biomass fit.
#' @return Table keyed by ecoprovince and Hart–Johnstone codes, with age bounds.
lichenTrainingAgeRange <- function(positive) {
  eco <- c("Athabasca Plain and Churchill River Uplands", "Coppermine River and Tazin Lake Uplands",
           "Great Bear Plains", "Hay and Slave River Lowlands")
  stands <- c("Conifer mix", "Jack pine", "Well-drained spruce", "Poorly-drained spruce")
  d <- data.table::data.table(eco_prov = c(0, 10:12)[match(positive$ecoprovince, eco)],
                              veg_class = c(3, 4, 6, 7)[match(positive$standtype, stands)],
                              age = positive$TSSRF)
  d[!is.na(eco_prov) & !is.na(veg_class),
    .(min_TSSRF = min(age), max_TSSRF = max(age)), by = .(eco_prov, veg_class)]
}

#' Flag ages outside the observed range without changing predictions.
#' @param groups Unique map combinations with age, eco_prov and veg_class columns.
#' @param ranges Training bounds from `lichenTrainingAgeRange()`.
#' @param direct Logical mask of age-dependent predictions.
#' @return Numeric flags (0 inside, 1 outside, NA if not applicable or unknown).
lichenAgeFlags <- function(groups, ranges, direct) {
  key <- groups[, .(eco_prov = ifelse(eco_prov %in% 10:12, eco_prov, 0), veg_class)]
  i <- ranges[key, on = c("eco_prov", "veg_class"), which = TRUE]
  flag <- as.numeric(groups$age < ranges$min_TSSRF[i] | groups$age > ranges$max_TSSRF[i])
  flag[!direct] <- NA_real_
  flag
}

#' Refit the lichen model on plot-level bootstrap samples.
#' @param plots Validated field observations with plot IDs.
#' @param B Number of bootstrap draws, a positive integer.
#' @return Successful fits. Failed fits are omitted; warns below 50% success.
#' @details Uses Andres's seed (1990) and restores the caller's RNG seed.
bootstrapLichenBiomassModel <- function(plots, B) {
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 1 || B != floor(B)) {
    stop("lichenBiomassBootstrapB must be a positive integer.")
  }
  seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (!is.null(seed)) assign(".Random.seed", seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(1990)
  byPlot <- split(plots, factor(plots$plot, levels = unique(plots$plot)))
  fits <- lapply(seq_len(B), function(b) {
    draw <- sample.int(length(byPlot), replace = TRUE)
    rows <- do.call(rbind, lapply(seq_along(draw), function(i) {
      d <- byPlot[[draw[i]]]
      d$plot <- paste0(d$plot, "_boot", i)
      d
    }))
    tryCatch(suppressWarnings(fitLichenBiomassModel(rows)), error = function(e) NULL)
  })
  fits <- Filter(Negate(is.null), fits)
  message("Lichen bootstrap: ", length(fits), "/", B, " fits converged.")
  if (length(fits) < B / 2) warning("Fewer than half of lichen bootstrap fits converged; SE may be unstable.")
  fits
}

#' Compute the standard deviation of bootstrap predictions by map combination.
#' @param groups Unique age, ecoprovince and vegetation combinations.
#' @param fits List of bootstrap fits.
#' @param direct Logical mask of age-dependent predictions.
#' @return Numeric standard errors (kg/ha), NA when fewer than two predictions exist.
lichenBootstrapSE <- function(groups, fits, direct) {
  se <- rep(NA_real_, nrow(groups))
  if (length(fits) < 2L || !any(direct)) return(se)
  d <- groups[direct]
  draws <- lapply(fits, function(fit) {
    # A resample can omit a factor level, so predict only represented levels.
    eco <- ifelse(d$eco_prov %in% 10:12, d$eco_prov, 0)
    supported <- eco %in% fit$trainingAgeRange$eco_prov &
      d$veg_class %in% fit$trainingAgeRange$veg_class
    pred <- rep(NA_real_, nrow(d))
    pred[supported] <- predict_lichen_biomass(d$eco_prov[supported], d$veg_class[supported],
                                               d$age[supported], model = fit)
    pred[!is.finite(pred)] <- NA_real_
    pred
  })
  se[direct] <- apply(do.call(cbind, draws), 1L, stats::sd, na.rm = TRUE)
  se
}