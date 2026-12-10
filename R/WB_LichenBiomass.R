library(nlme)

fitLichenBiomassModel <- function(plotData) {

  # ----------------------------
  # 1. Check required columns
  # ----------------------------

  # 1. Check input type
  if (!is.data.frame(plotData)) {
    stop("plotData must be a data.frame")
  }

  required_cols <- c(
    "kgha.volperm2",
    "non_zero",
    "TSSRF",
    "standtype",
    "ecoprovince",
    "plot",
    "design"
  )

  missing <- setdiff(required_cols, colnames(plotData))

  if (length(missing) > 0) {
    stop(paste("Missing required columns:", paste(missing, collapse = ", ")))
  }

  # ----------------------------
  # 2. Prepare data
  # ----------------------------

  # Enforce / check types

  # Numeric columns
  numeric_cols <- c(
    "kgha.volperm2",
    "kgha.areaperm2",
    "latitude",
    "longitude"
  )

  for (col in numeric_cols) {
    if (!is.numeric(plotData[[col]])) {
      warning(paste("Converting", col, "to numeric"))
      plotData[[col]] <- as.numeric(plotData[[col]])
    }
  }

  # Integer columns
  integer_cols <- c("TSSRF", "non_zero")

  for (col in integer_cols) {
    if (!is.integer(plotData[[col]])) {
      warning(paste("Converting", col, "to integer"))
      plotData[[col]] <- as.integer(plotData[[col]])
    }
  }

  # Factor columns
  factor_cols <- c("standtype", "ecoprovince")

  for (col in factor_cols) {
    if (!is.factor(plotData[[col]])) {
      warning(paste("Converting", col, "to factor"))
      plotData[[col]] <- as.factor(plotData[[col]])
    }
  }


  # ----------------------------
  # 4. Presence model
  # ----------------------------

  presence_model <- glm(
    non_zero ~ ecoprovince * standtype + TSSRF,
    data = plotData,
    family = binomial(link = "logit")
  )

  # ----------------------------
  # 5. Biomass model (robust)
  # ----------------------------

  # Restrict to conifer stands (CRITICAL)
  dat_conifer <- plotData[!(
    plotData$standtype %in% c("Larch", "Deciduous", "Deciduous-conifer mix")
  ), ]

  dat_conifer <- droplevels(dat_conifer)

  # Only non-zero biomass
  dat_nonzero <- subset(dat_conifer, non_zero == 1)  
  # ---- Step 1: global simple NLS (IMPORTANT)
  simple_nls <- nls(
    kgha.volperm2 ~ alpha / (1 + exp((xmid - TSSRF)/scal)),
    data = dat_nonzero,
    start = list(
      alpha = max(dat_nonzero$kgha.volperm2, na.rm = TRUE),
      xmid  = median(dat_nonzero$TSSRF, na.rm = TRUE),
      scal  = 5
    ),
    control = nls.control(maxiter = 200, warnOnly = TRUE)
  )

  coef_simple <- coef(simple_nls)

  # ---- Step 2: build starting values correctly

  dat_nonzero <- droplevels(dat_nonzero)

  n_alpha <- length(levels(dat_nonzero$standtype)) *
    length(levels(dat_nonzero$ecoprovince))

  n_xmid  <- length(levels(dat_nonzero$ecoprovince))

  start_vals <- c(
    rep(coef_simple["alpha"], n_alpha),
    rep(coef_simple["xmid"],  n_xmid),
    coef_simple["scal"]
  )

  # ---- Step 3: fit full nlme model

  biomass_model <- nlme(
    kgha.volperm2 ~ (alpha / (1 + exp((xmid - TSSRF)/scal))),
    data = dat_nonzero,
    fixed = list(
      alpha ~ standtype * ecoprovince,
      xmid  ~ ecoprovince,
      scal  ~ 1
    ),
    random = alpha ~ 1 | plot,
    weights = varIdent(form = ~ 1 | design),
    start = list(fixed = start_vals),
    control = list(tolerance = 100, opt = "nlm")
  )


  # ----------------------------
  # 6. Prediction function
  # ----------------------------

  predict_fn <- function(newdata) {

    # Ensure factors match
    newdata$standtype   <- factor(newdata$standtype, levels = levels(plotData$standtype))
    newdata$ecoprovince <- factor(newdata$ecoprovince, levels = levels(plotData$ecoprovince))

    # --- Presence probability
    p <- predict(presence_model, newdata, type = "response")

    # --- Biomass prediction
    # IMPORTANT: use predict.nlme
    biomass <- predict(
      biomass_model,
      newdata = newdata,
      level = 0   # fixed effects only (important for spatial prediction)
    )

    # --- Combine hurdle
    expected <- p * biomass

    return(expected)
  }

  # ----------------------------
  # 7. Return object
  # ----------------------------

  clean_names <- function(x) {
    names(x) <- gsub(" ", "_", names(x))
    names(x) <- gsub("\\.", "", names(x))
    names(x) <- gsub("\\((Intercept)\\)", "Intercept", names(x))
    return(x)
  }

  # ---- Presence coefficients
  prob <- as.list(clean_names(coef(presence_model)))

  # ---- Biomass coefficients
  bio <- fixef(biomass_model)

  alpha <- bio[grep("^alpha", names(bio))]
  alpha <- clean_names(alpha)
  names(alpha) <- gsub("^alpha_", "", names(alpha))
  alpha <- as.list(alpha)

  xmid <- bio[grep("^xmid", names(bio))]
  xmid <- clean_names(xmid)
  names(xmid) <- gsub("^xmid_", "", names(xmid))
  xmid <- as.list(xmid)

  scal <- unname(bio["scal"])

  # ---- Return final object
  return(list(
    lichen_prob_coefs = prob,
    predicted_biomass_alpha = alpha,
    predicted_biomass_xmid = xmid,
    predicted_biomass_scal = scal
  ))
}

#Plot datasets:
##from NWT
dat1 <- read.csv("G:/Home/working/projects/base_withSimInit/modules/WB_LichenBiomass/data/lichen_field_data/Lichen_data_NT.csv", header = TRUE, sep = ";")
#remove species column for merging dat1 and dat2
#dat1 <- dat1[ , -which(names(dat1) %in% c("species"))]
##from SK
dat2 <- read.csv("G:/Home/working/projects/base_withSimInit/modules/WB_LichenBiomass/data/lichen_field_data/Lichen_data_SK.csv", header = TRUE, sep = ";")

#merged datasets
dat <- rbind(dat1, dat2)

#function call
coefs <- fitLichenBiomassModel(dat)

#inspect coefficients
coefs$lichen_prob_coefs
coefs$predicted_biomass_alpha
coefs$predicted_biomass_xmid
coefs$predicted_biomass_scal

# ---------------------------------------------------
# 1. Model coefficients from Greuel et al. (2021)
# ---------------------------------------------------

# Logistic regression for presence/absence (lichen_prob)
# lichen_prob_coefs <- list(
#   Intercept = -0.500169,

#   # standtype main effects
#   standtypeDeciduous = -0.801061,
#   standtypeDeciduous_conifer_mix = -0.380172,
#   standtypeJack_pine = 0.953791,
#   standtypeLarch = -15.068047,
#   standtypePoorly_drained_spruce = 0.395372,
#   standtypeWell_drained_spruce = -0.587152,

#   # ecoprovince main effects
#   ecoprovinceCoppermine = -0.398703,
#   ecoprovinceGreat_Bear_Plains = -0.602398,
#   ecoprovinceHay_Slave_River = -0.724421,

#   # interactions
#   ecoprovinceCoppermine_standtypeDeciduous = 0.969629,
#   ecoprovinceGreat_Bear_Plains_standtypeDeciduous = -13.243396,
#   ecoprovinceHay_Slave_River_standtypeDeciduous = 0.478505,

#   ecoprovinceCoppermine_standtypeDeciduous_conifer_mix = 0.434797,
#   ecoprovinceGreat_Bear_Plains_standtypeDeciduous_conifer_mix = -13.664284,
#   ecoprovinceHay_Slave_River_standtypeDeciduous_conifer_mix = -0.533582,

#   ecoprovinceCoppermine_standtypeJack_pine = 1.595913,
#   ecoprovinceGreat_Bear_Plains_standtypeJack_pine = -0.074130,
#   ecoprovinceHay_Slave_River_standtypeJack_pine = -0.591750,

#   ecoprovinceHay_Slave_River_standtypeLarch = 13.223912,

#   ecoprovinceCoppermine_standtypePoorly_drained_spruce = -0.533398,
#   ecoprovinceGreat_Bear_Plains_standtypePoorly_drained_spruce = 0.818873,
#   ecoprovinceHay_Slave_River_standtypePoorly_drained_spruce = -0.318033,

#   ecoprovinceCoppermine_standtypeWell_drained_spruce = 0.929588,
#   ecoprovinceGreat_Bear_Plains_standtypeWell_drained_spruce = 1.393756,
#   ecoprovinceHay_Slave_River_standtypeWell_drained_spruce = 0.624810,

#   TSSRF = 0.014524
# )

# ---------------------------------------------------
# Nonlinear biomass model
# ---------------------------------------------------

# predicted_biomass_alpha <- list(

#   Intercept = 912.773075,

#   standtypeJack_pine = 519.237824,
#   standtypePoorly_drained_spruce = 1379.215795,
#   standtypeWell_drained_spruce = 178.352000,

#   ecoprovinceCoppermine = 72.311354,
#   ecoprovinceGreat_Bear_Plains = -382.594163,
#   ecoprovinceHay_Slave_River = -390.314399,

#   ecoprovinceCoppermine_standtypeJack_pine = -484.423470,
#   ecoprovinceCoppermine_standtypePoorly_drained_spruce = -1531.744131,
#   ecoprovinceCoppermine_standtypeWell_drained_spruce = -461.555551,

#   ecoprovinceGreat_Bear_Plains_standtypeJack_pine = 2201.925623,
#   ecoprovinceGreat_Bear_Plains_standtypePoorly_drained_spruce = 693.948820,
#   ecoprovinceGreat_Bear_Plains_standtypeWell_drained_spruce = 639.592595,

#   ecoprovinceHay_Slave_River_standtypeJack_pine = -118.815728,
#   ecoprovinceHay_Slave_River_standtypePoorly_drained_spruce = -543.170075,
#   ecoprovinceHay_Slave_River_standtypeWell_drained_spruce = 232.210759
# )

# predicted_biomass_xmid <- list(
#   Intercept = 28.041319,
#   ecoprovinceCoppermine = 17.202108,
#   ecoprovinceGreat_Bear_Plains = 44.979595,
#   ecoprovinceHay_Slave_River = 41.765281
# )

# predicted_biomass_scal <- 3.0647


# ---------------------------------------------------
# 2. Prediction function
# ---------------------------------------------------

predict_lichen_biomass <- function(ecoprov, standtype, TSSRF, model = NULL){

  # allow explicit model object or fall back to global `coefs` for backward compatibility
  if (is.null(model)) {
    if (exists("coefs", envir = .GlobalEnv)) {
      model <- get("coefs", envir = .GlobalEnv)
    } else if (exists("lichen_prob_coefs", envir = .GlobalEnv) &&
               exists("predicted_biomass_alpha", envir = .GlobalEnv) &&
               exists("predicted_biomass_xmid", envir = .GlobalEnv) &&
               exists("predicted_biomass_scal", envir = .GlobalEnv)) {
      # support older global-style variables if present
      model <- list(
        lichen_prob_coefs = get("lichen_prob_coefs", envir = .GlobalEnv),
        predicted_biomass_alpha = get("predicted_biomass_alpha", envir = .GlobalEnv),
        predicted_biomass_xmid = get("predicted_biomass_xmid", envir = .GlobalEnv),
        predicted_biomass_scal = get("predicted_biomass_scal", envir = .GlobalEnv)
      )
    } else {
      stop("A fitted model object must be provided as `model` or available as global 'coefs'.")
    }
  }

  # pull components locally for speed and clarity
  lprob <- model$lichen_prob_coefs
  palpha <- model$predicted_biomass_alpha
  pxmid  <- model$predicted_biomass_xmid
  pscal  <- model$predicted_biomass_scal

  # -----------------------------
  # Logistic regression (presence)
  # -----------------------------
  logit <- lprob$Intercept +

    ifelse(standtype==1, lprob$standtypeDeciduous, 0) +
    ifelse(standtype==2, lprob$standtypeDeciduous_conifer_mix, 0) +
    ifelse(standtype==4, lprob$standtypeJack_pine, 0) +
    ifelse(standtype==5, lprob$standtypeLarch, 0) +
    ifelse(standtype==6, lprob$standtypeWell_drained_spruce, 0) +
    ifelse(standtype==7, lprob$standtypePoorly_drained_spruce, 0) +

    ifelse(ecoprov==10, lprob$ecoprovinceCoppermine, 0) +
    ifelse(ecoprov==11, lprob$ecoprovinceGreat_Bear_Plains, 0) +
    ifelse(ecoprov==12, lprob$ecoprovinceHay_Slave_River, 0) +

    ifelse(ecoprov==10 & standtype==1, lprob$ecoprovinceCoppermine_standtypeDeciduous,0) +
    ifelse(ecoprov==11 & standtype==1, lprob$ecoprovinceGreat_Bear_Plains_standtypeDeciduous,0) +
    ifelse(ecoprov==12 & standtype==1, lprob$ecoprovinceHay_Slave_River_standtypeDeciduous,0) +

    ifelse(ecoprov==10 & standtype==2, lprob$ecoprovinceCoppermine_standtypeDeciduous_conifer_mix,0) +
    ifelse(ecoprov==11 & standtype==2, lprob$ecoprovinceGreat_Bear_Plains_standtypeDeciduous_conifer_mix,0) +
    ifelse(ecoprov==12 & standtype==2, lprob$ecoprovinceHay_Slave_River_standtypeDeciduous_conifer_mix,0) +

    ifelse(ecoprov==10 & standtype==4, lprob$ecoprovinceCoppermine_standtypeJack_pine,0) +
    ifelse(ecoprov==11 & standtype==4, lprob$ecoprovinceGreat_Bear_Plains_standtypeJack_pine,0) +
    ifelse(ecoprov==12 & standtype==4, lprob$ecoprovinceHay_Slave_River_standtypeJack_pine,0) +

    ifelse(ecoprov==12 & standtype==5, lprob$ecoprovinceHay_Slave_River_standtypeLarch,0) +

    ifelse(ecoprov==10 & standtype==7, lprob$ecoprovinceCoppermine_standtypePoorly_drained_spruce,0) +
    ifelse(ecoprov==11 & standtype==7, lprob$ecoprovinceGreat_Bear_Plains_standtypePoorly_drained_spruce,0) +
    ifelse(ecoprov==12 & standtype==7, lprob$ecoprovinceHay_Slave_River_standtypePoorly_drained_spruce,0) +

    ifelse(ecoprov==10 & standtype==6, lprob$ecoprovinceCoppermine_standtypeWell_drained_spruce,0) +
    ifelse(ecoprov==11 & standtype==6, lprob$ecoprovinceGreat_Bear_Plains_standtypeWell_drained_spruce,0) +
    ifelse(ecoprov==12 & standtype==6, lprob$ecoprovinceHay_Slave_River_standtypeWell_drained_spruce,0) +

    lprob$TSSRF * TSSRF

  p_presence <- 1/(1+exp(-logit))


  # -----------------------------
  # Nonlinear biomass
  # -----------------------------

  valid <- standtype %in% c(3,4,6,7)

  alpha <- rep(NA,length(standtype))
  xmid  <- rep(NA,length(standtype))

  alpha[valid] <-

    predicted_biomass_alpha$Intercept +

    ifelse(standtype[valid]==4, predicted_biomass_alpha$standtypeJack_pine,0) +
    ifelse(standtype[valid]==6, predicted_biomass_alpha$standtypeWell_drained_spruce,0) +
    ifelse(standtype[valid]==7, predicted_biomass_alpha$standtypePoorly_drained_spruce,0) +

    ifelse(ecoprov[valid]==10, predicted_biomass_alpha$ecoprovinceCoppermine,0) +
    ifelse(ecoprov[valid]==11, predicted_biomass_alpha$ecoprovinceGreat_Bear_Plains,0) +
    ifelse(ecoprov[valid]==12, predicted_biomass_alpha$ecoprovinceHay_Slave_River,0) +

    ifelse(ecoprov[valid]==10 & standtype[valid]==4,
           predicted_biomass_alpha$ecoprovinceCoppermine_standtypeJack_pine,0) +

    ifelse(ecoprov[valid]==10 & standtype[valid]==7,
           predicted_biomass_alpha$ecoprovinceCoppermine_standtypePoorly_drained_spruce,0) +

    ifelse(ecoprov[valid]==10 & standtype[valid]==6,
           predicted_biomass_alpha$ecoprovinceCoppermine_standtypeWell_drained_spruce,0) +

    ifelse(ecoprov[valid]==11 & standtype[valid]==4,
           predicted_biomass_alpha$ecoprovinceGreat_Bear_Plains_standtypeJack_pine,0) +

    ifelse(ecoprov[valid]==11 & standtype[valid]==7,
           predicted_biomass_alpha$ecoprovinceGreat_Bear_Plains_standtypePoorly_drained_spruce,0) +

    ifelse(ecoprov[valid]==11 & standtype[valid]==6,
           predicted_biomass_alpha$ecoprovinceGreat_Bear_Plains_standtypeWell_drained_spruce,0) +

    ifelse(ecoprov[valid]==12 & standtype[valid]==4,
           predicted_biomass_alpha$ecoprovinceHay_Slave_River_standtypeJack_pine,0) +

    ifelse(ecoprov[valid]==12 & standtype[valid]==7,
           predicted_biomass_alpha$ecoprovinceHay_Slave_River_standtypePoorly_drained_spruce,0) +

    ifelse(ecoprov[valid]==12 & standtype[valid]==6,
           predicted_biomass_alpha$ecoprovinceHay_Slave_River_standtypeWell_drained_spruce,0)


  xmid[valid] <- predicted_biomass_xmid$Intercept +
    ifelse(ecoprov[valid]==10, predicted_biomass_xmid$ecoprovinceCoppermine,0) +
    ifelse(ecoprov[valid]==11, predicted_biomass_xmid$ecoprovinceGreat_Bear_Plains,0) +
    ifelse(ecoprov[valid]==12, predicted_biomass_xmid$ecoprovinceHay_Slave_River,0)


  biomass <- rep(NA,length(standtype))

  biomass[valid] <- alpha[valid] /
    (1 + exp((xmid[valid] - TSSRF[valid]) / predicted_biomass_scal))


  # -----------------------------
  # Expected biomass
  # -----------------------------

  expected_biomass <- p_presence * biomass

  return(expected_biomass)
}

computeLichenBiomassMap <- function(
    cohortData,
    pixelGroupMap,
    ecoProvincesMap,
    HJForestclassesMap,
    nonForestedVegClassesMap,
  biomassMeansPerVegClassesDT,
  model = NULL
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

  # Isolate the rasters stack unique values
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

  # The model does not predict values for some forest 1 (deci), 2 (mixed) and 
  # 5 (larch) and vegetabion classes, we take them from the provided table.
  uniqueValsDT[biomassMeansPerVegClassesDT, on = "veg_class", biomass := i.mean_lichen_biomass]

# browser()
  # uniqueValsDT[order(veg_class, age), .(veg_class, age, biomass = format(biomass, scientific = FALSE))]

  # Biomass is in kg/ha. We have to divide by 10000 and multiply by the pixel size
  # uniqueValsDT$biomass <- uniqueValsDT$biomass / 10000 * prod(res(pixelGroupMap))
  
  # Use rasterizeReduced to create the map.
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