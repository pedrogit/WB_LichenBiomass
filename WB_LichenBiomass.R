defineModule(sim, list(
  name = "WB_LichenBiomass",
  description = paste("Compute lichen biomass according to the Greuel, Degre-Timmons model (2021)"),
  keywords = c("lichen", "biomass", "western boreal"),
  authors =  c(
    person("Pierre", "Racine", email= "pierre.racine@sbf.ulaval.ca", role = "aut"),
    person("Andres", "Caseiro Guilhem", email= "andres.caseiro-guilhem.1@ulaval.ca", role = "aut")
  ),
  childModules = character(0),
  version = list(WB_LichenBiomass = "0.0.0.1"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  # citation = list("citation.bib"),
  # documentation = list("NEWS.md", "README.md", "WB_LichenBiomass.Rmd"),
  reqdPkgs = list("reproducible", "nlme"),
  loadOrder = list(after = c("WB_HartJohnstoneForestClasses")),
  parameters = rbind(
    defineParameter("WB_LichenBiomassTimeStep", "numeric", NA_real_, NA, NA,
                    "Years between lichen map updates. NA follows Biomass_core, or defaults to 10 years without it."),
    defineParameter("fillPixelGroupZero", "logical", TRUE, NA, NA,
                    "Fill missing biomass only at pixel group zero using aligned base land-cover class means."),
    defineParameter("useGVAClassMeans", "logical", FALSE, NA, NA,
                    "Use supplied GVA means with a matching SCANFI nonforest map."),
    defineParameter("gvaLandCoverName", "character", "SCANFI", NA, NA,
                    "Name of the matching SCANFI product in weighted_mean_results."),
    defineParameter("gvaMinPlots", "numeric", 3, 1, NA, "Minimum plot count for a GVA class mean."),
    defineParameter("computeAgeExtrapolationRisk", "logical", FALSE, NA, NA,
                    "Flag direct model predictions outside the observed age bounds."),
    defineParameter("computeLichenBiomassUncertainty", "logical", FALSE, NA, NA,
                    "Map the standard deviation of plot-bootstrap predictions and available GVA class-mean SEs."),
    defineParameter("saveLichenModelFit", "logical", FALSE, NA, NA,
                    "Export fresh lichen model coefficients to an RDS file in the SpaDES output directory."),
    defineParameter("lichenBiomassBootstrapB", "numeric", 100, 1, NA,
                    "Number of plot bootstrap draws at initialization when uncertainty is enabled.")
  ),
  inputObjects = rbind(
    expectsInput(objectName = "WB_HartJohnstoneForestClassesMap",
                 objectClass = "SpatRast",
                 desc = paste("WB_HartJohnstoneForestClassesMap from the ",
                              "WB_HartJohnstoneForestClasses module used as ",
                              "standtype."),
                 sourceURL = NA),
    expectsInput("WB_NonForestedVegClassesMap", "SpatRast",
                 "Nonforest vegetation classes used where forest classes are missing.",
                 sourceURL = NA),
    expectsInput("WB_NonForestedVegClassesBaseLCCMap", "SpatRast",
                 "Optional unmasked-by-forest land cover; required at map updates when fillPixelGroupZero is enabled.",
                 sourceURL = NA),
    expectsInput(objectName = "EcoProvincesMap", 
                 objectClass = "SpatVector", 
                 desc = "SpatRaster of north american ecoprovinces.", 
                 sourceURL = "https://dmap-prod-oms-edc.s3.us-east-1.amazonaws.com/ORD/Ecoregions/cec_na/NA_CEC_Eco_Level3.zip"),
    expectsInput("cohortData",  "data.table",
                 desc = paste("Initial community table, created from available ",
                              "biomass (g/m2) age and species cover data, as well ",
                              "as ecozonation information",
                              "Columns: B, pixelGroup, speciesCode.")),
    expectsInput("pixelGroupMap", "SpatRast",
                 desc = "Initial community map that has mapcodes match initial ",
                        "community table"),
    expectsInput("WB_MeanBiomassPerVegClasses", "data.table",
                 desc = "CSV table of static values for mean biomass per MVI and ",
                        "some HartJohnstone forest classes"),
    expectsInput("weighted_mean_results", "list", "Optional GVA means (kg/ha) for a matching SCANFI product.",
                 sourceURL = NA)
    
  ),
  outputObjects = rbind(
    createsOutput(objectName = "WB_LichenBiomassMap", 
                  objectClass = "SpatRast", 
                  desc = "Lichen biomass map predicted from the model"),
    createsOutput("WB_LichenAgeExtrapolationRiskMap", "SpatRaster", "Optional observed training age range flags."),
    createsOutput("WB_LichenBiomassUncertaintyMap", "SpatRaster", "Optional standard errors of estimated biomass in kg/ha.")
  )
))

doEvent.WB_LichenBiomass = function(sim, eventTime, eventType) {
  # On shared timesteps, wait for the nonforest map (8.4) and spruce refinement (8.7).
  mapPriority <- 8.8
  switch(
    eventType,
    
    init = {
      interval <- P(sim)$WB_LichenBiomassTimeStep
      if (identical(interval, NA_real_) || identical(interval, NA)) {
        interval <- params(sim)$Biomass_core$successionTimestep
        if (is.null(interval)) interval <- 10
      }
      if (length(interval) != 1L || !is.numeric(interval) || !is.finite(interval) || interval <= 0)
        stop("WB_LichenBiomassTimeStep must be a single finite positive number or NA.")
      mod$lichenMapInterval <- interval
      mod$lichenMapIndex <- 0L
      sim <- Init(sim)
      sim <- scheduleEvent(sim, start(sim), "WB_LichenBiomass", "reComputeLichenBiomassMap",
                           eventPriority = mapPriority)
    },
    
    reComputeLichenBiomassMap = {
      sim <- reComputeLichenBiomassMap(sim)
      # Use the same time origin as the forest and drainage modules to avoid drift.
      mod$lichenMapIndex <- mod$lichenMapIndex + 1L
      nextTime <- start(sim) + mod$lichenMapIndex * mod$lichenMapInterval
      if (nextTime <= end(sim))
        sim <- scheduleEvent(sim, nextTime, "WB_LichenBiomass", "reComputeLichenBiomassMap",
                             eventPriority = mapPriority)
    },
    warning(noEventWarning(sim))
  )
  return(invisible(sim))
}

#' Fit the lichen model and prepare any missing stand inputs at initialization.
#' @param sim SpaDES simulation state for this module.
#' @return Simulation state with a fresh `WB_LichenBiomassModel` and any stand
#'   inputs generated by the fallback branches.
#' @details The fit is replaced on every init and reused by later map events.
#'   With `saveLichenModelFit` enabled, writes the fitted coefficients to the output directory.
Init <- function(sim){
  # Refit on every init, even if the simulation already contains a model.
  fieldDataDir <- file.path(dataPath(sim), "lichenFieldData")
  if (isTRUE(P(sim)$computeLichenBiomassUncertainty)) {
    plots <- readLichenBiomassPlots(fieldDataDir)
    sim$WB_LichenBiomassModel <- fitLichenBiomassFromFiles(fieldDataDir, plots)
    sim$lichenModelBootstrapFits <- bootstrapLichenBiomassModel(
      plots, P(sim)$lichenBiomassBootstrapB
    )
  } else {
    sim$WB_LichenBiomassModel <- fitLichenBiomassFromFiles(fieldDataDir)
  }
  if (isTRUE(P(sim)$saveLichenModelFit)) {
    path <- file.path(outputPath(sim), paste0("WB_LichenModelFit_", time(sim), ".rds"))
    if (file.exists(path)) stop("Lichen coefficient export already exists: ", path, call. = FALSE)
    saveRDS(lichenCoefficientExport(sim$WB_LichenBiomassModel), path)
    message("Saved lichen model coefficients to ", path)
  }

  # We initiate a fake cohortData here because it is dependent on sim$pixelGroupMap
  # We do that only if it is not supplied by another module (like Biomass_core)
  # We have also set loadOrder to "after Biomass_core" so pixelGroupMap should be initialized
  if (!suppliedElsewhere(sim$cohortData) && !is.null(sim$pixelGroupMap)) {
    nbGroup <- length(unique(values(sim$pixelGroupMap)))
    message("##############################################################################")   
    message("cohortData not supplied.")   
    message("Please provide one. Generating random cohort data for ", nbGroup, " pixel groups...")
    sim$cohortData <- getRandomCohortData(nbPixelGroup = nbGroup, 
                                          pixelSize = res(sim$pixelGroupMap)[1])
  }
  
  if(!suppliedElsewhere("WB_HartJohnstoneForestClassesMap", sim) && !is.null(sim$cohortData) && !is.null(sim$pixelGroupMap)){
    source("https://raw.githubusercontent.com/pedrogit/WB_HartJohnstoneForestClasses/refs/heads/main/R/WB_HartJohnstoneForestClasses.r")
    sim$WB_HartJohnstoneForestClassesMap <- classifyStand(
      cohortData = sim$cohortData, 
      pixelGroupMap = sim$pixelGroupMap
    )
  }
  return(invisible(sim))
}

#' Update the lichen biomass map using the current stand inputs and existing fit.
#' @param sim SpaDES simulation state with inputs and the model fitted at init.
#' @return Simulation state with `WB_LichenBiomassMap` updated in kg/ha.
reComputeLichenBiomassMap <- function(sim) {
  # Pass the stored fit explicitly so map updates do not refit the model.
  message("Recomputing sim$WB_LichenBiomassMap for ", 
          format(ncell(sim$WB_HartJohnstoneForestClassesMap), scientific = FALSE), " pixels..")

  settings <- P(sim)
  means <- sim$WB_MeanBiomassPerVegClasses
  if (isTRUE(settings$useGVAClassMeans)) {
    means <- lichenGVAClassMeans(sim$weighted_mean_results, settings$gvaLandCoverName, means, settings$gvaMinPlots)
    codes <- terra::freq(sim$WB_NonForestedVegClassesMap)$value
    if (any(!codes %in% setdiff(means$veg_class, c(1, 2, 5)))) {
      stop("GVA class means require a matching SCANFI nonforest map; found incompatible land-cover codes.")
    }
  }
  args <- list(
    sim$cohortData,
    sim$pixelGroupMap,
    sim$EcoProvincesMap,
    sim$WB_HartJohnstoneForestClassesMap,
    sim$WB_NonForestedVegClassesMap,
    means,
    model = sim$WB_LichenBiomassModel
  )
  age <- isTRUE(settings$computeAgeExtrapolationRisk)
  uncertainty <- isTRUE(settings$computeLichenBiomassUncertainty)
  if (age) args$computeAgeExtrapolationRisk <- TRUE
  if (uncertainty) {
    args$computeLichenBiomassUncertainty <- TRUE
    args$bootstrapFits <- sim$lichenModelBootstrapFits
  }
  prediction <- do.call(computeLichenBiomassMap, args)
  sim$WB_LichenBiomassMap <- if (age || uncertainty) prediction[["lichenBiomass"]] else prediction
  if (age) sim$WB_LichenAgeExtrapolationRiskMap <- prediction[["lichenAgeExtrapolationRisk"]]
  if (uncertainty) sim$WB_LichenBiomassUncertaintyMap <- prediction[["lichenBiomassSE"]]
  if (isTRUE(settings$fillPixelGroupZero)) {
    filled <- fillLichenGroupZero(sim$WB_LichenBiomassMap, sim$pixelGroupMap,
                                  sim$WB_NonForestedVegClassesBaseLCCMap, means,
                                  if (uncertainty) sim$WB_LichenBiomassUncertaintyMap)
    sim$WB_LichenBiomassMap <- filled$biomass
    if (uncertainty) sim$WB_LichenBiomassUncertaintyMap <- filled$se
  }
  
  return(invisible(sim))
}

.inputObjects <- function(sim) {
  userTags <- c(currentModule(sim), "function:.inputObjects")
  if(!suppliedElsewhere("pixelGroupMap", sim)){
    nbGroup <- 200
    pixelGroupRastWidth <- 1000
    message("##############################################################################")   
    message("pixelGrouMap not supplied.")   
    message("Please provide one. Creating random map ", pixelGroupRastWidth, " pixels by ", 
            pixelGroupRastWidth, " pixels with ", nbGroup, " groups...")
    
    sim$pixelGroupMap <- Cache(
      getRandomCategoricalMap,
      origin = c(-667296, 1758502),
      ncol = pixelGroupRastWidth,
      nrow = pixelGroupRastWidth,
      crs = "ESRI:102002",
      nbregion = nbGroup,
      seed = 100,
      userTags = c(userTags, "WB_pixelGroupMap"), 
      omitArgs = c("userTags")
    )
  }
  
  if (!is.null(sim$WB_HartJohnstoneForestClassesMap)){
    baseRast <- sim$WB_HartJohnstoneForestClassesMap
  }
  else if (!is.null(sim$pixelGroupMap)){
    baseRast <- sim$pixelGroupMap
  }
  else if (!is.null(sim$rasterToMatch)){
    baseRast <- sim$rasterToMatch
  }
  else {
    stop(paste("At least one of WB_HartJohnstoneForestClassesMap, pixelGroupMap or ",
               "rasterToMatch must be defined in sim before WB_LichenBiomass can be initialized..."))
  }
  
  ##############################################################################
  # Download, process and cache ecoprovince if it is not supplied
  # https://www.epa.gov/eco-research/ecoregions-north-america
  ##############################################################################
  if(!suppliedElsewhere("EcoProvincesMap", sim)){
    message("##############################################################################")   
    message("EcoProvincesMap not supplied.")   
    message("Downloading and projecting raster NAs with SoilGrids values...")
    ecoProv <- Cache(
      prepInputs,
      url = extractURL("EcoProvincesMap", sim),
      targetFile = "NA_CEC_Eco_Level3.shp",
      destinationPath = getPaths()$cache,
      projectTo = baseRast,
      cropTo = vect(ext(baseRast), crs(baseRast)),
      writeTo = file.path(getPaths()$cache, "NA_CEC_Eco_Level3_postProcessed.shp"),
      fun = terra::vect,
      userTags = c(userTags, "NA_CEC_Eco_Level3_postProcessed.shp"),
      overwrite = TRUE
    )

    ecoProv <- ecoProv[, c("NA_L3NAME")]
    ecoProv$NA_L3NAME <- as.factor(ecoProv$NA_L3NAME)
    names(ecoProv)[names(ecoProv) == "NA_L3NAME"] <- "ecoprov"
    sim$EcoProvincesMap <- rasterize(ecoProv, baseRast, field = "ecoprov")
    
    # Alternative dataset from Canada Open
    # # https://open.canada.ca/data/en/dataset/98fa7335-fbfe-4289-9a0e-d6bf3874b424
    # sim$EcoProvincesMap <- Cache(
    #   prepInputs,
    #   url = "https://agriculture.canada.ca/atlas/data_donnees/nationalEcologicalFramework/data_donnees/geoJSON/ep/nef_ca_ter_ecoprovince_v2_2.geojson",
    #   targetFile = "nef_ca_ter_ecoprovince_v2_2.geojson",
    #   destinationPath = getPaths()$cache,
    #   projectTo = plotAndPixelGroupAreaRast,
    #   cropTo = plotAndPixelGroupArea,
    #   writeTo = file.path(getPaths()$cache, paste0("nef_ca_ter_ecoprovince_v2_2_postProcessed.geojson")),
    #   fun = terra::vect
    # )
    # sim$EcoProvincesMap <- sim$EcoProvincesMap[, c("ECOPROVINCE_NAME_EN")]
    # sim$EcoProvincesMap$ECOPROVINCE_NAME_EN <- as.factor(sim$EcoProvincesMap$ECOPROVINCE_NAME_EN)
  }

  ##############################################################################
  # Load the supplied biomass table if an alternative one is not provided by the 
  # user. 
  ##############################################################################
  if(!suppliedElsewhere("WB_MeanBiomassPerVegClasses")){
    sim$WB_MeanBiomassPerVegClasses <- fread(file.path(dataPath(sim), "meanBiomassPerNTEMSLCC.csv"))
  }
  return(invisible(sim))
}
