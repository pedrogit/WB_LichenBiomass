testthat::test_that("lichen receives current forest and nonforest classes at both shared times", {
  moduleDir <- normalizePath(file.path("..", ".."), mustWork = TRUE)
  siblings <- c("WB_HartJohnstoneForestClasses", "WB_VegBasedDrainage", "WB_NonForestedVegClasses")
  for (name in siblings) {
    testthat::skip_if_not(file.exists(file.path(dirname(moduleDir), name, paste0(name, ".R"))),
                          paste("Sibling module unavailable:", name))
  }
  for (pkg in c("SpaDES.core", "LandR", "randomForest", "caret")) {
    testthat::skip_if_not_installed(pkg)
  }
  withr::local_options(list(spades.useRequire = FALSE, Require.install = FALSE,
                            Require.offlineMode = TRUE))
  root <- withr::local_tempdir(tmpdir = Sys.getenv("WB_LICHEN_TEST_SCRATCH", unset = tempdir()))
  modulePath <- file.path(root, "modules")
  modules <- c("Biomass_core", siblings, "WB_LichenBiomass")
  for (name in modules) {
    source <- if (name == "Biomass_core") file.path("fixtures", name) else file.path(dirname(moduleDir), name)
    target <- file.path(modulePath, name)
    dir.create(target, recursive = TRUE)
    files <- file.path(source, c(paste0(name, ".R"), "R", if (name == "WB_LichenBiomass") "data"))
    stopifnot(all(file.copy(files[file.exists(files)], target, recursive = TRUE)))
  }

  # Capture the inputs at the prediction call, not the forest map after the queue drains.
  cat("\ncomputeLichenBiomassMap <- function(cohortData, pixelGroupMap, ecoProvincesMap,\n",
      "  HJForestclassesMap, nonForestedVegClassesMap, biomassMeansPerVegClassesDT, model) {\n",
      "  terra::init(pixelGroupMap, 1)\n",
      "}\n",
      file = file.path(modulePath, "WB_LichenBiomass", "R", "WB_LichenBiomass.R"), append = TRUE, sep = "")
  cat("\nrecomputeAndRecord <- reComputeLichenBiomassMap\n",
      "reComputeLichenBiomassMap <- function(sim) {\n",
      "  sim$lichenInputs <- c(sim$lichenInputs, list(list(\n",
      "    forest = as.numeric(terra::values(sim$WB_HartJohnstoneForestClassesMap)),\n",
      "    nonforest = as.numeric(terra::values(sim$WB_NonForestedVegClassesMap)))))\n",
      "  recomputeAndRecord(sim)\n",
      "}\n",
      file = file.path(modulePath, "WB_LichenBiomass", "WB_LichenBiomass.R"), append = TRUE, sep = "")

  grid <- terra::rast(nrows = 1, ncols = 4, xmin = 0, xmax = 400,
                      ymin = 0, ymax = 100, crs = "EPSG:3005", vals = c(1:3, NA))
  train <- data.frame(twi = rep(c(0, 10), each = 4), drainage = factor(
    rep(c("well.drained", "poorly.drained"), each = 4),
    levels = c("poorly.drained", "well.drained")))
  objects <- list(
    pixelGroupMap = grid,
    cohortData = data.table::data.table(pixelGroup = 1:3, speciesCode = factor("Pice_mar"), B = 100),
    rasterToMatch = terra::init(grid, 1),
    WB_NonForestedVegClassesBaseLCCMap = terra::setValues(grid, c(20, 40, 50, 80)),
    WB_VegBasedDrainageModel = randomForest::randomForest(
      drainage ~ twi, train, ntree = 1, mtry = 1, replace = FALSE, sampsize = nrow(train)),
    TWIMap = terra::init(grid, 0),
    EcoProvincesMap = terra::init(grid, 10)
  )
  for (name in c("DownslopeDistMap", "AspectMap", "WB_VBD_ClayMap", "WB_VBD_SandMap",
                 "WB_VBD_SiltMap", "WB_VBD_BDMap")) {
    objects[[name]] <- terra::init(grid, 1)
  }

  # Neither map module overrides its interval: both must inherit the fixture's 2.5 years.
  times <- c(0, 2.5)
  sim <- SpaDES.core::simInit(
    modules = modules, objects = objects,
    params = list(WB_HartJohnstoneForestClasses = list(useDrainage = TRUE)),
    times = list(start = times[1], end = times[2], timeunit = "year"),
    paths = list(modulePath = modulePath, inputPath = file.path(root, "inputs"),
                 outputPath = file.path(root, "outputs"), cachePath = file.path(root, "cache"))
  )
  sim <- SpaDES.core::spades(sim)

  testthat::expect_true(SpaDES.core::params(sim)$WB_LichenBiomass$fillPixelGroupZero)
  testthat::expect_equal(sim$lichenInputs, list(
    list(forest = c(6, NA, 6, NA), nonforest = c(NA, 40, NA, 80)),
    list(forest = c(7, NA, NA, NA), nonforest = c(NA, 40, 50, 80))
  ))
  done <- as.data.frame(SpaDES.core::completed(sim))
  for (i in seq_along(times)) {
    order <- c(if (i == 1) c("mortalityAndGrowth", "summaryBGM") else "update",
               "reComputeNonForestedAreaMap", "reComputeHJForestClassesMap",
               "reComputeDrainageMap", "refineHJForestClassesMap", "reComputeLichenBiomassMap")
    testthat::expect_identical(done$eventType[done$eventTime == times[i] & done$eventType %in% order], order)
  }
})
