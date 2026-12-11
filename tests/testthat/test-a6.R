testthat::test_that("A6 diagnostics preserve biomass and GVA changes only opted-in lookup values", {
  e <- new.env(parent = globalenv())
  root <- testthat::test_path("..", "..")
  sys.source(file.path(root, "R", "WB_LichenBiomass.R"), e)
  e$defineModule <- function(...) NULL
  sys.source(file.path(root, "WB_LichenBiomass.R"), e)
  e$ncell <- terra::ncell
  e$P <- function(sim) sim$settings
  grid <- terra::rast(nrow = 1, ncol = 5, vals = 1:5)
  raster <- function(vals, name) {
    out <- terra::setValues(grid, vals)
    names(out) <- name
    out
  }
  base <- data.table::fread(file.path(root, "data", "meanBiomassPerNTEMSLCC.csv"))
  results <- data.frame(land_cover_class = c(20, 30, 50, 220, 230),
                        wtd_mean = c(2, 17, 100, 25, 30), N = c(4, 4, 2, 4, 4), wtd_se = rep(2, 5))
  lookup <- e$lichenGVAClassMeans(list(cropped_land_cover1_SCANFI = results), "SCANFI", base)
  testthat::expect_equal(lookup$mean_lichen_biomass[match(c(20, 30, 50, 1, 2, 5, 240), lookup$veg_class)],
                         c(NA, 17, 781.1, 25, 30, 6.75, 781.1))
  testthat::expect_equal(lookup$se_lichen_biomass[match(c(20, 30, 50, 1, 2, 5, 240), lookup$veg_class)],
                         c(NA, 2, NA, 2, 2, NA, NA))

  ranges <- data.table::data.table(eco_prov = 0, veg_class = 4, min_TSSRF = 20, max_TSSRF = 80)
  model <- list(trainingAgeRange = ranges, value = 12)
  e$predict_lichen_biomass <- function(ecoprov, standtype, TSSRF, model) {
    ifelse(standtype == 4, model$value, NA_real_)
  }
  sim <- list(cohortData = data.table::data.table(pixelGroup = 1:5, age = c(20, 100, 10, 10, 20), B = 1),
              pixelGroupMap = grid, EcoProvincesMap = raster(c(9, 9, 9, 9, 11), "ecoprov"),
              WB_HartJohnstoneForestClassesMap = raster(c(4, 4, NA, 1, 4), "standtype"),
              WB_NonForestedVegClassesMap = raster(c(NA, NA, 30, NA, NA), "standtype"),
              WB_MeanBiomassPerVegClasses = base, WB_LichenBiomassModel = model,
              weighted_mean_results = results,
              lichenModelBootstrapFits = list(list(trainingAgeRange = ranges, value = 10),
                                              list(trainingAgeRange = ranges, value = 14)))
  values <- function(r) as.numeric(terra::values(r))
  off <- e$reComputeLichenBiomassMap(sim)
  testthat::expect_null(off$WB_LichenBiomassUncertaintyMap)
  testthat::expect_null(off$WB_LichenAgeExtrapolationRiskMap)
  sim$settings <- list(computeAgeExtrapolationRisk = TRUE, computeLichenBiomassUncertainty = TRUE)
  on <- e$reComputeLichenBiomassMap(sim)
  testthat::expect_equal(values(on$WB_LichenBiomassMap), values(off$WB_LichenBiomassMap))
  testthat::expect_equal(values(on$WB_LichenAgeExtrapolationRiskMap), c(0, 1, NA, NA, NA))
  testthat::expect_equal(values(on$WB_LichenBiomassUncertaintyMap), c(sqrt(8), sqrt(8), NA, NA, NA))
  sim$settings <- c(sim$settings, list(useGVAClassMeans = TRUE, gvaLandCoverName = "SCANFI", gvaMinPlots = 3))
  on <- e$reComputeLichenBiomassMap(sim)
  testthat::expect_equal(values(on$WB_LichenBiomassMap), c(12, 12, 17, 25, 12))
  testthat::expect_equal(values(on$WB_LichenBiomassUncertaintyMap), c(sqrt(8), sqrt(8), 2, 2, NA))
  sim$WB_NonForestedVegClassesMap <- raster(c(NA, NA, 32, NA, NA), "standtype")
  testthat::expect_error(e$reComputeLichenBiomassMap(sim), "incompatible land-cover codes")
})

testthat::test_that("bootstrap keeps quadrats together and restores the caller's RNG", {
  e <- new.env()
  sys.source(testthat::test_path("..", "..", "R", "WB_LichenBiomass.R"), e)
  plots <- data.frame(plot = rep(letters[1:3], each = 2), quadrat = rep(1:2, 3))
  e$fitLichenBiomassModel <- identity
  withr::local_seed(43)
  seed <- .Random.seed
  fits <- e$bootstrapLichenBiomassModel(plots, 4)
  testthat::expect_identical(.Random.seed, seed)
  testthat::expect_length(fits, 4)
  for (draw in fits) testthat::expect_true(all(table(draw$plot) == 2))
})
