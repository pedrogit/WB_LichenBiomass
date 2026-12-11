testthat::test_that("A10 fills only missing group-zero biomass from usable land-cover means", {
  e <- new.env(parent = globalenv())
  root <- testthat::test_path("..", "..")
  sys.source(file.path(root, "R", "WB_LichenBiomass.R"), e)
  e$defineModule <- function(...) NULL
  sys.source(file.path(root, "WB_LichenBiomass.R"), e)
  e$P <- function(sim) sim$settings
  e$ncell <- terra::ncell
  grid <- terra::rast(nrows = 1, ncols = 12, xmin = 0, xmax = 1200,
                     ymin = 0, ymax = 100, crs = "EPSG:3005")
  raster <- function(values, name) {
    out <- terra::setValues(grid, values)
    names(out) <- name
    out
  }
  base_values <- c(NA, NA, 0, 5, NA, NA, NA, NA, NA, NA, NA, NA)
  biomass <- raster(base_values, "lichenBiomass")
  se <- raster(c(NA, NA, 2, 3, rep(NA, 8)), "lichenBiomassSE")
  age <- raster(rep(NA_real_, 12), "lichenAgeExtrapolationRisk")
  groups <- raster(c(rep(0, 4), 1, NA, rep(0, 6)), "pixelGroup")
  lcc <- terra::as.factor(raster(c(50, 100, 50, 50, 50, 50, NA, 999, 0, 1, 20, 30), "lcc"))
  lookup <- data.table::data.table(veg_class = c(0, 1, 20, 30, 50, 100),
    mean_lichen_biomass = c(0, 10, NA, 0, 100, 0),
    se_lichen_biomass = c(NA, NA, NA, NA, 7, NA),
    is_implicit_zero = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
  e$computeLichenBiomassMap <- function(..., computeAgeExtrapolationRisk = FALSE,
                                        computeLichenBiomassUncertainty = FALSE) {
    if (computeAgeExtrapolationRisk || computeLichenBiomassUncertainty) c(biomass, age, se) else biomass
  }
  values <- function(x) as.numeric(terra::values(x))
  sim <- list(settings = list(), pixelGroupMap = groups, WB_HartJohnstoneForestClassesMap = grid,
              WB_MeanBiomassPerVegClasses = lookup)
  testthat::expect_identical(values(e$reComputeLichenBiomassMap(sim)$WB_LichenBiomassMap), base_values)
  sim$settings <- list(fillPixelGroupZero = TRUE, computeAgeExtrapolationRisk = TRUE,
                       computeLichenBiomassUncertainty = TRUE)
  testthat::expect_error(e$reComputeLichenBiomassMap(sim), "requires WB_NonForestedVegClassesBaseLCCMap")
  sim$WB_NonForestedVegClassesBaseLCCMap <- terra::shift(lcc, dx = 10)
  testthat::expect_error(e$reComputeLichenBiomassMap(sim), "aligned to the lichen biomass grid")
  sim$WB_NonForestedVegClassesBaseLCCMap <- lcc
  on <- e$reComputeLichenBiomassMap(sim)
  testthat::expect_equal(values(on$WB_LichenBiomassMap), c(100, 0, 0, 5, rep(NA, 8)))
  testthat::expect_equal(values(on$WB_LichenBiomassUncertaintyMap), c(7, NA, 2, 3, rep(NA, 8)))
  testthat::expect_identical(values(on$WB_LichenAgeExtrapolationRiskMap), values(age))
  testthat::expect_identical(values(biomass), base_values)
  testthat::expect_identical(names(on$WB_LichenBiomassMap), "lichenBiomass")
})

testthat::test_that("A10 distinguishes GVA fallback zeros from documented class means", {
  e <- new.env(parent = globalenv())
  sys.source(testthat::test_path("..", "..", "R", "WB_LichenBiomass.R"), e)
  base <- data.table::data.table(veg_class = c(5, 100), mean_lichen_biomass = c(6, 0))
  results <- data.frame(land_cover_class = 30, wtd_mean = 0, N = 5)
  lookup <- e$lichenGVAClassMeans(results, "SCANFI", base)
  testthat::expect_equal(lookup$is_implicit_zero[match(c(30, 50, 100, 240), lookup$veg_class)],
                         c(FALSE, TRUE, FALSE, TRUE))
})
