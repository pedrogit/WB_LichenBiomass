testthat::test_that("each lichen init reads both field files and replaces the previous fit", {
  moduleDir <- normalizePath(file.path("..", ".."), mustWork = TRUE)
  e <- new.env(parent = globalenv())
  sys.source(file.path(moduleDir, "R", "WB_LichenBiomass.R"), envir = e)
  e$defineModule <- function(...) NULL
  sys.source(file.path(moduleDir, "WB_LichenBiomass.R"), envir = e)

  # Use an isolated copy so changing training values cannot affect the real data.
  dataDir <- withr::local_tempdir(tmpdir = Sys.getenv("WB_LICHEN_TEST_SCRATCH", unset = tempdir()))
  testthat::expect_true(file.copy(file.path(moduleDir, "data", "lichenFieldData"), dataDir, recursive = TRUE))
  e$dataPath <- function(sim) dataDir
  e$suppliedElsewhere <- function(...) TRUE
  e$P <- function(sim) list(WB_LichenBiomassTimeStep = 1)
  e$mod <- new.env(parent = emptyenv())
  e$start <- function(sim) 0
  e$scheduleEvent <- function(sim, ...) sim

  first <- e$doEvent.WB_LichenBiomass(list(), 0, "init")
  model <- first$WB_LichenBiomassModel
  testthat::expect_s3_class(model$presence, "glm")
  testthat::expect_s3_class(model$biomass, "nlme")
  testthat::expect_equal(stats::nobs(model$presence), 2010)
  combinations <- expand.grid(ecoprov = 9:12, standtype = c(3, 4, 6, 7))
  fitted <- e$predict_lichen_biomass(combinations$ecoprov, combinations$standtype,
                                    rep(80, nrow(combinations)), model)
  testthat::expect_true(all(is.finite(fitted) & fitted > 0))
  baseline <- e$predict_lichen_biomass(9, 4, 80, model)
  testthat::expect_true(is.finite(baseline) && baseline > 0)

  # Change both files before the second init. Scaling biomass leaves presence unchanged.
  for (name in c("LichenData_NT.csv", "LichenData_SK.csv")) {
    path <- file.path(dataDir, "lichenFieldData", name)
    plots <- utils::read.csv(path, sep = ";")
    plots$kgha.volperm2 <- 2 * plots$kgha.volperm2
    utils::write.table(plots, path, sep = ";", row.names = FALSE)
  }
  second <- e$doEvent.WB_LichenBiomass(first, 0, "init")
  fresh <- second$WB_LichenBiomassModel
  testthat::expect_equal(stats::coef(fresh$presence), stats::coef(model$presence))
  testthat::expect_equal(e$predict_lichen_biomass(9, 4, 80, fresh), 2 * baseline, tolerance = 0.02)
  e$computeLichenBiomassMap <- function(..., model) model
  e$ncell <- function(...) 0
  testthat::expect_identical(e$reComputeLichenBiomassMap(second)$WB_LichenBiomassMap, fresh)

  file.rename(file.path(dataDir, "lichenFieldData", "LichenData_SK.csv"),
              file.path(dataDir, "lichenFieldData", "LichenData_SK.saved"))
  testthat::expect_error(e$doEvent.WB_LichenBiomass(second, 0, "init"), "Missing lichen field data: .*LichenData_SK.csv")
})
