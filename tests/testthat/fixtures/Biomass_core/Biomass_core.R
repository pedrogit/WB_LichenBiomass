# Synthetic stand updates, using the production growth and summary priorities.
defineModule(sim, list(
  name = "Biomass_core", description = "Synthetic stand updates for scheduling tests",
  keywords = "test", authors = person("Project", "Contributors", role = c("aut", "cre")),
  childModules = character(), version = list(Biomass_core = numeric_version("0.0.1")),
  timeframe = as.POSIXlt(c(NA, NA)), timeunit = "year",
  reqdPkgs = list("terra", "data.table"),
  parameters = rbind(defineParameter("successionTimestep", "numeric", 2.5, 0, NA, "Test interval")),
  outputObjects = rbind(
    createsOutput("pixelGroupMap", "SpatRast", "Updated forest mask"),
    createsOutput("cohortData", "data.table", "Updated cohorts")
  )
))

doEvent.Biomass_core <- function(sim, eventTime, eventType) {
  switch(eventType,
    init = {
      sim <- scheduleEvent(sim, start(sim), "Biomass_core", "mortalityAndGrowth", 6)
      sim <- scheduleEvent(sim, start(sim), "Biomass_core", "summaryBGM", 8.25)
      sim <- scheduleEvent(sim, start(sim) + P(sim)$successionTimestep, "Biomass_core", "update", 7)
    },
    mortalityAndGrowth = {
      sim$pixelGroupMap[2] <- NA
      sim$cohortData <- sim$cohortData[pixelGroup != 2L]
    },
    summaryBGM = {},
    update = {
      sim$pixelGroupMap[3] <- NA
      sim$cohortData <- sim$cohortData[pixelGroup != 3L]
      # Changing wetness changes the real drainage prediction for the remaining spruce.
      sim$TWIMap[1] <- 10
    }
  )
  invisible(sim)
}
