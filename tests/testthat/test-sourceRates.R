library(data.table)

test_that("buildAEPSTable sums the annual rates of each provider and states POE over IT", {
  Rates <- data.table(source_id = c("A:1", "A:2", "B!rlz-3"), imt = "PGA", iml = .1, afoe = c(.01, .02, .005))
  Before <- copy(Rates)
  OUT <- buildAEPSTable(Rates, IT = 50, modelID = "M", siteID = "S", VS30 = 760, lon = -70, lat = -30)
  expect_identical(Rates, Before)
  expect_identical(names(OUT), c("AEPSTable", "selection"))
  expect_identical(OUT$AEPSTable$providerID, c("A", "B"))
  # Rates of independent Poisson sources add; POE = 1 - exp(-AEP IT) and
  # TR = 1 / AEP (newmark, "Uniform hazard spectra from seismic hazard curves").
  expect_equal(OUT$AEPSTable$AEP, c(.03, .005))
  expect_equal(OUT$AEPSTable$POE, 1 - exp(-OUT$AEPSTable$AEP * 50))
  expect_equal(OUT$AEPSTable$TR, 1 / OUT$AEPSTable$AEP)
  expect_identical(OUT$selection, "complete (no source-count threshold crossed)")
  expect_equal(buildAEPSTable(Rates[, .(src_id = source_id, imt, iml, rate = afoe)], 50, "M", "S", 760, -70, -30), OUT)
})

test_that("buildAEPSTable accepts all the source rates of the SABP0 fixture cell", {
  Rates <- readFixtureRates()
  # Parsed input rates are those of the reference columns.
  expect_equal(tableColumns(Rates), referenceColumns("readFixtureRates"))
  OUT <- buildAEPSTable(Rates, IT = 50, modelID = "SABP0", siteID = "caldera", VS30 = 760,
                        lon = -70.3425, lat = -33.2183)
  expect_setequal(OUT$AEPSTable$providerID, .extractProviderID(Rates$source_id))
  expect_identical(OUT$selection, "complete (no source-count threshold crossed)")
})

test_that("more than MAXSOURCES sources keep the named ones or report the top-N truncation", {
  Sources <- sprintf("SRC%02d", seq_len(60L))
  Many <- data.table(source_id = rep(Sources, each = 2L), imt = "PGA", iml = rep(c(.1, .2), 60L),
                     afoe = as.vector(outer(c(.010, .002), seq_len(60L), "/")))
  Truncated <- suppressMessages(buildAEPSTable(Many, 50, "M", "S", 760, -70, -30))
  expect_identical(unique(Truncated$AEPSTable$providerID), Sources[1:50])
  expect_identical(Truncated$selection, paste0("TRUNCATED: top-50 of 60 by sum(abs(afoe)); no named sources ",
                                               "were given; discarded mass NOT represented"))
  Named <- suppressMessages(buildAEPSTable(Many, 50, "M", "S", 760, -70, -30, namedSources = Sources[1:10]))
  expect_setequal(Named$AEPSTable$providerID, c(Sources[1:10], "Background"))
  expect_identical(Named$selection,
                   "named sources kept, remainder collapsed to Background (60 -> 11 providerIDs); mass preserved")
  expect_identical(MAXSOURCES, 50L)
})

test_that("an IMT other than PGA and SA(T) is rejected by name (Q14, registered difference D1)", {
  Rates <- data.table(source_id = "A:1", imt = c("PGA", "PGV"), iml = .1, afoe = .01)
  expect_error(buildAEPSTable(Rates, 50, "M", "S", 760, -70, -30), "unsupported IMT 'PGV'")
  expect_error(.resolveIMTPeriod(c("SA(1.0)", "PGV")), "unsupported IMT 'PGV'")
  expect_equal(.resolveIMTPeriod(c("PGA", "SA(0.075)")), c(0, 0.075))
})

test_that("columns of rates named like local values of buildAEPSTable change nothing (A2)", {
  Sources <- sprintf("SRC%02d", seq_len(60L))
  Many <- data.table(source_id = rep(Sources, each = 2L), imt = "PGA", iml = rep(c(.1, .2), 60L),
                     afoe = as.vector(outer(c(.010, .002), seq_len(60L), "/")))
  Extra <- copy(Many)[, `:=`(ModelID = "X", SiteID = "Y", Velocity = 1, ITo = 1, AUX = Sources[1L])]
  for (Named in list(NULL, Sources[1:10])) {
    expect_equal(suppressMessages(buildAEPSTable(Extra, 50, "M", "S", 760, -70, -30, namedSources = Named)),
                 suppressMessages(buildAEPSTable(Many, 50, "M", "S", 760, -70, -30, namedSources = Named)))
  }
  expect_error(buildAEPSTable(Many[, !"afoe"], 50, "M", "S", 760, -70, -30), "rates is missing columns: afoe")
})
