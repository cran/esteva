library(data.table)

test_that("probability grammar rejects unsupported values", {
  expect_identical(esteva:::.normalizeProbability(c("MEAN", ".1", ".5")), c("mean", "0.10", "0.50"))
  expect_error(esteva:::.normalizeProbability(".054"), "unsupported")
  expect_error(esteva:::.normalizeProbability(NA), "invalid")
})

test_that("rock mixture preserves analytic means and caller ownership", {
  Gmm <- data.table(Tn = 0, k = c("0:A", "0:B"), muLn = log(c(.1, .2)), sigmaLn = c(.3, .5), w = c(.4, .6))
  Snapshot <- copy(Gmm)
  Products <- summarizeMixtureSpectrum(Gmm)
  expect_identical(Gmm, Snapshot)
  expect_equal(Products, summarizeMixtureSpectrum(Gmm[.N:1L]))
  expect_equal(Products$report[p == "mean", Sa], sum(Gmm$w * exp(Gmm$muLn + Gmm$sigmaLn^2 / 2)))
  expect_false(is.unsorted(Products$report[p != "mean"][order(p), Sa]))
  expect_identical(nrow(Products$nodes), 1024L)
  expect_identical(sort(unique(summarizeGMMSpectra(Gmm)$model)), c("A", "B", "ensemble"))
})

test_that("UHS uses an explicit weight and retains the rock identity", {
  skip_if_not_installed("newmark")
  Fixture <- makeUHSFixture()
  for (Vs in c(270, 760)) Fixture[[paste0("direct", Vs)]][p == "0.10", p := "0.1"]
  Snapshot <- copy(Fixture)
  for (Vs in c(270, 760)) {
    Product <- buildUHSTable(Fixture$rock, Fixture[[paste0("direct", Vs)]], modelID = "M", siteID = "S", VS30 = Vs,
                             OQWeight = .35)$UHSTable
    expect_true(esteva:::.checkUHSProduct(Product))
    expect_true(.checkUHSReference(Product, Fixture$rock))
    expect_false("0.1" %in% Product$p)
    expect_true("0.10" %in% Product$p)
    expect_setequal(unique(Product$branch), c("design-mixture", "oq-direct", "st20"))
    if (Vs == 760) expect_true(Product[branch == "design-mixture", all(AF == 1 & Sa == SaF)])
  }
  expect_identical(Fixture, Snapshot)
  expect_error(buildUHSTable(Fixture$rock, Fixture$direct270, "M", "S", 270, OQWeight = 2), "weight|Weight")
})

test_that("AEP and MCER retain identities and reject incomplete inputs", {
  skip_if_not_installed("newmark")
  Curves <- suppressMessages(readHazardCurves(file.path(SABP0.fixture, "classical")))
  Snapshot <- copy(Curves)
  Product <- buildAEPTables(Curves, "M", "S", VS30 = 760, TR = TR.gmdp)
  expect_identical(Curves, Snapshot)
  expect_true(esteva:::.checkUHSDirect(Product$UHSTable))
  expect_true(esteva:::.checkUHSRock(Product$UHSRock))
  expect_identical(unique(Product$AEPTable$siteID), "S")
  Fixture <- makeMCERFixture()
  Product <- buildASCETable(UHS = Fixture$uhs, MCE = Fixture$mce, scenario = Fixture$scenario)
  expect_setequal(Product$Spectrum, c("code", "mcer", "design"))
  expect_identical(nrow(Product), 30L)
  Fixture$scenario <- rbind(Fixture$scenario, Fixture$scenario[1L])
  expect_error(buildASCETable(UHS = Fixture$uhs, MCE = Fixture$mce, scenario = Fixture$scenario),
               "invalid scenario identity")
})

test_that("RMw retains native zeros and normalizes each hazard level", {
  Levels <- c(100, 200, 500, 5000)
  Native <- data.table(imt = "PGA", Tn = 0, Mw = rep(1:3, each = 4), R = 10, IT = 50, POE = rep(signif(-expm1(-50 / Levels), 6L), 3), p = c(.1, 0, .2, .3, 0, .4, 0, 0, rep(0, 4)))
  Native[, TR := -IT / log1p(-POE)]
  Snapshot <- copy(Native)
  Product <- buildRMwTable(asDisaggregation(Native), IT = 50, "M", "S", VS30 = 760L, TR = Levels)
  expect_identical(Native, Snapshot)
  expect_equal(Product$p, c(1, 0, 1, 1, 0, 1, 0, 0, rep(0, 4)))
  expect_equal(sort(unique(Product$TR)), Levels)
  expect_error(buildRMwTable(asDisaggregation(Native), IT = 50, "M", "S", VS30 = 760L, TR = c(99, Levels)), "coverage")
})

test_that("source rates are summed as rates and inputs remain intact", {
  Rates <- data.table(source_id = c("A:1", "A:2"), imt = "PGA", iml = .1, afoe = c(.01, .02))
  Snapshot <- copy(Rates)
  Product <- buildAEPSTable(Rates, IT = 50, modelID = "M", siteID = "S", VS30 = 760, lon = -70, lat = -30)$AEPSTable
  expect_identical(Rates, Snapshot)
  expect_equal(Product$AEP, .03)
  expect_equal(Product$POE, 1 - exp(-.03 * 50))
  expect_identical(Product$providerID, "A")
})

test_that("GMPE retains model and ensemble statistics", {
  Grid <- data.table(Mw = 6, Repi = 1, dep = 10, gsim = "G", w = 1, IMT = "PGA", muLn = log(.2), sigmaLn = .4)
  Snapshot <- copy(Grid)
  Product <- buildGMPETable(Grid, "M", "SCC", 760)
  expect_identical(Grid, Snapshot)
  expect_equal(Product[model == "ensemble" & p == "mean", Sa], exp(log(.2) + .4^2/2))
  expect_identical(nrow(Product), 11L)
})

test_that("source index preserves branch variation and minimum distance", {
  Sources <- data.table(sourceID = c("A:1", "A:2"), sourceName = "A", aValue = c(1, 2), bValue = 1, maxMag = c(6, 7))
  Distances <- data.table(sourceID = c("A:1", "A:2"), siteID = "S", hostKind = "zone", Rjb = c(0, 2), Rrup = c(10, 12), distMethod = "fixture")
  Snapshot <- copy(list(Sources, Distances))
  Product <- buildSSMTable(Sources, Distances, "M", "S")
  expect_identical(list(Sources, Distances), Snapshot)
  expect_true(esteva:::.checkSSM(Product))
  expect_equal(Product$Rrup, 10)
  expect_identical(Product$branchVaries, 1L)
  expect_identical(Product$nModelBranches, 2L)
})

test_that("MCE envelope preserves the 760 m/s reference identity", {
  skip_if_not_installed("newmark")
  Gmm <- data.table(Tn = 0, k = "0:G", muLn = log(.2), sigmaLn = .4, w = 1)
  Summary <- summarizeMixtureSpectrum(Gmm)
  # A direct OpenQuake path carries no amplification factor.
  Direct <- list(report = Summary$report[, `:=`(SaF = Sa, AF = NA_real_)],
                 quantiles = Summary$nodes[, .(Tn, u, w, SaF = Sa)])
  Direct$report[, `:=`(Vs30 = 760, Vref = 760, ID = "S1", siteID = "S")]
  Direct$quantiles[, `:=`(Vs30 = 760, Vref = 760, ID = "S1", siteID = "S")]
  Site <- copy(Direct)
  Site$report[, `:=`(ID = "S1.site", AF = 1)]
  Site$quantiles[, ID := "S1.site"]
  Spectra <- rbindlist(list(Direct$report, Site$report))
  Spectra <- Spectra[, COLS.MCE, with = FALSE]
  Quantiles <- rbindlist(list(Direct$quantiles, Site$quantiles))
  setcolorder(Quantiles, COLS_SCENARIO_QUANTILE)
  Scenario <- data.table(ID = "S1", siteID = "S")
  Product <- buildMCETable(Spectra, Quantiles, Scenario, OQWeight = .5)
  expect_true(esteva:::.checkMCE(Product))
  expect_true(esteva:::.checkScenarioGrid(Scenario, Product[ID != "MCE"]))
  expect_setequal(Product$ID, c("S1", "S1.oq", "S1.site", "MCE"))
  expect_true(Product[ID == "MCE", all(AF == 1 & Sa == SaF)])
})
