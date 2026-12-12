library(data.table)

test_that("buildASCETable accepts the reference inputs without modifying them", {
  Fixtures <- list(
    synthetic = makeMCERFixture(),
    extdata = readRDS(system.file("extdata", "products.rds", package = "esteva"))$mcer,
    M2V4D = designM2V4D()
  )
  for (Name in names(Fixtures)) {
    x <- Fixtures[[Name]]
    Before <- copy(x)
    ASCETable <- buildASCETable(UHS = x$uhs, MCE = x$mce, scenario = x$scenario)
    expect_true(all(is.finite(ASCETable$SaF) & ASCETable$SaF > 0))
    expect_identical(dropSelfRef(x), dropSelfRef(Before))
    expect_identical(key(ASCETable), NULL)
    expect_identical(indices(ASCETable), NULL)
  }
})

test_that("the maximum-direction factor is 1.2 up to 0.2 s, 1.25 at 1 s and 1.3 from 10 s, linear in between", {
  # ASCE/SEI 7-22 Section 21.2.
  expect_equal(.interpolateMaximumDirectionFactor(c(0, 0.1, 0.2, 0.6, 1, 5.5, 10, 12)),
               c(1.2, 1.2, 1.2, 1.2 + (1.25 - 1.2) * ((0.6 - 0.2) / (1 - 0.2)), 1.25,
                 1.25 + (1.3 - 1.25) * ((5.5 - 1) / (10 - 1)), 1.3, 1.3))
})

test_that("a synthetic cell governed by its risk-targeted ordinate receives the factor of its period", {
  x <- makeMCERFixture()
  ASCETable <- buildASCETable(UHS = x$uhs, MCE = x$mce, scenario = x$scenario)
  Curve <- x$uhs[branch == "design-mixture" & p == "mean" & modelID == "MLOW" & Tn == 1][order(TR)]
  RTGM <- solveRiskTargetedOrdinate(Curve$SaF, 1 / Curve$TR, ASCE$TR, ASCE$collapseProbability, ASCE$beta,
                                    ASCE$targetProbability, ASCE$timeHorizon)$RTGM
  expect_equal(ASCETable[Spectrum == "mcer" & ID == "MLOW" & Tn == 1]$SaF, 1.25 * RTGM)
})

test_that("the MCER is the lesser of the scaled risk-targeted ordinate and the limited scaled p84 scenario envelope", {
  x <- designM2V4D()
  ASCETable <- buildASCETable(UHS = x$uhs, MCE = x$mce, scenario = x$scenario)
  Curves <- x$uhs[branch == "design-mixture" & p == "mean"]
  Probabilistic <- Curves[order(TR), .(SaP = solveRiskTargetedOrdinate(SaF, 1 / TR, ASCE$TR, ASCE$collapseProbability,
                                                                       ASCE$beta, ASCE$targetProbability,
                                                                       ASCE$timeHorizon)$RTGM),
                          by = .(ID = modelID, siteID, Vs30, Tn)]
  Scenarios <- x$mce[p == "0.84" & !grepl("[.]", ID) & ID != "MCE", .(SaScenario = max(SaF)), by = .(siteID, Vs30, Tn)]
  Expected <- Scenarios[Probabilistic, on = .(siteID, Vs30, Tn)]
  Expected[, SaLower := .interpolateDeterministicLimit(Tn, .classifyDesignSite(Vs30))]
  Expected[, Factor := .interpolateMaximumDirectionFactor(Tn)]
  Expected[, SaM := pmin(Factor * SaP, pmax(Factor * SaScenario, SaLower))]
  MCER <- ASCETable[Spectrum == "mcer"][Expected, on = .(ID, siteID, Vs30, Tn)]
  expect_equal(MCER$SaF, MCER$SaM)
  Design <- ASCETable[Spectrum == "design"]
  expect_equal(Design$SaF, (2 / 3) * ASCETable[Spectrum == "mcer"]$SaF)
})

test_that("buildASCETable reads only the columns of its contract", {
  x <- makeMCERFixture()
  Expected <- buildASCETable(UHS = x$uhs, MCE = x$mce, scenario = x$scenario)
  UHS <- copy(x$uhs)[, `:=`(SaP = -1, siteClass = "Z", SaLower = -1, Result = "x")]
  Scenario <- copy(x$scenario)[, `:=`(Vs30 = 1, Tn = -1)]
  expect_equal(buildASCETable(UHS = UHS, MCE = x$mce, scenario = Scenario), Expected)
  expect_equal(buildASCETable(UHS = as.data.frame(x$uhs), MCE = as.data.frame(x$mce),
                              scenario = as.data.frame(x$scenario)), Expected)
})

test_that("H5-D1: the deterministic rows accept the rock reference within VREFTOL", {
  x <- makeMCERFixture()
  Expected <- buildASCETable(UHS = x$uhs, MCE = x$mce, scenario = x$scenario)
  MCE <- copy(x$mce)[, Vref := Vref + 5e-13]
  expect_equal(buildASCETable(UHS = x$uhs, MCE = MCE, scenario = x$scenario), Expected)
  MCE <- copy(x$mce)[, Vref := Vref + 1e-9]
  expect_error(buildASCETable(UHS = x$uhs, MCE = MCE, scenario = x$scenario), "invalid lineage")
})

test_that("H5-D4: an ordinate that does not converge stops with the name of its owner", {
  x <- makeMCERFixture()
  local_mocked_bindings(solveRiskTargetedOrdinate = function(...) {
    data.table(RTGM = 1, UHGM = 1, riskCoefficient = 1, collapseRate = 1, iterations = 20L, converged = FALSE)
  })
  # The reference products: "solveRTGM did not converge for modelID=...".
  expect_error(buildASCETable(UHS = x$uhs, MCE = x$mce, scenario = x$scenario),
               "^solveRiskTargetedOrdinate did not converge for modelID=[^,]+, siteID=[^,]+, Vs30=[^,]+, Tn=")
})

test_that("buildASCETable stops on an invalid or incomplete UHSTable, MCETable or scenario table", {
  x <- makeMCERFixture()
  expect_error(buildASCETable(UHS = x$uhs[, !"branch"], MCE = x$mce, scenario = x$scenario), "UHSTable is missing columns: branch")
  expect_error(buildASCETable(UHS = x$uhs[branch != "design-mixture"], MCE = x$mce, scenario = x$scenario),
               "no design-mixture mean hazard spectra")
  expect_error(buildASCETable(UHS = x$uhs[TR != 100], MCE = x$mce, scenario = x$scenario),
               "complete monotone mean curves")
  expect_error(buildASCETable(UHS = x$uhs, MCE = x$mce[, !"AF"], scenario = x$scenario), "MCETable has an invalid schema")
  expect_error(buildASCETable(UHS = x$uhs, MCE = x$mce, scenario = rbind(x$scenario, x$scenario[1L])),
               "invalid scenario identity")
  expect_error(buildASCETable(UHS = x$uhs, MCE = x$mce[!(ID == x$scenario$ID[[1L]] & Tn == 1)], scenario = x$scenario),
               "coverage is incomplete")
})
