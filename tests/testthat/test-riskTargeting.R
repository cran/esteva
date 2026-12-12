library(data.table)

test_that("ASCE carries the risk-targeting values of the reference products and the design fraction", {
  Risk <- c("TR", "collapseProbability", "beta", "targetProbability", "timeHorizon", "minPoints")
  expect_named(ASCE, c(Risk, "designFraction"))
  # The constants of the reference products: ASCE_RTGM_RETURN_PERIOD, ASCE_COLLAPSE_PROBABILITY, ASCE_COLLAPSE_BETA,
  # ASCE_TARGET_COLLAPSE_PROBABILITY, ASCE_TARGET_TIME_YEARS, ASCE_MIN_HAZARD_POINTS.
  expect_equal(tableColumns(ASCE[Risk]), referenceColumns("ASCE"))
  # H5-A7: the two thirds of Sections 21.3 and 21.4, one owner.
  expect_equal(ASCE$designFraction, 2 / 3)
})

test_that("estimateCollapseRate decreases as the design ordinate increases", {
  Curve <- powerLawCurve()
  Rates <- vapply(c(0.05, 0.2, 1), function(x) estimateCollapseRate(Curve$Sa, Curve$AEP, ordinate = x,
                                                                  collapseProbability = 0.10, beta = 0.60), 0)
  expect_true(all(is.finite(Rates) & Rates > 0))
  expect_true(all(diff(Rates) < 0))
  expect_error(estimateCollapseRate(rev(Curve$Sa), Curve$AEP, 0.2, 0.10, 0.60), "Sa increasing")
  expect_error(estimateCollapseRate(Curve$Sa, Curve$AEP, 0.2, 1, 0.60), "strictly between 0 and 1")
})

test_that("solveRiskTargetedOrdinate rejects malformed curves and settings with their names", {
  Curve <- powerLawCurve()
  solve <- function(Sa, AEP, TR = 2474.915822, timeHorizon = 50) {
    solveRiskTargetedOrdinate(Sa, AEP, TR = TR, collapseProbability = 0.10, beta = 0.60,
                              targetProbability = 0.01, timeHorizon = timeHorizon)
  }
  # The messages of .solveRTGM in the reference products for the curve.
  expect_error(solve(Curve$Sa, Curve$AEP[-1L]), "equal length")
  expect_error(solve(Curve$Sa[1L], Curve$AEP[1L]), "equal length")
  expect_error(solve(replace(Curve$Sa, 1L, 0), Curve$AEP), "strictly positive")
  expect_error(solve(Curve$Sa, replace(Curve$AEP, 1L, NA_real_)), "strictly positive")
  expect_error(solve(c(Curve$Sa[[1L]], Curve$Sa), c(Curve$AEP[[1L]], Curve$AEP)), "unique")
  expect_error(solve(Curve$Sa, rev(Curve$AEP)), "must not increase")
  # H5-D2: the settings message names only the arguments of the function.
  expect_error(solve(Curve$Sa, Curve$AEP, TR = -1), "^TR, targetProbability \\(below 1\\) and timeHorizon")
  expect_error(solve(Curve$Sa, Curve$AEP, timeHorizon = c(50, 50)), "single finite positive numbers")
})
