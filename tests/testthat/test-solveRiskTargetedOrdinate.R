# Ported from newmark lib/tests/testthat/test-solveRTGM.R (SHA-256
# 38a764c9ef32f7d2...). The fixture fixtures/rtgm_reference.rds is that
# test's rtgm_reference.rds, byte-identical (SHA-256 92ca832f6e109337...):
# 60 NEHRP-2020 geomean hazard curves shipped with the USGS Risk-Targeted
# Ground Motion Calculator (Makdisi 2024, doi:10.5066/P9A2F2B8), six sites,
# site classes BC and D, PGA to SA10P0, with the values rtgmpy produced at
# its ASCE 7 defaults. Both implementations follow the same iteration path,
# so the ported test bounds the relative difference by 1e-9. Since H5 the
# cases call solveRiskTargetedOrdinate with the values of ASCE, the values
# the retired .solveRTGM carried in its signature.
solveASCE <- function(Sa, AEP) {
  solveRiskTargetedOrdinate(Sa = Sa, AEP = AEP, TR = ASCE$TR, collapseProbability = ASCE$collapseProbability,
                            beta = ASCE$beta, targetProbability = ASCE$targetProbability,
                            timeHorizon = ASCE$timeHorizon)
}

test_that("solveRiskTargetedOrdinate reproduces the USGS reference calculator", {
  Fixture <- readRDS(test_path("fixtures", "rtgm_reference.rds"))
  expect_gt(length(Fixture), 0L)
  OUT <- do.call(rbind, lapply(Fixture, function(x) {
    AUX <- solveASCE(Sa = x$iml, AEP = x$afe)
    c(rtgm = abs(AUX$RTGM - x$rtgm) / x$rtgm, uhgm = abs(AUX$UHGM - x$uhgm) / x$uhgm,
      iterations = AUX$iterations, converged = AUX$converged)
  }))
  expect_true(all(is.finite(OUT[, "rtgm"])))
  expect_true(all(OUT[, "converged"] == 1))
  expect_lt(max(OUT[, "rtgm"]), 1e-9)
  expect_lt(max(OUT[, "uhgm"]), 1e-9)
  expect_lte(max(OUT[, "iterations"]), 20)
})

test_that("solveRiskTargetedOrdinate returns the risk coefficient and a converged rate", {
  sa <- exp(seq(log(0.005), log(3), length.out = 20))
  aep <- 0.002 * (sa / 0.1)^-2.5
  OUT <- solveASCE(Sa = sa, AEP = aep)
  expect_named(OUT, c("RTGM", "UHGM", "riskCoefficient", "collapseRate", "iterations", "converged"))
  expect_true(OUT$converged)
  expect_equal(OUT$riskCoefficient, OUT$RTGM / OUT$UHGM)
  # The achieved rate sits within the requested relative tolerance of 1 percent in 50 years.
  expect_lt(abs(OUT$collapseRate / (-log1p(-0.01) / 50) - 1), 0.01)
})

test_that("solveRiskTargetedOrdinate is invariant to input row order", {
  sa <- exp(seq(log(0.005), log(3), length.out = 20))
  aep <- 0.002 * (sa / 0.1)^-2.5
  IDX <- rev(seq_along(sa))
  expect_equal(solveASCE(sa[IDX], aep[IDX]), solveASCE(sa, aep))
})

test_that("solveRiskTargetedOrdinate rejects malformed hazard curves", {
  sa <- exp(seq(log(0.005), log(3), length.out = 20))
  aep <- 0.002 * (sa / 0.1)^-2.5
  expect_error(solveASCE(sa, aep[-1L]), "equal length")
  expect_error(solveASCE(sa[1L], aep[1L]), "equal length")
  expect_error(solveASCE(replace(sa, 1L, 0), aep), "strictly positive")
  expect_error(solveASCE(sa, replace(aep, 1L, NA_real_)), "strictly positive")
  expect_error(solveASCE(c(sa[[1L]], sa), c(aep[[1L]], aep)), "unique")
  expect_error(solveASCE(sa, rev(aep)), "must not increase")
})
