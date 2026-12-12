library(data.table)

# Analytic cases retained from the owner-validated tests of the reference products.
.buildLognormalSpectrum <- function(periods = c(0, 0.2, 1), meanSa = c(0.5, 0.8, 0.2), sigmaLn = 0.4) {
  probability <- c(0.05, 0.10, 0.16, 0.50, 0.84, 0.90, 0.95)
  Quantiles <- data.table::rbindlist(Map(function(period, meanSa) {
    data.table::data.table(Tn = period, p = sprintf("%.2f", probability),
                           Sa = meanSa * exp(sigmaLn * stats::qnorm(probability) - sigmaLn^2 / 2))
  }, periods, meanSa))
  data.table::rbindlist(list(Quantiles, data.table::data.table(Tn = periods, p = "mean", Sa = meanSa)))
}

test_that("fitLognormalSpectrum recovers equal period-wise dispersions", {
  UHS <- .buildLognormalSpectrum(sigmaLn = 0.4)
  Before <- data.table::copy(UHS)
  OUT <- fitLognormalSpectrum(spectrum = UHS)
  expect_identical(names(OUT), c("Tn", "Sa", "muLn", "sigmaLn", "fitResidual"))
  expect_identical(UHS, Before)
  expect_equal(OUT$Sa, c(0.5, 0.8, 0.2))
  expect_equal(OUT$sigmaLn, rep(0.4, 3L), tolerance = 1e-6)
  expect_equal(exp(OUT$muLn + OUT$sigmaLn^2 / 2), OUT$Sa, tolerance = 1e-12)
  expect_false("p" %in% names(OUT))
})

test_that("fitLognormalSpectrum retains period-specific dispersion", {
  Sigmas <- c(0.2, 0.4, 1.2)
  UHS <- data.table::rbindlist(lapply(seq_along(Sigmas), function(i) {
    .buildLognormalSpectrum(periods = c(0, 0.2, 1)[[i]], meanSa = c(0.5, 0.8, 0.2)[[i]], sigmaLn = Sigmas[[i]])
  }))
  OUT <- fitLognormalSpectrum(spectrum = UHS)
  expect_equal(OUT$sigmaLn, Sigmas, tolerance = 1e-6)
  expect_equal(exp(OUT$muLn + OUT$sigmaLn^2 / 2), OUT$Sa, tolerance = 1e-12)
})

test_that("fitLognormalSpectrum is invariant to input order", {
  UHS <- .buildLognormalSpectrum(sigmaLn = 0.35)
  expect_equal(fitLognormalSpectrum(spectrum = UHS), fitLognormalSpectrum(spectrum = UHS[rev(seq_len(nrow(UHS)))]))
})

test_that("fitLognormalSpectrum admits a degenerate distribution", {
  OUT <- fitLognormalSpectrum(spectrum = .buildLognormalSpectrum(sigmaLn = 0))
  expect_equal(OUT$sigmaLn, rep(0, 3L))
  expect_equal(OUT$muLn, log(OUT$Sa))
})

test_that("fitLognormalSpectrum canonicalizes equivalent probability text only", {
  UHS <- .buildLognormalSpectrum()
  UHS[p == "0.50", p := "0.5"]
  expect_equal(fitLognormalSpectrum(spectrum = UHS)$sigmaLn, rep(0.4, 3L), tolerance = 1e-6)
  Invalid <- data.table::copy(UHS)
  Invalid[p == "0.05" & Tn == 0, p := "0.054"]
  expect_error(fitLognormalSpectrum(spectrum = Invalid), "unsupported probability level", fixed = TRUE)
  Invalid <- data.table::copy(UHS)
  Invalid[p == "0.05" & Tn == 0, p := "0.050000009"]
  expect_error(fitLognormalSpectrum(spectrum = Invalid), "unsupported probability level", fixed = TRUE)
})

test_that("fitLognormalSpectrum rejects malformed spectra", {
  UHS <- .buildLognormalSpectrum()
  expect_error(fitLognormalSpectrum(spectrum = UHS[, .(Tn, p)]), "missing columns", fixed = TRUE)
  expect_error(fitLognormalSpectrum(spectrum = UHS[-1L]), "every Tn must contain", fixed = TRUE)
  expect_error(fitLognormalSpectrum(spectrum = UHS[Tn != 0]), "include PGA", fixed = TRUE)
  expect_error(fitLognormalSpectrum(spectrum = data.table::rbindlist(list(UHS, UHS[1L]))), "duplicate", fixed = TRUE)
  Invalid <- data.table::copy(UHS)
  Invalid[p == "0.95" & Tn == 0, Sa := 1e-6]
  expect_error(fitLognormalSpectrum(spectrum = Invalid), "quantiles decrease", fixed = TRUE)
  Invalid <- data.table::copy(UHS)
  Invalid[1L, Sa := 0]
  expect_error(fitLognormalSpectrum(spectrum = Invalid), "strictly positive", fixed = TRUE)
})
