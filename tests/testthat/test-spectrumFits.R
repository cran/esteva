library(data.table)

test_that("evaluateUniformHazard interpolates each curve linearly in log TR and log Sa", {
  # newmark, "Uniform hazard spectra from seismic hazard curves",
  # eq-hazard-sample-interpolation: between (100, 0.1) and (1000, 0.4) the
  # ordinate at the geometric mean return period is the geometric mean 0.2.
  Curve <- data.table(Tn = 0, p = "mean", TR = c(100, 1000), Sa = c(0.1, 0.4))
  Before <- copy(Curve)
  OUT <- evaluateUniformHazard(Curve, TR = c(100, sqrt(100 * 1000), 1000), by = c("Tn", "p"))
  expect_identical(names(OUT), c("Tn", "p", "TR", "Sa"))
  expect_equal(OUT$Sa, c(0.1, 0.2, 0.4), tolerance = 1e-14)
  expect_identical(Curve, Before)
  expect_null(key(OUT))
  # A requested TR inside the margin max(0.5, 1e-4 max|TR|) takes the end ordinate.
  expect_equal(evaluateUniformHazard(Curve, TR = 1000.1, by = c("Tn", "p"))$Sa, 0.4, tolerance = 1e-14)
  expect_error(evaluateUniformHazard(Curve, TR = 2000, by = c("Tn", "p")), "exceeds imported curve range")
  expect_error(evaluateUniformHazard(Curve, TR = -1, by = "Tn"), "finite positive")
  expect_error(evaluateUniformHazard(Curve, TR = 100, by = c("Tn", "TR")), "by must name")
  expect_error(evaluateUniformHazard(Curve[1L], TR = 100, by = c("Tn", "p")), "at least two")
})

test_that("fitLognormalSpectrum anchors the surrogate on the mean and reports its residual", {
  Spectrum <- makeLognormalSpectrum(sigmaLn = 0.4)
  Before <- copy(Spectrum)
  Fit <- fitLognormalSpectrum(Spectrum)
  expect_identical(Spectrum, Before)
  expect_identical(names(Fit), c("Tn", "Sa", "muLn", "sigmaLn", "fitResidual"))
  expect_equal(Fit$Tn, c(0, 0.2, 1))
  expect_equal(Fit$Sa, c(0.5, 0.8, 0.2))
  # Validated case of the reference products: an exact lognormal gives back sigmaLn 0.4.
  expect_equal(Fit$sigmaLn, rep(0.4, 3L), tolerance = 1e-6)
  # esteva-spectrum: mu = ln(mean) - sigma^2 / 2 and the residual is the
  # largest |q_fit / q - 1| over the seven fractiles.
  expect_equal(exp(Fit$muLn + Fit$sigmaLn^2 / 2), Fit$Sa, tolerance = 1e-12)
  Residual <- Fit[Spectrum[p != "mean"], on = "Tn"][, max(abs(exp(muLn + sigmaLn * qnorm(as.numeric(p))) / i.Sa - 1)), by = Tn]
  expect_equal(Fit$fitResidual, Residual$V1)
  expect_equal(fitLognormalSpectrum(Spectrum[rev(seq_len(nrow(Spectrum)))]), Fit)
})

test_that("the probability grammar has one owner (AB6) and accepts the mean in any case", {
  Labels <- c("MEAN", ".1", ".5", "0.05", "0.95", 0.16, "0.84")
  # canonicalProbability(Labels) of the reference products.
  Expected <- c("mean", "0.10", "0.50", "0.05", "0.95", "0.16", "0.84")
  expect_identical(.normalizeProbability(Labels), Expected)
  expect_identical(esteva:::.normalizeProbability(Labels), Expected)
  expect_identical(PLABELS, c("0.05", "0.10", "0.16", "0.50", "0.84", "0.90", "0.95", "mean"))
  expect_error(.normalizeProbability(".054"), "p contains an unsupported probability level")
  expect_error(.normalizeProbability(NA), "p contains an invalid probability label")
  # Registered difference D4: the lognormal fit reads the same grammar, so a
  # mean written "MEAN" is the mean (the reference products rejected it in the fit).
  Spectrum <- makeLognormalSpectrum()
  Spectrum[p == "mean", p := "MEAN"]
  expect_equal(fitLognormalSpectrum(Spectrum), fitLognormalSpectrum(makeLognormalSpectrum()))
  Spectrum[p == "0.05" & Tn == 0, p := "0.054"]
  expect_error(fitLognormalSpectrum(Spectrum), "spectrum p contains an unsupported probability level")
})

test_that("fitAmplificationFactor couples two mean-anchored lognormals comonotonically", {
  Rock <- makeLognormalSpectrum(periods = c(0, 1), meanSa = c(0.2, 0.1), sigmaLn = 0.5)
  Site <- makeLognormalSpectrum(periods = c(0, 1), meanSa = c(0.3, 0.12), sigmaLn = 0.6)
  Spectrum <- Rock[Site[, .(Tn, p, SaF = Sa)], on = c("Tn", "p")]
  Before <- copy(Spectrum)
  AF <- fitAmplificationFactor(Spectrum)
  expect_identical(Spectrum, Before)
  expect_identical(names(AF), c("Tn", "p", "AF", "muLn", "sigmaLn"))
  expect_equal(AF[, .(Tn, p)], setorder(copy(Spectrum[, .(Tn, p)]), Tn, p))
  # ln F has location mu_s - mu_r and dispersion |sigma_s - sigma_r|, with
  # mu = ln(mean) - sigma^2 / 2 for each anchored surrogate.
  MuF <- (log(c(0.3, 0.12)) - 0.6^2 / 2) - (log(c(0.2, 0.1)) - 0.5^2 / 2)
  expect_equal(AF[p == "mean", sigmaLn], c(0.1, 0.1), tolerance = 1e-6)
  expect_equal(AF[p == "mean", muLn], MuF, tolerance = 1e-6)
  expect_equal(AF[p == "mean", AF], exp(MuF + 0.1^2 / 2), tolerance = 1e-6)
  expect_equal(AF[p == "0.84", AF], exp(MuF + 0.1 * qnorm(0.84)), tolerance = 1e-6)
  # Equal rock and surface spectra give the factor one exactly.
  Same <- Rock[, .(Tn, p, Sa, SaF = Sa)]
  expect_identical(fitAmplificationFactor(Same)$AF, rep(1, nrow(Same)))
  Wide <- Rock[makeLognormalSpectrum(periods = c(0, 1), meanSa = c(0.3, 0.12), sigmaLn = 2.6)[, .(Tn, p, SaF = Sa)],
               on = c("Tn", "p")]
  expect_error(fitAmplificationFactor(Wide), "dispersion gap exceeds the coherent-family bound")
})

test_that("a column of curves named like a local value of evaluateUniformHazard changes nothing (A2)", {
  Curve <- data.table(Tn = 0, p = "mean", TR = c(100, 1000), Sa = c(0.1, 0.4))
  Expected <- evaluateUniformHazard(Curve, TR = sqrt(100 * 1000), by = c("Tn", "p"))
  Named <- copy(Curve)[, Target := 500]
  expect_equal(evaluateUniformHazard(Named, TR = sqrt(100 * 1000), by = c("Tn", "p")), Expected)
  expect_equal(evaluateUniformHazard(Named, TR = sqrt(100 * 1000), by = c("Tn", "p", "Target"))[, !"Target"],
               Expected)
})

test_that("fitAmplificationFactor reads the labels once with the spectrum grammar (A1)", {
  Rock <- makeLognormalSpectrum(periods = c(0, 1), meanSa = c(0.2, 0.1), sigmaLn = 0.5)
  Site <- makeLognormalSpectrum(periods = c(0, 1), meanSa = c(0.3, 0.12), sigmaLn = 0.6)
  Spectrum <- Rock[Site[, .(Tn, p, SaF = Sa)], on = c("Tn", "p")]
  Expected <- fitAmplificationFactor(Spectrum)
  Spectrum[p == "mean", p := "MEAN"]
  Spectrum[p == "0.10", p := "0.1"]
  expect_equal(fitAmplificationFactor(Spectrum), Expected)
  Spectrum[p == "0.05" & Tn == 0, p := "0.054"]
  expect_error(fitAmplificationFactor(Spectrum), "spectrum p contains an unsupported probability level")
})
