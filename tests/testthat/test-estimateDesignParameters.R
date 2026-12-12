# Ported from newmark lib/tests/testthat/test-getDesignParameters.R
# (SHA-256 43c201a4f0b31bfa...).

# The parameters of a spectrum after the pair cleaning, as the design step
# composes them.
cleanedParameters <- function(Tn, Sa, Vs30 = NA_real_) {
  Spectrum <- .cleanDesignSpectrum(Tn = Tn, Sa = Sa)
  estimateDesignParameters(Tn = Spectrum$Tn, Sa = Spectrum$Sa, VS30 = Vs30)
}

test_that("the design parameters apply the Sec. 21.4 definitions", {
  # Piecewise linear, so the maximum ordinate over [0.2, 5] is the knot at 0.2 s.
  OUT <- cleanedParameters(Tn = c(0, 0.2, 0.5, 1, 2, 5), Sa = c(0.4, 1.0, 0.9, 0.6, 0.3, 0.1), Vs30 = 760)
  expect_named(OUT, c("SDS", "SD1", "SMS", "SM1"))
  expect_equal(OUT$SMS, 0.9 * 1.0)
  expect_equal(OUT$SMS, 1.5 * OUT$SDS)
  expect_equal(OUT$SM1, 1.5 * OUT$SD1)
})

test_that("SD1 is floored at the ordinate at 1 s", {
  # 0.9 of the interior maximum 0.6125 of T * Sa over [1, 2] is 0.551, below Sa(1 s).
  OUT <- cleanedParameters(Tn = c(0, 0.5, 1, 2, 5), Sa = c(0.5, 0.8, 0.6, 0.15, 0.02), Vs30 = 760)
  expect_equal(OUT$SM1, 0.6)
})

test_that("vs30 selects the SD1 window at the 442 m/s boundary", {
  # T * Sa peaks beyond 2 s, so the wide window sees more than the narrow one.
  Tn <- c(0, 0.2, 1, 2, 4, 5)
  Sa <- c(0.2, 0.5, 0.30, 0.28, 0.26, 0.10)
  Narrow <- cleanedParameters(Tn = Tn, Sa = Sa, Vs30 = 760)
  Wide <- cleanedParameters(Tn = Tn, Sa = Sa, Vs30 = 300)
  expect_gt(Wide$SM1, Narrow$SM1)
  expect_equal(cleanedParameters(Tn = Tn, Sa = Sa)$SM1, Wide$SM1)
  expect_equal(cleanedParameters(Tn = Tn, Sa = Sa, Vs30 = 442)$SM1, Wide$SM1)
})

test_that("the parameters scale with the spectrum", {
  Tn <- c(0, 0.2, 0.5, 1, 2, 5)
  Sa <- c(0.4, 1.0, 0.9, 0.6, 0.3, 0.1)
  OUT <- cleanedParameters(Tn = Tn, Sa = Sa, Vs30 = 760)
  AUX <- cleanedParameters(Tn = Tn, Sa = (2 / 3) * Sa, Vs30 = 760)
  expect_equal(AUX$SMS, (2 / 3) * OUT$SMS)
  expect_equal(AUX$SM1, (2 / 3) * OUT$SM1)
})

test_that("the cleaned design parameters are order- and duplicate-tolerant", {
  Tn <- c(0, 0.2, 0.5, 1, 2, 5)
  Sa <- c(0.4, 1.0, 0.9, 0.6, 0.3, 0.1)
  IDX <- rev(seq_along(Tn))
  expect_equal(cleanedParameters(Tn[IDX], Sa[IDX]), cleanedParameters(Tn, Sa))
  # A duplicated period collapses to its maximum ordinate.
  expect_equal(cleanedParameters(c(Tn, 0.2), c(Sa, 0.3)), cleanedParameters(Tn, Sa))
})

test_that("the cleaned design parameters reject unusable input", {
  expect_error(cleanedParameters(numeric(0), numeric(0)), "cleaning")
  expect_error(cleanedParameters(1, 0.5), "cleaning")
  expect_error(cleanedParameters(c(1, 2), c(NA_real_, NA_real_)), "cleaning")
})
