library(data.table)

test_that("estimateDesignParameters reproduces the Section 21.4 parameters of the reference products", {
  # .estimateDesignParameters(Tn, Sa, Vs30) of the reference products on every spectrum of
  # designSpectra() at every velocity of designVelocities(), one row each.
  OUT <- rbindlist(lapply(designSpectra(), function(x) {
    rbindlist(lapply(designVelocities(), function(Vs30) estimateDesignParameters(x$Tn, x$Sa, Vs30)))
  }))
  expect_equal(tableColumns(OUT), referenceColumns("estimateDesignParameters"))
  expect_named(OUT, c("SDS", "SD1", "SMS", "SM1"))
  x <- designSpectra()$window
  # T* reads the lower bound of site class C: 442 m/s keeps the wide window.
  expect_equal(estimateDesignParameters(x$Tn, x$Sa, 442), estimateDesignParameters(x$Tn, x$Sa, NA_real_))
  expect_true(estimateDesignParameters(x$Tn, x$Sa, 442)$SM1 > estimateDesignParameters(x$Tn, x$Sa, 442 + 1e-9)$SM1)
  expect_error(estimateDesignParameters(c(0, 1, 1), c(0.2, 0.3, 0.4), 760), "distinct non-negative periods")
  expect_error(estimateDesignParameters(x$Tn, x$Sa, c(760, 270)), "one positive velocity or NA")
})

test_that("the cleaned spectrum and the parameters reproduce the parameters of the reference products for messy spectra", {
  x <- designSpectra()$knot
  Messy <- list(
    reversed = list(Tn = rev(x$Tn), Sa = rev(x$Sa)),
    duplicated = list(Tn = c(x$Tn, 0.2), Sa = c(x$Sa, 0.3)),
    nonFinite = list(Tn = c(x$Tn, NA, 7), Sa = c(x$Sa, 0.5, Inf)),
    asText = list(Tn = as.character(x$Tn), Sa = x$Sa)
  )
  # The parameters the reference products derived from these spectra with vs30 760, NULL
  # and Inf, the last two an unknown velocity.
  OUT <- rbindlist(lapply(Messy, function(m) {
    Spectrum <- .cleanDesignSpectrum(m$Tn, m$Sa)
    rbindlist(lapply(c(760, NA_real_, NA_real_), function(Vs30) estimateDesignParameters(Spectrum$Tn, Spectrum$Sa, Vs30)))
  }))
  expect_equal(tableColumns(OUT), referenceColumns("estimateDesignParameters.messy"))
  expect_equal(.cleanDesignSpectrum(c(1, 0.2, 0.2), c(0.5, 0.3, 0.4)), data.table(Tn = c(0.2, 1), Sa = c(0.4, 0.5)))
  # H5-D4: the messages of the owner, without the prefix that the reference
  # products gave them.
  expect_error(.cleanDesignSpectrum(numeric(0), numeric(0)), "^no valid \\(Tn, Sa\\) pair after cleaning$")
  expect_error(.cleanDesignSpectrum(1, 0.5), "^need >= 2 \\(Tn, Sa\\) pairs after cleaning$")
})

test_that(".classifyDesignSite reproduces the design site classes of the reference products", {
  Vs30 <- c(100, 152, 152 + 1e-9, 180, 213, 213.5, 270, 305, 360, 442, 442 + 1e-9, 560, 640, 760, 914, 914.4,
            1250, 1524, 1524.5, 3000, Inf, NA)
  # .siteClass(Vs30) of the reference products.
  expect_identical(tableDigest(.classifyDesignSite(Vs30)), "28261068de8a15569adce9ffa2505d3d9cd8d3028afeb82e22e517f9e6d22df9")
  expect_identical(.classifyDesignSite(c(442, 442 + 1e-9)), c("CD", "C"))
  expect_identical(.classifyDesignSite(270L), "D")
})

test_that(".interpolateDeterministicLimit reproduces the Table 21.2-1 limits of the reference products", {
  Classes <- c("A", "B", "BC", "C", "CD", "D", "DE", "E")
  Grid <- CJ(siteClass = Classes, Tn = c(0, 0.01, 0.0125, 0.2, 0.3, 0.75, 1, 1.25, 2, 4.5, 5, 7.5, 10), sorted = FALSE)
  # .deterministicLowerLimit(Tn, siteClass) of the reference products.
  expect_equal(tableColumns(.interpolateDeterministicLimit(Grid$Tn, Grid$siteClass)),
               referenceColumns(".interpolateDeterministicLimit"))
  expect_error(.interpolateDeterministicLimit(11, "C"), "Tn in \\[0,10\\] and Site Class A-E")
  expect_error(.interpolateDeterministicLimit(1, "F"), "Site Class A-E")
})
