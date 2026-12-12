# Fixtures for hazard products. The analytic cases cite the relation they check.

TR.gmdp <- c(100, 200, 500, 1000, 2000, 2500, 5000, 10000)

# The two-period, two-component rock mixture of the conformance cases.
makeRockMixture <- function() {
  data.table(Tn = c(0, 0, 1, 1), k = c("0:A", "0:B"), muLn = log(c(.1, .2, .05, .08)),
             sigmaLn = c(.3, .5, .6, .4), w = c(.4, .6, .4, .6))
}

# A native magnitude-distance table (imt, Tn, Mw, R, IT, POE, p, TR) as
# readDisaggregation returns the mean member of a cell, for the cases of
# buildRMwTable that start from native rows.
asDisaggregation <- function(native) {
  native[, .(lon = 0, lat = 0, IMT = imt, Sa = NA_real_, POE, Mw, R, member = "mean", w = NA_real_, p, Tn, IT,
             AEP = -log1p(-POE) / IT, TR)]
}

# The rates by source of the SABP0 fixture cell, as the saep step reads them.
readFixtureRates <- function() {
  DIR <- tempfile("rates-")
  dir.create(DIR)
  on.exit(unlink(DIR, recursive = TRUE), add = TRUE)
  utils::unzip(file.path(SABP0.fixture, "classical", "hazard_curves_by_source.SABP0.caldera.760.zip"),
               exdir = DIR, junkpaths = TRUE)
  fread(list.files(DIR, pattern = "^mean_rates_by_src.*\\.csv$", full.names = TRUE)[1L],
        skip = 1L, header = TRUE, blank.lines.skip = TRUE)
}

# A spectrum whose seven fractiles and mean are those of a lognormal anchored
# on meanSa with dispersion sigmaLn at every period (esteva-spectrum, the
# anchored surrogate and its quantiles).
makeLognormalSpectrum <- function(periods = c(0, 0.2, 1), meanSa = c(0.5, 0.8, 0.2), sigmaLn = 0.4) {
  Quantiles <- rbindlist(Map(function(period, mean, sigma) {
    data.table(Tn = period, p = sprintf("%.2f", PTARGET), Sa = mean * exp(sigma * qnorm(PTARGET) - sigma^2 / 2))
  }, periods, meanSa, rep_len(sigmaLn, length(periods))))
  rbindlist(list(Quantiles, data.table(Tn = periods, p = "mean", Sa = meanSa)))
}
