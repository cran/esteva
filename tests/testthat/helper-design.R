# Fixtures of the design family (F5). The cited values of the H5 conformance
# cases are the results of the function of the reference products named
# beside each one, computed by the reference products in their own process:
# their columns in fixtures/reference-columns.rds, or the tableDigest() of a
# result that holds no double.

# fixtures/design-M2V4D: the AR-M2V4D UHSTable rows of Vs30 270 and 760 m/s,
# the MCETable rows of p = 0.84 at those velocities and the ScenarioTable,
# copied without change from the frozen oracle (provenance.json).
designM2V4D <- function() {
  Files <- c(uhs = "uhs.rds", mce = "mce.rds", scenario = "scenario.rds")
  lapply(Files, function(FILE) readRDS(test_path("fixtures", "design-M2V4D", FILE)))
}

# A power-law hazard curve, 0.002 (a / 0.1)^-2.5 at 20 logarithmically spaced
# amplitudes between 0.005 and 3 g (test-solveRiskTargetedOrdinate.R).
powerLawCurve <- function() {
  Sa <- exp(seq(log(0.005), log(3), length.out = 20))
  list(Sa = Sa, AEP = 0.002 * (Sa / 0.1)^-2.5)
}

# MCER spectra of test-estimateDesignParameters.R and one with a duplicated and a
# non-finite pair, with the velocities each case reads.
designSpectra <- function() {
  list(
    knot = list(Tn = c(0, 0.2, 0.5, 1, 2, 5), Sa = c(0.4, 1.0, 0.9, 0.6, 0.3, 0.1)),
    floor = list(Tn = c(0, 0.5, 1, 2, 5), Sa = c(0.5, 0.8, 0.6, 0.15, 0.02)),
    window = list(Tn = c(0, 0.2, 1, 2, 4, 5), Sa = c(0.2, 0.5, 0.30, 0.28, 0.26, 0.10)),
    short = list(Tn = c(0, 0.1, 0.2, 0.5), Sa = c(0.3, 0.6, 0.7, 0.4))
  )
}
designVelocities <- function() c(760, 300, 442, 442 + 1e-9, NA_real_)

# A table, or a list of tables, without the data.table self-reference, which
# readRDS() leaves null and copy() renews: what a function could change in
# its caller's tables (values, types, attributes).
dropSelfRef <- function(x) {
  if (!is.data.frame(x)) return(lapply(x, dropSelfRef))
  Attributes <- attributes(x)
  Attributes[[".internal.selfref"]] <- NULL
  list(attributes = Attributes, columns = lapply(x, identity))
}
