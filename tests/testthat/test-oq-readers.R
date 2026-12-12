library(data.table)

# AR-SABP0 exports copied from the
# test fixtures of newmark; paths and hashes are in provenance.json.
FIXTURES <- test_path("fixtures", "hazard-SABP0")
CLASSICAL <- file.path(FIXTURES, "classical")

test_that("readHazardCurves states every curve point in the three measures", {
  Curves <- suppressMessages(readHazardCurves(CLASSICAL))
  expect_named(Curves, c("lon", "lat", "depth", "Tn", "p", "IT", "Sa", "POE", "AEP", "TR"))
  expect_type(Curves$p, "character")
  expect_setequal(unique(Curves$p), c("mean", "0.05", "0.1", "0.16", "0.5", "0.84", "0.9", "0.95"))
  expect_equal(Curves[, .(AEP, TR)], convertPOE(Curves$POE, Curves$IT))
  expect_true(all(is.finite(Curves$TR) & Curves$TR > 0))
})

test_that("evaluateUniformHazard gives spectra that grow with the return period", {
  Curves <- suppressMessages(readHazardCurves(CLASSICAL))
  TR <- c(100, 200, 500, 1000, 2000, 2500, 5000, 10000)
  UHS <- evaluateUniformHazard(Curves[p == "mean"], TR = TR, by = c("Tn", "p"))
  expect_named(UHS, c("Tn", "p", "TR", "Sa"))
  expect_identical(nrow(UHS), length(unique(Curves[p == "mean"]$Tn)) * length(TR))
  expect_true(all(UHS[, !is.unsorted(Sa), by = Tn]$V1))
  expect_error(evaluateUniformHazard(Curves[p == "mean"], TR = c(100, 1e9), by = c("Tn", "p")),
               "exceeds imported curve range")
})

# The disaggregation archive of the fixture holds the realization export
# Mag_Dist-0_1687.csv, cut to five realization columns with their IDs and
# weights in its header, and the mean export Mag_Dist-mean-0_1687.csv; the
# tests check each member's SHA-256.
DISAGGREGATION <- file.path(FIXTURES, "disaggregation")

extractMember <- function(member) {
  DIR <- tempfile("member")
  dir.create(DIR)
  utils::unzip(file.path(DISAGGREGATION, "disagg_mag_dist.SABP0.caldera.zip"), files = member, exdir = DIR)
  file.path(DIR, member)
}

# The exported values read afresh in long form, with PGA as exported and only
# the hazard levels the reader keeps (0 < POE < 1).
readExportedValues <- function(FILE) {
  Raw <- data.table::melt(data.table::fread(FILE, skip = 1L), id.vars = c("imt", "iml", "poe", "mag", "dist"),
                          variable.name = "member", value.name = "p", variable.factor = FALSE)
  Raw[poe > 0 & poe < 1]
}

expectExportedValues <- function(RMw, FILE) {
  Raw <- readExportedValues(FILE)
  AUX <- merge(Raw, RMw, by.x = c("imt", "iml", "poe", "mag", "dist", "member"),
               by.y = c("IMT", "Sa", "POE", "Mw", "R", "member"))
  expect_identical(nrow(RMw), nrow(Raw))
  expect_identical(nrow(AUX), nrow(Raw))
  expect_equal(AUX$p.x, AUX$p.y)
}

test_that("readDisaggregation keeps every realization of the AR-SABP0 export with its header weight", {
  FILE <- extractMember("Mag_Dist-0_1687.csv")
  expect_identical(digest::digest(FILE, algo = "sha256", file = TRUE), "4ef00326cc1903242e1d484ffdb8fb4da7878baa0283b8e4987c989d5523a67c")
  IT <- unique(suppressMessages(readHazardCurves(DISAGGREGATION))$IT)
  RMw <- readDisaggregation(dirname(FILE), IT = IT)
  expect_named(RMw, c("lon", "lat", "IMT", "Sa", "POE", "Mw", "R", "member", "w", "p", "Tn", "IT", "AEP", "TR"))
  Header <- readLines(FILE, n = 1L)
  headerList <- function(key) strsplit(sub(paste0(".* ", key, "=\\[([^]]*)\\].*"), "\\1", Header), ", ", fixed = TRUE)[[1L]]
  expect_equal(unique(RMw[, .(member, w)]),
               data.table::data.table(member = paste0("rlz", headerList("rlz_ids")),
                                      w = as.numeric(headerList("weights"))))
  expect_equal(unique(RMw[, .(lon, lat)]),
               data.table::data.table(lon = as.numeric(sub(".* lon=([^,]+),.*", "\\1", Header)),
                                      lat = as.numeric(sub(".* lat=([^,]+),.*", "\\1", Header))))
  expectExportedValues(RMw, FILE)
  expect_equal(RMw[, .(AEP, TR)], convertPOE(RMw$POE, RMw$IT))
  expect_false(anyDuplicated(RMw, by = c("lon", "lat", "IMT", "POE", "Mw", "R", "member")) > 0L)
})

test_that("readDisaggregation reads a mean-only export as the mean member, without weight", {
  FILE <- extractMember("Mag_Dist-mean-0_1687.csv")
  expect_identical(digest::digest(FILE, algo = "sha256", file = TRUE), "d4cc88e24cc3e569a86128e06f3c9fd09a6412a61fc6abb59fe64d289d080e02")
  IT <- unique(suppressMessages(readHazardCurves(DISAGGREGATION))$IT)
  RMw <- readDisaggregation(dirname(FILE), IT = IT)
  expect_identical(unique(RMw$member), "mean")
  expect_true(all(is.na(RMw$w)))
  expectExportedValues(RMw, FILE)
})

test_that("readDisaggregation keeps the mean apart from the realizations and reads nothing without exports", {
  IT <- unique(suppressMessages(readHazardCurves(DISAGGREGATION))$IT)
  RMw <- readDisaggregation(DISAGGREGATION, IT = IT)
  expect_equal(RMw[member == "mean"], readDisaggregation(dirname(extractMember("Mag_Dist-mean-0_1687.csv")), IT = IT))
  expect_equal(RMw[member != "mean"], readDisaggregation(dirname(extractMember("Mag_Dist-0_1687.csv")), IT = IT))
  Empty <- tempfile("empty")
  dir.create(Empty)
  expect_identical(nrow(suppressMessages(readDisaggregation(Empty, IT = IT))), 0L)
})
