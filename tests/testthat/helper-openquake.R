# Fixtures of the OpenQuake interface (family F1). Cited values come from the
# reference products, whose code is hazard commit 84498d9; each test names the
# computation that produced its literal. Contracts, scenario cells and
# source-disaggregation archives use writeContract, writeScenarioFixture and
# writeSRMwArchive of the other helpers.

library(data.table)

PACK.fixture <- test_path("fixtures", "openquake")
SABP0.fixture <- test_path("fixtures", "hazard-SABP0")

# A project tree holding a copy of the portable pack fixture: sources, GMM
# seeds and the site and calculation specs, without a contract.
copyPackFixture <- function(root) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(PACK.fixture, c("ssm", "gmm", "specs")), root, recursive = TRUE)
  root
}

# A calculation spec rewritten from the fixture with some keys replaced.
editCalc <- function(path, edit) {
  Calc <- jsonlite::read_json(path, simplifyVector = FALSE)
  Calc <- edit(Calc)
  jsonlite::write_json(Calc, path, auto_unbox = TRUE, digits = I(17), null = "null", pretty = TRUE)
  path
}

# Members of a package with the SHA-256 of each member's bytes.
zipMembers <- function(FILE) {
  DIR <- tempfile("unzip-")
  dir.create(DIR)
  on.exit(unlink(DIR, recursive = TRUE), add = TRUE)
  utils::unzip(FILE, exdir = DIR)
  FILES <- sort(list.files(DIR, recursive = TRUE, all.files = TRUE))
  setNames(vapply(file.path(DIR, FILES), digest::digest, "", algo = "sha256", file = TRUE), FILES)
}

zipJob <- function(FILE) {
  readLines(unz(FILE, "job.ini"), warn = FALSE)
}

# A table's columns: values and storage types, without the data.table
# attributes that differ between processes.
tableColumns <- function(x) lapply(x, function(v) v)

# Digest of a table's columns, for a table that holds no double.
tableDigest <- function(x) digest::digest(tableColumns(x), algo = "sha256")

# The columns of a cited result whose doubles are compared with tolerance:
# each entry of fixtures/reference-columns.rds has the tableDigest() that the
# test cited before.
referenceColumns <- function(name) readRDS(test_path("fixtures", "reference-columns.rds"))[[name]]
