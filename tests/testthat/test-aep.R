library(data.table)

# One direct classical cell, as aep writes it: the analytic rock report of a
# single-node mixture plus its AEP leaf.
writeAEPCell <- function(uhsDir, site, vs) {
  DIR <- file.path(uhsDir, "M", site, vs)
  dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
  Direct <- summarizeMixtureSpectrum(
    mixture = data.table(Tn = 0, k = "oq", muLn = log(0.1) - 0.4^2 / 2, sigmaLn = 0.4, w = 1),
    nodes = FALSE
  )$report
  Direct[, `:=`(TR = 100, SaF = Sa, AF = NA_real_, Vs30 = vs, Vref = vs, ID = "M", siteID = site, k = "oq", w = 1)]
  saveRDS(Direct[, COLS.UHS.direct, with = FALSE], file.path(DIR, "UHSTable.Rds"))
  saveRDS(data.table(
    lon = 1, lat = 2, depth = 0, Sa = 0.1, POE = 0.01, AEP = 0.001, TR = 1000, Tn = 0,
    p = "mean", ITo = 50, Vref = vs, Vs30 = vs, ID = "M", siteID = site), file.path(DIR, "AEPTable.Rds"))
  DIR
}

test_that("the global AEPTable assembles the leaves of the tree alone and rejects merged curves", {
  Root <- tempfile("aep-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Uhs <- file.path(Root, "uhs")
  assemble <- function() esteva:::.assembleAEPTable(Uhs, list())
  for (Site in c("sa", "sb")) for (Vs in c(760, 1000)) writeAEPCell(Uhs, Site, Vs)
  expect_identical(nrow(assemble()), 4L)

  # A missing leaf leaves the global with the leaves present.
  unlink(file.path(Uhs, "M", "sa", "760", "AEPTable.Rds"))
  expect_identical(nrow(assemble()), 3L)
  writeAEPCell(Uhs, "sa", 760)

  # Two curves merged into one leaf never reach the global.
  Leaf <- file.path(Uhs, "M", "sa", "760", "AEPTable.Rds")
  Bad <- readRDS(Leaf)
  saveRDS(rbindlist(list(Bad, Bad)), Leaf)
  expect_error(assemble(), "^AEPTable: 1 cell/period groups hold duplicated Sa")
  writeAEPCell(Uhs, "sa", 760)
  DT <- assemble()
  expect_identical(nrow(DT), 4L)
  expect_false(anyDuplicated(DT) > 0L)

  # A leaf without its direct UHS input, and raw fractiles, are rejected.
  dir.create(file.path(Uhs, "M", "sc", "760"), recursive = TRUE)
  saveRDS(Bad, file.path(Uhs, "M", "sc", "760", "AEPTable.Rds"))
  expect_error(assemble(), "AEP leaves without direct UHS inputs")
  unlink(file.path(Uhs, "M", "sc"), recursive = TRUE)
  saveRDS(copy(Bad)[, p := "0.16"], Leaf)
  expect_error(assemble(), "raw OpenQuake fractiles")
})

test_that("aep selects classical cells and requires their curves before producing", {
  Root <- tempfile("aep-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, disaggregation = FALSE)
  Effects <- suppressMessages(processProject(Contract, root = Root, steps = "aep", VS30 = "270", dryRun = TRUE))
  expect_identical(Effects$path, c("uhs/SABP0/caldera/270/UHSTable.Rds", "uhs/SABP0/caldera/270/AEPTable.Rds",
                                   "data/AEPTable.Rds"))
  expect_error(processProject(Contract, root = Root, steps = "aep", siteID = "OTHER"),
               "No matching output cells found for aep")
  Cell <- file.path(normalizePath(Root, winslash = "/"), "output/classical/SABP0/caldera/270")
  unlink(file.path(Cell, "hazard_curves.SABP0.caldera.270.zip"))
  Before <- treeDigest(Root)
  expect_error(processProject(Contract, root = Root, steps = "aep"),
               paste0("Missing hazard_curves export for aep: ", Cell, "/hazard_curves.*.zip"), fixed = TRUE)
  expect_identical(treeDigest(Root), Before)
})

test_that("aep publishes the leaves of buildAEPTables and assembles them", {
  Root <- tempfile("aep-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, disaggregation = FALSE)
  suppressMessages(processProject(Contract, root = Root, steps = "aep"))
  Curves <- suppressMessages(readHazardCurves(file.path(SABP0.fixture, "classical")))
  Leaves <- list()
  for (Vs in c("270", "760")) {
    Cell <- buildAEPTables(Curves, "SABP0", "caldera", VS30 = as.numeric(Vs), TR = TR.gmdp)
    DIR <- file.path(Root, "uhs", "SABP0", "caldera", Vs)
    expect_equal(readRDS(file.path(DIR, "UHSTable.Rds")), Cell$UHSTable)
    expect_equal(readRDS(file.path(DIR, "AEPTable.Rds")), Cell$AEPTable)
    Leaves[[Vs]] <- Cell$AEPTable
  }
  Rock <- readRDS(file.path(Root, "uhs", "SABP0", "caldera", "UHSRock.Rds"))
  Meta <- attr(Rock, "oqt")
  attr(Rock, "oqt") <- NULL
  expect_equal(Rock, Cell$UHSRock)
  Worst <- Cell$calibration[which.max(fitErr)]
  expect_identical(Meta[c("producer", "units", "selection")], list(
    producer = "aep / runAEP.R",
    units = c(Sa = "g", SaF = "g", Tn = "s", TR = "year", Vs30 = "m/s", Vref = "m/s",
              fitErr = "max |q_fit/q_oq - 1| over the seven fractiles"),
    selection = sprintf("max fitErr %.3f at TR=%g Tn=%g", Worst$fitErr, Worst$TR, Worst$Tn)))
  expect_identical(names(Meta), c("producer", "esteva", "written", "units", "selection"))
  expect_equal(readRDS(file.path(Root, "data", "AEPTable.Rds")), rbindlist(Leaves))
  expect_length(list.files(file.path(Root, c("uhs", "data")), recursive = TRUE), 6L)
})

test_that("a dry run of aep evaluates the curves of every cell at TR.gmdp without writing", {
  Root <- tempfile("aep-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = "760", disaggregation = FALSE, TR.gmdp = c(100, 1e9))
  Before <- treeDigest(Root)
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "aep", dryRun = TRUE)),
               "aep cell SABP0/caldera/760 .*exceeds imported curve range")
  expect_identical(treeDigest(Root), Before)
})
