library(data.table)

mceContract <- function(root, uhsOQWeight = 0.5) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  writeContract(root, dirs = c(output = file.path(root, "output"),
                               mce = file.path(root, "mce"),
                               data = file.path(root, "data")),
                uhsOQWeight = uhsOQWeight)
}

test_that("mce builds the per-path products of every scenario cell and the global tables", {
  skip_if_not_installed("newmark")
  Root <- tempfile("mce-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeScenarioFixture(file.path(Root, "output", "scenario", "S1", "S", "760"))
  Contract <- mceContract(Root)

  Planned <- suppressMessages(processProject(Contract, root = Root, steps = "mce", dryRun = TRUE))
  expect_false(dir.exists(file.path(Root, "mce")))
  # mce does not read VS30: the site response is at the velocities of the cell.
  expect_identical(suppressMessages(processProject(Contract, root = Root, steps = "mce", VS30 = c("270", "760.5"),
                                                   dryRun = TRUE)), Planned)
  expect_identical(unique(suppressMessages(processProject(Contract, root = Root, steps = "mce"))$step), "mce")
  Leaves <- list.files(file.path(Root, "mce"), pattern = "[.]Rds$", recursive = TRUE)
  expect_setequal(Leaves, c(
    "S1/S.site/760/ScenarioQuantileTable.Rds", "S1/S.site/760/UHSTable.Rds",
    "S1/S/760/GmmMixture.Rds", "S1/S/760/MCEBranchTable.Rds", "S1/S/760/ScenarioQuantileTable.Rds",
    "S1/S/760/ScenarioTable.Rds", "S1/S/760/UHSTable.Rds", "S1/S/GmmMixture.Rds", "S1/S/UHSRock.Rds"))
  expect_identical(basename(Planned$path), c(paste0(esteva:::MCELEAVES, ".Rds"), "UHSRock.Rds", "GmmMixture.Rds",
                                             "UHSTable.Rds", "ScenarioQuantileTable.Rds", "MCEBranchTable.Rds",
                                             "ScenarioTable.Rds", "MCETable.Rds", "ScenarioGMPETable.Rds"))
  expect_identical(Planned$siteID, c(rep("S", 7L), rep("S.site", 2L), rep(NA, 4L)))
  expect_setequal(list.files(file.path(Root, "data"), pattern = "[.]Rds$"),
                  c("MCEBranchTable.Rds", "MCETable.Rds", "ScenarioGMPETable.Rds", "ScenarioTable.Rds"))
  MCETable <- readRDS(file.path(Root, "data", "MCETable.Rds"))
  expect_null(attr(MCETable, "index"))
  expect_true(esteva:::.checkMCE(MCETable))
  expect_setequal(unique(MCETable$ID), c("S1", "S1.oq", "S1.site", "MCE"))
  expect_identical(nrow(MCETable), 32L)
  expect_true(all(MCETable$Vs30 == 760))
  expect_identical(attr(readRDS(file.path(Root, "data", "ScenarioTable.Rds")), "oqt")$producer, "mce / runMCE.R")
  expect_identical(attr(readRDS(file.path(Root, "mce", "S1", "S", "760", "ScenarioTable.Rds")), "oqt")$producer,
                   "mce / runMCE.R")

  # A site selection replaces only its rows; a requested site that was not
  # rebuilt stops before any write.
  Globals <- file.path(Root, "data", c("MCEBranchTable.Rds", "ScenarioTable.Rds", "MCETable.Rds", "ScenarioGMPETable.Rds"))
  for (FILE in Globals) {
    DT <- readRDS(FILE)
    saveRDS(copy(DT)[, siteID := "OTHER"], FILE)
  }
  Effects <- suppressMessages(processProject(Contract, root = Root, steps = "mce", siteID = "S"))
  expect_identical(unique(Effects$step), "mce")
  expect_setequal(unique(readRDS(file.path(Root, "data", "MCETable.Rds"))$siteID), c("OTHER", "S"))
  Hash <- tools::md5sum(Globals)
  expect_error(esteva:::.assembleMCETables(file.path(Root, "mce"), file.path(Root, "data"), sites = c("S", "MISSING"),
                                           OQWeight = 0.5, built = list()),
               "Requested MCE sites were not rebuilt: MISSING")
  expect_identical(tools::md5sum(Globals), Hash)
})

test_that("mce needs the rock cell, publishes the cells that succeed and skips the global tables", {
  skip_if_not_installed("newmark")
  Root <- tempfile("mce-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- mceContract(Root)
  expect_error(processProject(Contract, root = Root, steps = "mce"), "Directory not found")
  dir.create(file.path(Root, "output", "scenario", "S1", "S", "270"), recursive = TRUE)
  expect_error(processProject(Contract, root = Root, steps = "mce"), "No matching scenario output cells")
  writeScenarioFixture(file.path(Root, "output", "scenario", "S2", "T", "760"))
  expect_message(Error <- tryCatch(processProject(Contract, root = Root, steps = "mce"), error = identity),
                 "mce cell S1/S \\(.*\\): MCE requires the Vs30=760 rock cell for S1/S")
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(Error$failed, "mce")
  expect_false(Error$stopped)
  expect_false(file.exists(file.path(Root, "data", "MCETable.Rds")))
  expect_true(file.exists(file.path(Root, "mce", "S2", "T", "UHSRock.Rds")))

  # A failed velocity cell leaves none of the leaves of its cell published.
  unlink(file.path(Root, "output", "scenario", "S1"), recursive = TRUE)
  unlink(file.path(Root, "mce"), recursive = TRUE)
  writeScenarioFixture(file.path(Root, "output", "scenario", "S2", "T", "270"))
  unlink(file.path(Root, "output", "scenario", "S2", "T", "760", "gmm_stats.csv"))
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "mce")), "^1 of 1 cell\\(s\\) failed")
  expect_false(dir.exists(file.path(Root, "mce")))
})

test_that("mce hands the contract uhsOQWeight to the design mixture", {
  skip_if_not_installed("newmark")
  Root <- tempfile("mce-w-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeScenarioFixture(file.path(Root, "output", "scenario", "S1", "S", "760"))
  Contract <- mceContract(Root, uhsOQWeight = 0.35)
  # At the reference Vs30 both branches coincide, so the product cannot show
  # the weight; the weight the mixture receives is observed instead.
  Weights <- numeric()
  Original <- buildMCETable
  local_mocked_bindings(buildMCETable = function(spectra, quantiles, scenario, OQWeight) {
    Weights <<- c(Weights, OQWeight)
    Original(spectra, quantiles, scenario, OQWeight)
  })
  expect_identical(unique(suppressMessages(processProject(Contract, root = Root, steps = "mce"))$step), "mce")
  expect_equal(Weights, 0.35)
})
