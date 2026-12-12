library(data.table)

# The uhs step over the maintained UHS fixture: rock reference plus direct
# cells at 270 and 760 m/s, each with its AEP leaf.
writeUHSProject <- function(root) {
  Fixture <- makeUHSFixture()
  Site <- file.path(root, "uhs", "M", "S")
  for (Vs in c(270, 760)) {
    dir.create(file.path(Site, Vs), recursive = TRUE, showWarnings = FALSE)
    saveRDS(Fixture[[paste0("direct", Vs)]], file.path(Site, Vs, "UHSTable.Rds"))
    saveRDS(data.table(
      lon = 1, lat = 2, depth = 0, Sa = 0.1, POE = 0.01, AEP = 0.001, TR = 1000, Tn = 0,
      p = "mean", ITo = 50, Vref = Vs, Vs30 = Vs, ID = "M", siteID = "S"),
      file.path(Site, Vs, "AEPTable.Rds"))
  }
  saveRDS(Fixture$rock, file.path(Site, "UHSRock.Rds"))
  Fixture
}

test_that("uhs composes every direct cell and rebuilds the global UHS, rock and AEP tables", {
  skip_if_not_installed("newmark")
  Root <- tempfile("uhs-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Fixture <- writeUHSProject(Root)
  Uhs <- file.path(Root, "uhs")
  Direct <- file.path(Uhs, "M", "S", c("270", "760"), "UHSTable.Rds")
  for (FILE in Direct) {
    DT <- readRDS(FILE)
    DT[p == "0.10", p := "0.1"]
    saveRDS(DT, FILE)
  }
  Hashes <- tools::md5sum(Direct)
  Data <- file.path(Root, "data")
  dir.create(Data)
  Contract <- writeContract(Root, dirs = c(uhs = Uhs, data = Data), uhsOQWeight = 0.35)

  expect_error(processProject(Contract, root = Root, steps = "uhs", siteID = "OTHER"),
               "No \\(model, site\\) cells with UHSRock")
  expect_message(Planned <- processProject(Contract, root = Root, steps = "uhs", dryRun = TRUE),
                 "uhs: writes .*uhs/M/S[.]site/270/UHSTable[.]Rds")
  expect_identical(unique(Planned$step), "uhs")
  expect_false(dir.exists(file.path(Uhs, "M", "S.site")))

  # Files at the UHS root are not products of the step; it leaves them alone.
  Foreign <- file.path(Uhs, c("UHSTable.Rds", "UHSTable.csv", "AEPTable.Rds", "AEPTable.csv"))
  for (FILE in Foreign) writeLines("foreign", FILE)
  expect_identical(unique(suppressMessages(processProject(Contract, root = Root, steps = "uhs"))$step), "uhs")
  expect_true(all(file.exists(Foreign)))
  for (Vs in c(270, 760)) {
    Composed <- readRDS(file.path(Uhs, "M", "S.site", Vs, "UHSTable.Rds"))
    Expected <- buildUHSTable(Fixture$rock, Fixture[[paste0("direct", Vs)]], modelID = "M", siteID = "S",
                              VS30 = Vs, OQWeight = 0.35)$UHSTable
    expect_equal(Composed, Expected)
  }
  Global <- readRDS(file.path(Data, "UHSTable.Rds"))
  expect_true(esteva:::.checkUHSProduct(Global))
  expect_identical(tools::md5sum(Direct), Hashes)
  expect_false("0.1" %in% Global$p)
  expect_true("0.10" %in% Global$p)
  expect_setequal(unique(Global$branch), c("design-mixture", "oq-direct", "st20"))
  expect_setequal(unique(Global$Vs30), c(270, 760))
  expect_equal(unique(Global$oqWeight), 0.35)
  Rock <- readRDS(file.path(Data, "UHSRock.Rds"))
  expect_true(esteva:::.checkUHSRock(Rock))
  expect_identical(nrow(readRDS(file.path(Data, "AEPTable.Rds"))), 2L)

  # A composed leaf that no longer reproduces its direct intermediate blocks the global.
  Hash <- tools::md5sum(file.path(Data, "UHSTable.Rds"))
  Leaf <- file.path(Uhs, "M", "S.site", "760", "UHSTable.Rds")
  Bad <- readRDS(Leaf)
  Bad[branch == "oq-direct", Sa := Sa * 1.01]
  saveRDS(Bad, Leaf)
  expect_error(esteva:::.assembleUHSTables(Uhs, sites = character(), built = list()), "invalid OpenQuake lineage")
  expect_identical(tools::md5sum(file.path(Data, "UHSTable.Rds")), Hash)
})

test_that("uhs requires the rock cell and refuses a mismatched rock table", {
  skip_if_not_installed("newmark")
  Root <- tempfile("uhs-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Fixture <- writeUHSProject(Root)
  Uhs <- file.path(Root, "uhs")
  Contract <- writeContract(Root, dirs = c(uhs = Uhs, data = file.path(Root, "data")), uhsOQWeight = 0.35)
  unlink(file.path(Uhs, "M", "S", "760"), recursive = TRUE)
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "uhs")),
               "^uhs cell M/S \\(.*\\): VS30=760 missing under .*M/S; required as Vref for site amplification$")
  dir.create(file.path(Uhs, "M", "S", "760"))
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "uhs")),
               "Missing direct UHSTable: .*M/S/760/UHSTable[.]Rds")
  saveRDS(Fixture$direct760, file.path(Uhs, "M", "S", "760", "UHSTable.Rds"))
  saveRDS(copy(Fixture$rock)[, siteID := "OTHER"], file.path(Uhs, "M", "S", "UHSRock.Rds"))
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "uhs")),
               "Reference mixture does not match the requested model/site at 760 m/s")
})
