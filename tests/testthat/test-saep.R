library(data.table)

saepRun <- function(root, ...) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  Contract <- writeContract(root, dirs = c(output = file.path(root, "output"),
                                           uhs = file.path(root, "uhs"),
                                           data = file.path(root, "data")))
  processProject(Contract, root = root, steps = "saep", ...)
}

# Every warning and message of `code`, muffled, with its value.
collectConditions <- function(code) {
  Warnings <- character()
  Messages <- character()
  Value <- withCallingHandlers(code, warning = function(w) {
    Warnings <<- c(Warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    Messages <<- c(Messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = Value, warnings = Warnings, messages = Messages)
}

test_that("saep writes per-cell source rates with their selection and stacks the global", {
  Root <- tempfile("saep-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Output <- file.path(Root, "output")
  writeSAEPArchives(Output, "M", "S", "760", c("A:1", "A:2", "B!rlz-3"))
  dir.create(file.path(Output, "classical", "M", "S", "270"), recursive = TRUE)

  expect_message(Planned <- saepRun(Root, dryRun = TRUE), "saep: writes .*uhs/M/S/760/AEPSTable[.]Rds")
  expect_identical(unique(Planned$step), "saep")
  expect_false(dir.exists(file.path(Root, "uhs")))

  expect_identical(unique(suppressMessages(saepRun(Root))$step), "saep")
  Leaf <- readRDS(file.path(Root, "uhs", "M", "S", "760", "AEPSTable.Rds"))
  expect_identical(names(Leaf), esteva:::COLS.AEPS)
  expect_setequal(Leaf$providerID, c("A", "B"))
  expect_equal(unique(Leaf$ITo), 50)
  expect_equal(unique(Leaf$lon), -70.5)
  expect_equal(Leaf[providerID == "A" & Sa == 0.1, AEP], 0.010 + 0.010 / 2)
  Meta <- attr(Leaf, "oqt")
  expect_identical(Meta$producer, "saep / runAEPS.R")
  expect_match(Meta$selection, "^complete")
  expect_identical(Meta$inputs, c("hazard_curves_by_source.M.S.760.zip", "hazard_curves.M.S.760.zip"))
  Global <- readRDS(file.path(Root, "data", "AEPSTable.Rds"))
  expect_identical(attr(Global, "oqt")$producer, "saep / aggregateAEPS.R")
  expect_identical(attr(Global, "oqt")$selection, Meta$selection)
  setattr(Global, "oqt", NULL)
  setattr(Leaf, "oqt", NULL)
  expect_equal(as.data.frame(Global), as.data.frame(Leaf))
  expect_false(file.exists(file.path(Root, "uhs", "M", "S", "270", "AEPSTable.Rds")))

  # Both exports of a selected cell are required when the step is planned.
  Total <- list.files(file.path(Output, "classical", "M", "S", "760"), pattern = "^hazard_curves[.]", full.names = TRUE)
  unlink(Total)
  Before <- treeDigest(Root)
  expect_error(saepRun(Root), "Missing hazard_curves export for saep: .*hazard_curves[.]M[.]S[.]760[.]zip")
  expect_identical(treeDigest(Root), Before)
})

test_that("saep collapses many sources through the named source model or states the truncation it observed", {
  Root <- tempfile("saep-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Previous <- setwd(Root)
  on.exit(setwd(Previous), add = TRUE)
  Sources <- sprintf("SRC%02d", seq_len(60L))
  writeSAEPArchives("output", "M", "S", "760", Sources)

  # Without a recipe and without a run package: the step names what it
  # looked for, and the selection states only the truncation (BUG-AUDIT-17).
  Run <- collectConditions(saepRun(Root))
  expect_match(Run$warnings[[1L]], "^Calc spec not found: .*calcs/classical/M[.]json$")
  expect_match(Run$warnings[[2L]], "^No named sources for M/S/760: the run package .*run/classical/M/M[.]S[.]760[.]zip does not exist$")
  expect_true(any(grepl("top-N fallback", Run$messages)))
  expect_identical(attr(readRDS(file.path(Root, "data", "AEPSTable.Rds")), "oqt")$selection,
                   "TRUNCATED: top-50 of 60 by sum(abs(afoe)); no named sources were given; discarded mass NOT represented")

  Tree <- writeSourceTree(file.path(Root, "ssm"), Sources[1:10])
  dir.create("calcs/classical", recursive = TRUE)
  jsonlite::write_json(list(modelID = "M", ssmDir = Tree, ssmFile = "ssmLT.xml"),
                       "calcs/classical/M.json", auto_unbox = TRUE)
  Run <- collectConditions(saepRun(Root))
  expect_true("Named source model: sources.xml (10 contributing sources)" %in% gsub("\n$", "", Run$messages))
  expect_true(any(grepl("^Named sources kept, remainder collapsed to Background: 60 -> 11 providerIDs", Run$messages)))
  Leaf <- readRDS(file.path(Root, "uhs", "M", "S", "760", "AEPSTable.Rds"))
  expect_setequal(Leaf$providerID, c(Sources[1:10], "Background"))
  expect_match(attr(Leaf, "oqt")$selection, "^named sources kept")
})

test_that("saep reads the source model pointer from the contract's calcs directory", {
  Root <- tempfile("saep-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Sources <- sprintf("SRC%02d", seq_len(60L))
  writeSAEPArchives(file.path(Root, "output"), "M", "S", "760", Sources)
  Tree <- writeSourceTree(file.path(Root, "ssm"), Sources[1:10])
  dir.create(file.path(Root, "specs", "classical"), recursive = TRUE)
  jsonlite::write_json(list(modelID = "M", ssmDir = Tree, ssmFile = "ssmLT.xml"),
                       file.path(Root, "specs", "classical", "M.json"), auto_unbox = TRUE)
  Contract <- writeContract(Root, dirs = c(calcs = "specs"))
  # The working directory is not the project root.
  expect_message(processProject(Contract, root = Root, steps = "saep"),
                 "Named source model: sources.xml \\(10 contributing sources\\)")
  expect_match(attr(readRDS(file.path(Root, "data", "AEPSTable.Rds")), "oqt")$selection,
               "^named sources kept")
})

test_that("saep falls back on the tree of the run package under the contract's run directory", {
  Root <- tempfile("saep-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Sources <- sprintf("SRC%02d", seq_len(60L))
  writeSAEPArchives(file.path(Root, "output"), "M", "S", "760", Sources)
  Stage <- writeSourceTree(file.path(Root, "stage"), Sources[1:10])
  Package <- file.path(Root, "packages", "classical", "M", "M.S.760.zip")
  dir.create(dirname(Package), recursive = TRUE)
  Previous <- setwd(Stage)
  utils::zip(Package, c("ssmLT.xml", "sources.xml"), flags = "-q")
  setwd(Previous)
  Contract <- writeContract(Root, dirs = c(run = "packages"))
  Run <- collectConditions(processProject(Contract, root = Root, steps = "saep"))
  expect_match(Run$warnings, "^Calc spec not found")
  expect_identical(Run$value$path, c("uhs/M/S/760/AEPSTable.Rds", "data/AEPSTable.Rds"))
  expect_match(attr(readRDS(file.path(Root, "data", "AEPSTable.Rds")), "oqt")$selection, "^named sources kept")

  # A package without a source-model tree is named in the warning.
  unlink(Package)
  Previous <- setwd(Stage)
  utils::zip(Package, "sources.xml", flags = "-q")
  setwd(Previous)
  Run <- collectConditions(processProject(Contract, root = Root, steps = "saep"))
  expect_match(Run$warnings[[2L]], "^No named sources for M/S/760: the run package .*M[.]S[.]760[.]zip holds no ssmLT tree$")
})

test_that("a missing calc spec warns with its path and yields empty pointers (AN10)", {
  Root <- tempfile("saep-")
  FILE <- file.path(Root, "classical", "M.json")
  expect_warning(Pointer <- esteva:::.readSSMPointer("M", calcsDir = Root), FILE, fixed = TRUE)
  expect_identical(Pointer, list(ssmDir = "", ssmFile = ""))
})
