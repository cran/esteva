library(data.table)

test_that("products carry their producer metadata as the oqt attribute", {
  Root <- tempfile("table-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  DT <- data.table(ID = "M", Sa = 0.1)
  Snapshot <- copy(DT)

  FILE <- esteva:::.writeTable(DT, file.path(Root, "plain.Rds"))
  expect_null(attr(readRDS(FILE), "oqt"))

  Meta <- esteva:::.buildTableMetadata(producer = "aep / runAEP.R", units = c(Sa = "g"))
  expect_identical(names(Meta), c("producer", "esteva", "written", "units"))
  esteva:::.writeTable(DT, file.path(Root, "meta.Rds"), meta = Meta)
  Product <- readRDS(file.path(Root, "meta.Rds"))
  expect_identical(attr(Product, "oqt"), Meta)
  expect_null(attr(DT, "oqt"))
  expect_identical(DT, Snapshot)
  expect_identical(esteva:::.buildScenarioMetadata()$producer, "mce / runMCE.R")
})

test_that("uhsOQWeight is required by mce and uhs and is a number in [0, 1]", {
  Root <- tempfile("config-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  expect_error(esteva:::.readProcessContract(file.path(Root, "absent.json"), Root, character()),
               "Process contract not found")
  Contract <- writeContract(Root)
  expect_null(esteva:::.readProcessContract(Contract, Root, c("saep", "deq"))$oqWeight)
  for (Steps in list("mce", c("uhs", "deq"))) {
    expect_error(esteva:::.readProcessContract(Contract, Root, Steps),
                 paste0("uhsOQWeight in ", Contract, " is required by the step(s) ", Steps[[1L]]), fixed = TRUE)
  }
  Contract <- writeContract(Root, uhsOQWeight = 0.25)
  expect_equal(esteva:::.readProcessContract(Contract, Root, "uhs")$oqWeight, 0.25)
  # A declared value is checked whether or not a selected step reads it.
  for (Value in c("1.5", '"0.3"', "true", "[0.3]", "null")) {
    writeLines(paste0('{"uhsOQWeight": ', Value, "}"), Contract)
    expect_error(esteva:::.readProcessContract(Contract, Root, character()),
                 paste0("uhsOQWeight in ", Contract, " must be a number between 0 and 1"),
                 fixed = TRUE)
  }
  writeLines("{not json", file.path(Root, "esteva.json"))
  Error <- expect_error(esteva:::.readProcessContract("esteva.json", Root, character()), "not valid JSON")
  expect_match(conditionMessage(Error), "(right here)", fixed = TRUE)
  writeLines("[1, 2]", file.path(Root, "esteva.json"))
  expect_error(esteva:::.readProcessContract("esteva.json", Root, character()), "must be a JSON object")
})

test_that("TR.gmdp is required by aep and rmw and is a number or a non-empty array of numbers", {
  Root <- tempfile("config-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeContract(Root)
  expect_null(esteva:::.readProcessContract(Contract, Root, "mcer")$returnPeriods)
  expect_error(esteva:::.readProcessContract(Contract, Root, c("aep", "saep", "rmw")),
               paste0("TR.gmdp in ", Contract, " is required by the step(s) aep, rmw"), fixed = TRUE)
  Contract <- writeContract(Root, TR.gmdp = 475)
  expect_equal(esteva:::.readProcessContract(Contract, Root, "aep")$returnPeriods, 475)
  Contract <- writeContract(Root, TR.gmdp = c(2475, 475, 2475))
  expect_equal(esteva:::.readProcessContract(Contract, Root, "rmw")$returnPeriods, c(475, 2475))
  for (Value in c('"abc"', '["475"]', "true", "[]", '{"a": 475}', "null")) {
    writeLines(paste0('{"TR.gmdp": ', Value, "}"), Contract)
    expect_no_warning(expect_error(
      esteva:::.readProcessContract(Contract, Root, character()),
      paste0("TR.gmdp in ", Contract, " must be a number or a non-empty array of numbers"),
      fixed = TRUE))
  }
  writeLines('{"TR.gmdp": [475, -1]}', Contract)
  expect_error(esteva:::.readProcessContract(Contract, Root, "aep"), paste0("Invalid TR.gmdp in ", Contract, ":"),
               fixed = TRUE)
})

test_that("a key the contract does not define stops it, at the top level and in path", {
  Root <- tempfile("config-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- file.path(Root, "esteva.json")
  for (Case in list(c('{"uhsOQweight": 0.3}', "uhsOQweight"),
                    c('{"path.data": "tables"}', "path.data"),
                    c('{"path": {"dta": "tables"}}', "path.dta"))) {
    writeLines(Case[[1L]], Contract)
    expect_error(esteva:::.readProcessContract(Contract, Root, character()),
                 paste0("Unknown key in ", Contract, ": ", Case[[2L]]), fixed = TRUE)
  }
})

test_that("path.run is a declared directory, optional like every other one", {
  Root <- tempfile("config-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")
  Contract <- writeContract(Root, dirs = c(run = "engine/packages"))
  expect_identical(esteva:::.readProcessContract(Contract, Root, character())$dirs[["run"]],
                   file.path(Project, "engine/packages"))
  # A contract that predates the key stays valid and keeps the current default.
  Contract <- writeContract(Root, dirs = c(output = "output"))
  expect_identical(esteva:::.readProcessContract(Contract, Root, character())$dirs[["run"]],
                   file.path(Project, "run"))
})

test_that("the path object selects the directories and a malformed one names the contract", {
  Root <- tempfile("config-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")
  Contract <- writeContract(Root, dirs = c(output = "oq/output", data = file.path(Root, "tables")))
  Dirs <- esteva:::.readProcessContract(Contract, Root, character())
  expect_identical(Dirs$outputDir, file.path(Project, "oq/output"))
  expect_identical(Dirs$dataDir, file.path(Root, "tables"))
  expect_identical(Dirs$uhsDir, file.path(Project, "uhs"))
  writeLines('{"path": {}}', Contract)
  expect_identical(esteva:::.readProcessContract(Contract, Root, character())$outputDir, file.path(Project, "output"))
  for (Value in c('"tables"', '["tables"]', "null")) {
    writeLines(paste0('{"path": ', Value, "}"), Contract)
    expect_error(esteva:::.readProcessContract(Contract, Root, character()),
                 paste0("path in ", Contract, " must be a JSON object"), fixed = TRUE)
  }
  for (Value in c('""', '["uhs", "more"]', '["uhs"]', "5", "true", '{"x": "uhs"}', "null")) {
    writeLines(paste0('{"path": {"uhs": ', Value, "}}"), Contract)
    expect_error(esteva:::.readProcessContract(Contract, Root, character()),
                 paste0("path.uhs in ", Contract, " must be one non-empty string"), fixed = TRUE)
  }
})

test_that("a group is published through temporary files, without index, with its oqt metadata", {
  Root <- tempfile("publish-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")
  Ledger <- new.env()
  Ledger$effects <- data.table()
  Destinations <- rbind(
    esteva:::.buildDestinations("aep", 1L, "M", "S", "760", c("UHSTable", "AEPTable"), file.path(Project, "uhs/M/S/760"), Project),
    esteva:::.buildDestinations("aep", 1L, "M", "S", NA_character_, "UHSRock", file.path(Project, "uhs/M/S"), Project))
  expect_identical(Destinations$path, c("uhs/M/S/760/UHSTable.Rds", "uhs/M/S/760/AEPTable.Rds", "uhs/M/S/UHSRock.Rds"))
  Tables <- list(UHSTable = data.table(Tn = c(0, 1), Sa = c(0.2, 0.1)), AEPTable = data.table(Sa = 0.1),
                 UHSRock = data.table(Tn = 0, Sa = 0.3))
  invisible(Tables$UHSTable[Tn == 1])
  expect_false(is.null(attr(Tables$UHSTable, "index")))
  Meta <- esteva:::.buildTableMetadata(producer = "aep / runAEP.R", units = c(Sa = "g"))
  dir.create(file.path(Project, "uhs/M/S/760"), recursive = TRUE)
  saveRDS(data.table(old = TRUE), file.path(Project, "uhs/M/S/760/AEPTable.Rds"))
  expect_message(esteva:::.publishGroup(Ledger, Destinations, list(tables = Tables, metas = list(UHSRock = Meta)),
                                       dryRun = FALSE),
                 "aep: replaces uhs/M/S/760/AEPTable.Rds (1 rows)", fixed = TRUE)
  expect_identical(Ledger$effects$action, c("writes", "replaces", "writes"))
  expect_identical(Ledger$effects$rows, c(2L, 1L, 1L))
  expect_identical(Ledger$effects$Vs30, c("760", "760", NA))
  Leaf <- readRDS(file.path(Project, "uhs/M/S/760/UHSTable.Rds"))
  expect_null(attr(Leaf, "index"))
  expect_equal(Leaf, Tables$UHSTable, ignore_attr = TRUE)
  expect_null(attr(readRDS(file.path(Project, "uhs/M/S/760/AEPTable.Rds")), "oqt"))
  expect_identical(attr(readRDS(file.path(Project, "uhs/M/S/UHSRock.Rds")), "oqt"), Meta)
  expect_length(list.files(Root, pattern = "^[.]", recursive = TRUE, all.files = TRUE), 0L)

  # A failed rename leaves the files before it replaced and the rest as they
  # were, names the destination, and removes the temporary files.
  Ledger$effects <- data.table()
  unlink(file.path(Project, "uhs/M/S/UHSRock.Rds"))
  dir.create(file.path(Project, "uhs/M/S/UHSRock.Rds"))
  writeLines("x", file.path(Project, "uhs/M/S/UHSRock.Rds/blocker"))
  expect_error(esteva:::.publishGroup(Ledger, Destinations, list(tables = Tables, metas = list()), dryRun = FALSE),
               "Cannot replace uhs/M/S/UHSRock.Rds")
  expect_identical(Ledger$effects$path, Destinations$path[1:2])
  expect_length(list.files(Root, pattern = "^[.]", recursive = TRUE, all.files = TRUE), 0L)

  # A dry run writes nothing: it keeps each table, as the file would hold it,
  # for the steps after it, with the action the run would take.
  Ledger$effects <- data.table()
  Ledger$built <- list()
  Before <- treeDigest(Root)
  Tables$UHSTable[Tn == 1]
  expect_message(esteva:::.publishGroup(Ledger, Destinations, list(tables = Tables, metas = list(UHSRock = Meta)),
                                        dryRun = TRUE),
                 "aep: replaces uhs/M/S/760/AEPTable.Rds", fixed = TRUE)
  expect_identical(treeDigest(Root), Before)
  expect_identical(Ledger$effects$rows, rep(NA_integer_, 3L))
  expect_identical(names(Ledger$built), Destinations$file)
  expect_null(attr(Ledger$built[[1L]], "index"))
  expect_identical(attr(Ledger$built[[3L]], "oqt"), Meta)
  Ledger$effects <- data.table()
  suppressMessages(esteva:::.publishGroup(Ledger, Destinations[1L], list(tables = Tables, metas = list()),
                                          dryRun = TRUE))
  expect_identical(Ledger$effects$action, "replaces")
})
