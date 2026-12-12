test_that("a dry run announces the canonical selection before any work", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Data <- file.path(Root, "data")
  dir.create(Data, recursive = TRUE)
  Contract <- writeContract(Root)
  saveRDS(readRDS(system.file("extdata", "deq.rds", package = "esteva")),
          file.path(Data, "UHSTable.Rds"))
  expect_message(Effects <- processProject(Contract, root = Root, steps = "deq", dryRun = TRUE), "steps: deq")
  expect_identical(unique(Effects$step), "deq")
  expect_false(file.exists(file.path(Data, "DEQTable.Rds")))
})

test_that("a dry run builds each step from what the earlier steps of the dry run built", {
  skip_if_not_installed("newmark")
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, disaggregation = FALSE)
  Before <- treeDigest(Root)
  Messages <- character()
  Effects <- withCallingHandlers(processProject(Contract, root = Root, steps = c("aep", "uhs", "deq"), dryRun = TRUE),
                                 message = function(m) {
                                   Messages <<- c(Messages, conditionMessage(m))
                                   invokeRestart("muffleMessage")
                                 })
  expect_identical(unique(Effects$step), c("aep", "uhs", "deq"))
  expect_true("uhs: writes uhs/SABP0/caldera.site/270/UHSTable.Rds\n" %in% Messages)
  expect_true("uhs: replaces data/AEPTable.Rds\n" %in% Messages)
  expect_true("deq: writes data/DEQTable.Rds\n" %in% Messages)
  expect_identical(treeDigest(Root), Before)

  # An input whose producer is not selected is still required in advance.
  expect_error(processProject(Contract, root = Root, steps = "uhs", dryRun = TRUE), "Directory not found")
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = c("aep", "deq"), dryRun = TRUE)),
               "Missing .*UHSTable[.]Rds")
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "mcer", dryRun = TRUE)),
               "Missing .*UHSTable[.]Rds")
})

test_that("a failed mce blocks mcer while the remaining steps still run", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  dir.create(file.path(Root, "output", "scenario", "S1", "S", "760"), recursive = TRUE)
  dir.create(file.path(Root, "data"))
  saveRDS(readRDS(system.file("extdata", "deq.rds", package = "esteva")), file.path(Root, "data", "UHSTable.Rds"))
  Contract <- writeContract(Root, uhsOQWeight = 0.5)
  Messages <- character()
  # The reported failure is signaled at the end, after deq published, as a
  # partial publication of a run that did not stop.
  Error <- tryCatch(withCallingHandlers(processProject(Contract, root = Root, steps = c("deq", "mcer", "mce")),
                                        message = function(m) {
                                          Messages <<- c(Messages, conditionMessage(m))
                                          invokeRestart("muffleMessage")
                                        }), error = identity)
  expect_true("mcer: skipped because mce failed\n" %in% Messages)
  expect_true(any(startsWith(Messages, "mce failed: 1 of 1 cell(s) failed; the global tables were not replaced")))
  expect_true(file.exists(file.path(Root, "data", "DEQTable.Rds")))
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(Error$failed, "mce")
  expect_false(Error$stopped)
  expect_identical(Error$effects$path, "data/DEQTable.Rds")
  expect_match(conditionMessage(Error), "^1 of 1 cell\\(s\\) failed; .* \\(1 file\\(s\\) already published\\)$")
  expect_match(conditionMessage(Error$parent$parent), "S1/S")

  # With nothing published, the reported failure is the original error.
  Error <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = "mce")), error = identity)
  expect_false(inherits(Error, "estevaPartialPublication"))
  expect_match(conditionMessage(Error), "^1 of 1 cell\\(s\\) failed")
})

test_that("an mcer selected alone is not blocked by an absent mce", {
  skip_if_not_installed("newmark")
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Fixture <- makeMCERFixture()
  dir.create(file.path(Root, "data"), recursive = TRUE)
  for (Name in c("UHSTable", "MCETable", "ScenarioTable")) {
    saveRDS(Fixture[[c(UHSTable = "uhs", MCETable = "mce", ScenarioTable = "scenario")[[Name]]]],
            file.path(Root, "data", paste0(Name, ".Rds")))
  }
  Contract <- writeContract(Root)
  expect_identical(unique(suppressMessages(processProject(Contract, root = Root, steps = "mcer"))$step), "mcer")
})

test_that("a fatal step stops the run before any later step", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  dir.create(file.path(Root, "data"), recursive = TRUE)
  saveRDS(readRDS(system.file("extdata", "deq.rds", package = "esteva")), file.path(Root, "data", "UHSTable.Rds"))
  Contract <- writeContract(Root, uhsOQWeight = 0.5)
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = c("deq", "uhs"))), "Directory not found")
  expect_false(file.exists(file.path(Root, "data", "DEQTable.Rds")))
})

test_that("processProject selects its steps in canonical order and checks its arguments", {
  Select <- esteva:::.selectSteps
  expect_identical(Select(c("rmw", "aep")), c("aep", "rmw"))
  expect_identical(Select(c("rmw", "rmw")), "rmw")
  expect_identical(Select(c("deq", "uhs", "aep")), c("aep", "uhs", "deq"))
  expect_error(Select("AEP"), "Unknown processing step: AEP")
  expect_error(Select("aep-sources"), "Unknown processing step: aep-sources")
  expect_error(Select(c("aep", "all")), "Unknown processing step: all")
  expect_error(Select(character()), "steps must name at least one processing step")
  expect_error(Select(NA_character_), "steps must name at least one processing step")
  # SRMw is part of the default run and skips projects that do not request it.
  expect_identical(eval(formals(processProject)$steps), c("aep", "srmw", "mce", "uhs", "mcer", "deq"))
  expect_identical(names(esteva:::PLANS), names(esteva:::STEPS))
  Root <- tempfile("process-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  expect_error(processProject(root = Root), "Process contract not found")
  expect_error(processProject(root = Root, steps = "aep", dryRun = NA), "dryRun must be TRUE or FALSE")
  expect_error(processProject(root = Root, steps = "aep", VS30 = 760), "VS30 must be a character vector")
  expect_error(processProject(root = Root, steps = "aep", siteID = NA_character_), "siteID must be a character vector")
})

test_that("processProject signals a partial publication when a step stops the run after files were published", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = "760", disaggregation = FALSE)
  Published <- c("uhs/SABP0/caldera/760/UHSTable.Rds", "uhs/SABP0/caldera/760/AEPTable.Rds",
                 "uhs/SABP0/caldera/UHSRock.Rds", "data/AEPTable.Rds")
  # rmw is planned after aep has published, and its cells are missing.
  Error <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = c("aep", "rmw"))), error = identity)
  expect_s3_class(Error, "estevaPartialPublication")
  expect_match(conditionMessage(Error), "^Directory not found: .*disaggregation \\(4 file\\(s\\) already published\\)$")
  expect_identical(Error$effects$path, Published)
  expect_identical(Error$failed, "rmw")
  expect_true(Error$stopped)
  expect_match(conditionMessage(Error$parent), "^Directory not found")

  # A step that reports and fails after aep published does not stop the run:
  # the partial publication names it and keeps the files of aep.
  dir.create(file.path(Root, "calcs", "gmpe"), recursive = TRUE)
  jsonlite::write_json(list(modelID = "A"), file.path(Root, "calcs", "gmpe", "A.json"), auto_unbox = TRUE)
  Error <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = c("gmpe", "aep"))), error = identity)
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(Error$failed, "gmpe")
  expect_false(Error$stopped)
  expect_identical(unique(Error$effects$step), "aep")

  # A partial publication of rmw adds its files to those of aep, with the
  # original condition.
  writeProcessProject(Root, classical = "760")
  Leaf <- data.table::CJ(imt = "PGA", Mw = c(6, 7), R = c(10, 50), Tn = 0, IT = 50, SID = "S", Vs30 = 760, SM = "M",
                         TR = c(475, 2475), p = 0.5, ID = "M", siteID = "S")
  dir.create(file.path(Root, "disagg", "SABP0", "other"), recursive = TRUE)
  saveRDS(Leaf, file.path(Root, "disagg", "SABP0", "other", "RMwTable.Rds"))
  Error <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = c("aep", "rmw"))), error = identity)
  expect_s3_class(Error, "estevaPartialPublication")
  expect_match(conditionMessage(Error), "groups: M/S/760/0/475, M/S/760/0/2475 (5 file(s) already published)",
               fixed = TRUE)
  expect_identical(Error$effects$path, c(Published, "disagg/SABP0/caldera/RMwTable.Rds"))
  expect_identical(Error$failed, "rmw")
  expect_false(inherits(Error$parent, "estevaPartialPublication"))
})
