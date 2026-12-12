library(data.table)

test_that("processProject publishes file by file and returns the record of what it published", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeProcessProject(Root)
  Effects <- suppressMessages(processProject(root = Root, steps = c("rmw", "aep")))
  expect_identical(names(Effects), c("step", "modelID", "siteID", "Vs30", "product", "path", "action", "rows"))
  expect_identical(vapply(Effects, typeof, ""), c(step = "character", modelID = "character", siteID = "character",
                                                  Vs30 = "character", product = "character", path = "character",
                                                  action = "character", rows = "integer"))
  # Cells in the order of their directories, the leaves of a cell in the
  # order of its group, then the global table of the step.
  expect_identical(Effects$path, c(
    "uhs/SABP0/caldera/270/UHSTable.Rds", "uhs/SABP0/caldera/270/AEPTable.Rds",
    "uhs/SABP0/caldera/760/UHSTable.Rds", "uhs/SABP0/caldera/760/AEPTable.Rds", "uhs/SABP0/caldera/UHSRock.Rds",
    "data/AEPTable.Rds", "disagg/SABP0/caldera/RMwTable.Rds", "data/RMwTable.Rds"))
  expect_identical(Effects$step, rep(c("aep", "rmw"), c(6L, 2L)))
  expect_identical(Effects$Vs30, c("270", "270", "760", "760", NA, NA, NA, NA))
  expect_identical(Effects$product, c("UHSTable", "AEPTable", "UHSTable", "AEPTable", "UHSRock", "AEPTable",
                                      "RMwTable", "RMwTable"))
  expect_identical(Effects$modelID, c(rep("SABP0", 5L), NA, "SABP0", NA))
  expect_identical(unique(Effects$action), "writes")
  expect_identical(Effects$rows, vapply(file.path(Root, Effects$path), function(x) nrow(readRDS(x)), 1L,
                                        USE.NAMES = FALSE))
  expect_length(list.files(Root, pattern = "^[.]", recursive = TRUE, all.files = TRUE), 0L)
  Again <- suppressMessages(processProject(root = Root, steps = "rmw", siteID = "caldera"))
  expect_identical(Again$action, c("replaces", "replaces"))
})

test_that("a dry run checks, plans and reports without writing or completing", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root)
  Before <- treeDigest(Root)
  Messages <- character()
  Effects <- withCallingHandlers(processProject(Contract, root = Root, steps = c("aep", "rmw"), VS30 = "760",
                                                dryRun = TRUE),
                                 message = function(m) {
                                   Messages <<- c(Messages, conditionMessage(m))
                                   invokeRestart("muffleMessage")
                                 })
  expect_identical(treeDigest(Root), Before)
  expect_identical(Effects$path, c("uhs/SABP0/caldera/760/UHSTable.Rds", "uhs/SABP0/caldera/760/AEPTable.Rds",
                                   "uhs/SABP0/caldera/UHSRock.Rds", "data/AEPTable.Rds",
                                   "disagg/SABP0/caldera/RMwTable.Rds", "data/RMwTable.Rds"))
  expect_identical(unique(Effects$action), "writes")
  expect_identical(Effects$rows, rep(NA_integer_, 6L))
  expect_true(paste0("dry run: ", Contract, "\nsteps: aep, rmw\n") %in% Messages)
  expect_true("rmw: writes data/RMwTable.Rds\n" %in% Messages)
  expect_false(any(grepl("complete", Messages, ignore.case = TRUE)))
  suppressMessages(processProject(Contract, root = Root, steps = "rmw"))
  Planned <- suppressMessages(processProject(Contract, root = Root, steps = "rmw", dryRun = TRUE))
  expect_identical(Planned$action, c("replaces", "replaces"))
})

test_that("a failure after a publication is a partial publication that keeps what was published", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeProcessProject(Root, classical = "760", disaggregation = FALSE)
  # rmw is planned after aep has published, and its cells are missing.
  Error <- tryCatch(suppressMessages(processProject(root = Root, steps = c("aep", "rmw"))), error = identity)
  expect_s3_class(Error, "estevaPartialPublication")
  expect_match(conditionMessage(Error), "^Directory not found: .*disaggregation \\(4 file\\(s\\) already published\\)$")
  expect_identical(Error$effects$path, c("uhs/SABP0/caldera/760/UHSTable.Rds", "uhs/SABP0/caldera/760/AEPTable.Rds",
                                         "uhs/SABP0/caldera/UHSRock.Rds", "data/AEPTable.Rds"))
  expect_identical(Error$failed, "rmw")
  expect_true(Error$stopped)
  expect_match(conditionMessage(Error$parent), "^Directory not found")
  expect_true(all(file.exists(file.path(Root, Error$effects$path))))

  # Nothing published: the original error, unchanged.
  Error <- tryCatch(suppressMessages(processProject(root = Root, steps = "rmw")), error = identity)
  expect_false(inherits(Error, "estevaPartialPublication"))
  expect_match(conditionMessage(Error), "^Directory not found")

  # A writer that fails on the global table leaves the leaves of the cells
  # published and the global table as it was.
  unlink(file.path(Root, "data"), recursive = TRUE)
  Write <- function(DT, path, meta = NULL) {
    if (basename(dirname(path)) == "data") stop("disk full")
    if (!is.null(meta)) attr(DT, "oqt") <- meta
    saveRDS(DT, path)
  }
  Error <- testthat::with_mocked_bindings(.writeTable = Write, .package = "esteva", {
    tryCatch(suppressMessages(processProject(root = Root, steps = "aep")), error = identity)
  })
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(conditionMessage(Error), "disk full (3 file(s) already published)")
  expect_identical(Error$effects$action, rep("replaces", 3L))
  expect_false(file.exists(file.path(Root, "data", "AEPTable.Rds")))
  expect_length(list.files(Root, pattern = "^[.]", recursive = TRUE, all.files = TRUE), 0L)
})

test_that("a failure inside a cell names the step, the cell and its directory", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = "760", disaggregation = FALSE, TR.gmdp = c(100, 1e9))
  Cell <- file.path(normalizePath(Root, winslash = "/"), "output/classical/SABP0/caldera/760")
  Error <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = "aep", dryRun = TRUE)),
                    error = identity)
  expect_identical(substr(conditionMessage(Error), 1L, nchar(Cell) + 31L),
                   paste0("aep cell SABP0/caldera/760 (", Cell, "): "))
  expect_match(conditionMessage(Error), "exceeds imported curve range")
  expect_match(conditionMessage(Error$parent), "^Requested TR grid")
})

test_that("a dry run assembles each global table in memory, so a leaf outside the plan stops it as the run", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root)
  suppressMessages(processProject(Contract, root = Root, steps = c("aep", "rmw")))
  # The leaves a dry run builds stand in for their destinations: a stale leaf
  # that the plan replaces does not stop it.
  Stale <- file.path(Root, "uhs", "SABP0", "caldera", "760", "AEPTable.Rds")
  Leaf <- readRDS(Stale)
  saveRDS(copy(Leaf)[, p := "0.16"], Stale)
  expect_no_error(suppressMessages(processProject(Contract, root = Root, steps = "aep", VS30 = "760", dryRun = TRUE)))
  saveRDS(Leaf, Stale)
  # A leaf that the plan does not replace enters the global table after the
  # selected cells are published: the dry run stops on it before any write.
  Kept <- file.path(Root, "uhs", "SABP0", "caldera", "270", "AEPTable.Rds")
  saveRDS(readRDS(Kept)[, p := "0.16"], Kept)
  Other <- file.path(Root, "disagg", "SABP0", "other")
  dir.create(Other)
  saveRDS(readRDS(file.path(Root, "disagg", "SABP0", "caldera", "RMwTable.Rds"))[, `:=`(siteID = "other", p = 2 * p)],
          file.path(Other, "RMwTable.Rds"))
  Before <- treeDigest(Root)
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "aep", VS30 = "760", dryRun = TRUE)),
               "AEPTable contains raw OpenQuake fractiles")
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "rmw", siteID = "caldera", dryRun = TRUE)),
               "RMwTable p is not a normalized contribution")
  expect_identical(treeDigest(Root), Before)
  Error <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = "aep", VS30 = "760")),
                    error = identity)
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(conditionMessage(Error), "AEPTable contains raw OpenQuake fractiles (3 file(s) already published)")
})

test_that("the global RMwTable names the groups that are not normalized, without advice", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = character())
  suppressMessages(processProject(Contract, root = Root, steps = "rmw"))
  Leaf <- readRDS(file.path(Root, "disagg", "SABP0", "caldera", "RMwTable.Rds"))
  dir.create(file.path(Root, "disagg", "SABP0", "other"))
  saveRDS(Leaf[Tn == 0 & TR == 100][, `:=`(siteID = "other", p = 2 * p)],
          file.path(Root, "disagg", "SABP0", "other", "RMwTable.Rds"))
  Error <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = "rmw", siteID = "caldera")),
                    error = identity)
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(conditionMessage(Error$parent), paste0("RMwTable p is not a normalized contribution (sum(p) != 1) in 1 ",
                                                          "(ID, siteID, Vs30, Tn, TR) groups: SABP0/other/760/0/100"))
})

test_that("a plan stops on a cell directory that breaks the cell name rule, and a global reads no such leaf", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = c("760", "760.5"), disaggregation = FALSE)
  Project <- normalizePath(Root, winslash = "/")
  expect_error(processProject(Contract, root = Root, steps = "aep", dryRun = TRUE),
               paste0("Invalid cell directory: ", Project, "/output/classical/SABP0/caldera/760.5;"), fixed = TRUE)
  suppressMessages(processProject(Contract, root = Root, steps = "aep", VS30 = "760"))
  # A site that does not start with a letter stops the plans of aep and rmw.
  dir.create(file.path(Root, "output", "classical", "SABP0", "1pit", "760"), recursive = TRUE)
  expect_error(processProject(Contract, root = Root, steps = "aep", VS30 = "760", dryRun = TRUE),
               "Invalid cell directory: .*/classical/SABP0/1pit;")
  dir.create(file.path(Root, "output", "disaggregation", "SABP0", "1pit"), recursive = TRUE)
  expect_error(processProject(Contract, root = Root, steps = "rmw", dryRun = TRUE),
               "Invalid cell directory: .*/disaggregation/SABP0/1pit;")
  # A leaf under a directory that breaks the rule is not a leaf: no plan
  # publishes it and the global table leaves it out.
  Global <- readRDS(file.path(Root, "data", "AEPTable.Rds"))
  Stray <- file.path(Root, "uhs", "SABP0", "caldera", "0760")
  dir.create(Stray)
  file.copy(file.path(Root, "uhs", "SABP0", "caldera", "760", c("UHSTable.Rds", "AEPTable.Rds")), Stray)
  expect_equal(esteva:::.assembleAEPTable(file.path(Project, "uhs"), list()), Global)
})

test_that("uhs composes the direct leaves of aep under <site>.site and rebuilds its three global tables", {
  skip_if_not_installed("newmark")
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, disaggregation = FALSE)
  suppressMessages(processProject(Contract, root = Root, steps = "aep"))
  Effects <- suppressMessages(processProject(Contract, root = Root, steps = "uhs"))
  expect_identical(Effects$path, c("uhs/SABP0/caldera.site/270/UHSTable.Rds", "uhs/SABP0/caldera.site/760/UHSTable.Rds",
                                   "data/UHSTable.Rds", "data/UHSRock.Rds", "data/AEPTable.Rds"))
  expect_identical(Effects$siteID, c("caldera.site", "caldera.site", NA, NA, NA))
  expect_identical(Effects$Vs30, c("270", "760", NA, NA, NA))
  expect_identical(Effects$action, c("writes", "writes", "writes", "writes", "replaces"))
  Rock <- readRDS(file.path(Root, "uhs", "SABP0", "caldera", "UHSRock.Rds"))
  for (Vs in c(270, 760)) {
    Direct <- readRDS(file.path(Root, "uhs", "SABP0", "caldera", Vs, "UHSTable.Rds"))
    expect_equal(readRDS(file.path(Root, "uhs", "SABP0", "caldera.site", Vs, "UHSTable.Rds")),
                 buildUHSTable(Rock, Direct, "SABP0", "caldera", VS30 = Vs, OQWeight = 0.5)$UHSTable)
  }
  Global <- readRDS(file.path(Root, "data", "UHSTable.Rds"))
  expect_null(attr(Global, "index"))
  expect_identical(nrow(Global), sum(Effects$rows[1:2]))
  # A site selection rebuilds the same global, without secondary index.
  suppressMessages(processProject(Contract, root = Root, steps = "uhs", siteID = "caldera"))
  expect_equal(readRDS(file.path(Root, "data", "UHSTable.Rds")), Global)
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "uhs", siteID = "other")),
               "No \\(model, site\\) cells with UHSRock")
})

test_that("gmpe merges every recipe into the global GMPETable, published after each recipe", {
  Root <- tempfile("process-")
  dir.create(file.path(Root, "calcs", "gmpe"), recursive = TRUE)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  for (Model in c("A", "B", "C")) {
    jsonlite::write_json(list(modelID = Model, TRT = list(SCC = "gmmLT_SCC.xml"), vs30 = 760),
                         file.path(Root, "calcs", "gmpe", paste0(Model, ".json")), auto_unbox = TRUE)
  }
  Grid <- fread(test_path("fixtures", "gmpe-M2V4D", "grid-cell.csv"))
  setnames(Grid, c("weight", "mea", "sig"), c("w", "muLn", "sigmaLn"))
  Contract <- writeContract(Root)
  Evaluate <- function(calc) if (grepl("C[.]json$", calc)) stop("hazardlib failed") else copy(Grid)
  Error <- testthat::with_mocked_bindings(evaluateGMMGrid = Evaluate, .package = "esteva", {
    tryCatch(suppressMessages(processProject(Contract, root = Root, steps = "gmpe")), error = identity)
  })
  # A and B are published, C fails and is reported: the run is complete.
  expect_s3_class(Error, "estevaPartialPublication")
  expect_false(Error$stopped)
  expect_identical(Error$failed, "gmpe")
  expect_identical(Error$effects$path, rep("data/GMPETable.Rds", 2L))
  expect_identical(Error$effects$action, c("writes", "replaces"))
  expect_match(conditionMessage(Error$parent), "^1 of 3 cell\\(s\\) failed$")
  expect_match(conditionMessage(Error$parent$parent), "^gmpe cell C \\(.*C[.]json\\): hazardlib failed$")
  Global <- readRDS(file.path(Root, "data", "GMPETable.Rds"))
  Rows <- buildGMPETable(copy(Grid), modelID = "A", TRT = "SCC", VS30 = 760)
  expect_equal(Global, rbindlist(list(Rows, copy(Rows)[, ID := "B"])))
  # A recipe replaces the rows of its own ID only.
  Effects <- testthat::with_mocked_bindings(evaluateGMMGrid = Evaluate, .package = "esteva", {
    suppressMessages(processProject(Contract, root = Root, steps = "gmpe", modelID = "A", dryRun = TRUE))
  })
  expect_identical(Effects$action, "replaces")
})

test_that("ssm indexes each recipe against the selected sites, with the interpreter of hazardlib as engine", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  dir.create(file.path(Root, "sites"), recursive = TRUE)
  dir.create(file.path(Root, "ssm"))
  dir.create(file.path(Root, "calcs", "classical"), recursive = TRUE)
  jsonlite::write_json(list(siteID = "CFD", lon = -110, lat = 50), file.path(Root, "sites", "CFD.json"),
                       auto_unbox = TRUE)
  jsonlite::write_json(list(modelID = "M2V4D", ssmDir = file.path(Root, "ssm"), ssmFile = "ssmLT.xml"),
                       file.path(Root, "calcs", "classical", "M2V4D.json"), auto_unbox = TRUE)
  Index <- readRDS(test_path("fixtures", "ssm-M2V4D", "index.rds"))
  Contract <- writeContract(Root)
  Effects <- testthat::with_mocked_bindings(
    indexSourceModel = function(sourceTree, sites) Index, .resolveHazardlibPython = function() "/opt/hazardlib/python",
    .package = "esteva", suppressMessages(processProject(Contract, root = Root, steps = "ssm")))
  expect_identical(Effects$path, c("data/ssm/M2V4D/CFD/SSMTable.Rds", "data/SSMTable.Rds"))
  Leaf <- readRDS(file.path(Root, "data", "ssm", "M2V4D", "CFD", "SSMTable.Rds"))
  Meta <- attr(Leaf, "oqt")
  expect_identical(Meta[c("producer", "engine")], list(producer = "ssm / runSSM.R", engine = "/opt/hazardlib/python"))
  attr(Leaf, "oqt") <- NULL
  expect_equal(Leaf, buildSSMTable(Index$sources, Index$distances, modelID = "M2V4D", siteID = "CFD"))
  Global <- readRDS(file.path(Root, "data", "SSMTable.Rds"))
  expect_identical(attr(Global, "oqt")[c("producer", "units", "keyRule", "selection", "engine")],
                   c(list(producer = "ssm / aggregateSSM.R"), Meta[c("units", "keyRule", "selection", "engine")]))
  # An index that fails stops the step before it publishes the leaves of the
  # recipe (BUG-AUDIT-09).
  Before <- treeDigest(Root)
  expect_error(testthat::with_mocked_bindings(
    indexSourceModel = function(sourceTree, sites) stop("ssm_index.py failed for ", sourceTree),
    .resolveHazardlibPython = function() "/opt/hazardlib/python",
    .package = "esteva", suppressMessages(processProject(Contract, root = Root, steps = "ssm"))),
    "^ssm cell M2V4D \\(.*M2V4D[.]json\\): ssm_index.py failed")
  expect_identical(treeDigest(Root), Before)
})

test_that("the ssm step publishes the uncertainty assignment of the source index (BUG-AUDIT-10)", {
  skip_on_cran()
  skip_if(!hasHazardlib(), "no interpreter with OpenQuake hazardlib")
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Tree <- writeUncertaintyTree(file.path(Root, "ssm"))
  dir.create(file.path(Root, "sites"))
  dir.create(file.path(Root, "calcs", "classical"), recursive = TRUE)
  jsonlite::write_json(list(siteID = "S", lon = 0.5, lat = 0), file.path(Root, "sites", "S.json"), auto_unbox = TRUE)
  jsonlite::write_json(list(modelID = "M", ssmDir = Tree, ssmFile = "ssmLT.xml"),
                       file.path(Root, "calcs", "classical", "M.json"), auto_unbox = TRUE)
  suppressMessages(processProject(writeContract(Root), root = Root, steps = "ssm"))
  Leaf <- readRDS(file.path(Root, "data", "ssm", "M", "S", "SSMTable.Rds"))
  # Source A, with an a/b set of its own, keeps only that set; B keeps the
  # Mmax set without applyToSources: the assignment of the reference products, which the
  # owner has not ruled on.
  expect_identical(Leaf[order(providerID), .(providerID, mmaxLTType, mmaxLTValues, abLTType, abLTValues)],
                   data.table(providerID = c("A", "B"), mmaxLTType = c(NA, "maxMagGRRelative"),
                              mmaxLTValues = c(NA, "-0.2|0.2"), abLTType = c("abGRAbsolute", NA),
                              abLTValues = c("3.1|1.0|2.9|0.9", NA)))
})

writeTables <- function(root, tables) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  for (Name in names(tables)) saveRDS(tables[[Name]], file.path(root, paste0(Name, ".Rds")))
  root
}

test_that("deq writes the same table as buildDEQTable and keeps failures out of the tree", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  UHS <- readRDS(system.file("extdata", "deq.rds", package = "esteva"))
  Data <- writeTables(file.path(Root, "data"), list(UHSTable = UHS))

  Contract <- writeContract(Root)
  Planned <- suppressMessages(processProject(Contract, root = Root, steps = "deq", dryRun = TRUE))
  expect_identical(unique(Planned$step), "deq")
  expect_false(file.exists(file.path(Data, "DEQTable.Rds")))
  expect_message(Effects <- processProject(Contract, root = Root, steps = "deq"),
                 "deq: writes .*DEQTable[.]Rds \\(456 rows\\)")
  expect_identical(unique(Effects$step), "deq")
  expect_equal(readRDS(file.path(Data, "DEQTable.Rds")), buildDEQTable(UHS))

  # ANCOLD/CDA criteria need every design/oq/site triad and every return
  # period; a deq that fails with nothing else published is the original error.
  Triad <- writeTables(file.path(Root, "triad"),
    list(UHSTable = UHS[!(branch == "design-mixture" & TR == 200 & Tn == 0)]))
  expect_error(suppressMessages(processProject(writeContract(Root, dirs = c(data = Triad)), root = Root,
                                              steps = "deq")),
               "does not contain one complete design/oq/site triad")
  expect_false(file.exists(file.path(Triad, "DEQTable.Rds")))
  Coverage <- writeTables(file.path(Root, "coverage"), list(UHSTable = UHS[!(TR == 200 & Tn == 0)]))
  expect_error(suppressMessages(processProject(writeContract(Root, dirs = c(data = Coverage)), root = Root,
                                              steps = "deq")),
               "missing required DEQ return-period coverage")

  expect_error(processProject(writeContract(Root, dirs = c(data = file.path(Root, "absent"))),
                              root = Root, steps = "deq"), "Missing .*UHSTable.Rds")
  expect_error(processProject(Contract, root = Root, steps = "ts"), "Unknown processing step: ts")
})

test_that("mcer runs after a missing-input check and before deq", {
  skip_if_not_installed("newmark")
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Fixture <- makeMCERFixture()
  Data <- writeTables(file.path(Root, "data"),
    list(UHSTable = Fixture$uhs, MCETable = Fixture$mce))
  Contract <- writeContract(Root)
  expect_error(processProject(Contract, root = Root, steps = "mcer"), "Missing .*ScenarioTable.Rds")
  saveRDS(Fixture$scenario, file.path(Data, "ScenarioTable.Rds"))

  # deq runs after mcer, which published, and the UHS of the fixture is not
  # one deq takes: the run ends as a partial publication that did not stop.
  Messages <- character()
  Error <- tryCatch(withCallingHandlers(processProject(Contract, root = Root, steps = c("deq", "mcer")),
                                        message = function(m) {
                                          Messages <<- c(Messages, conditionMessage(m))
                                          invokeRestart("muffleMessage")
                                        }), error = identity)
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(Error$failed, "deq")
  expect_false(Error$stopped)
  expect_identical(unique(Error$effects$step), "mcer")
  expect_lt(min(grep("^mcer: ", Messages)), min(grep("^deq failed: ", Messages)))
  expect_equal(readRDS(file.path(Data, "ASCETable.Rds")),
               buildASCETable(UHS = Fixture$uhs, MCE = Fixture$mce, scenario = Fixture$scenario))
})

test_that("mcer publishes ASCETable alone and leaves the UHS, MCE and DEQ tables as they were", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Fixture <- makeMCERFixture()
  DEQTable <- buildDEQTable(UHS = readRDS(system.file("extdata", "deq.rds", package = "esteva")))
  Data <- writeTables(file.path(Root, "data"), list(UHSTable = Fixture$uhs, MCETable = Fixture$mce,
                                                     ScenarioTable = Fixture$scenario, DEQTable = DEQTable))
  Contract <- writeContract(Root)
  Before <- treeDigest(Data)
  Effects <- suppressMessages(processProject(Contract, root = Root, steps = "mcer"))
  expect_identical(Effects$product, "ASCETable")
  expect_identical(treeDigest(Data)[names(Before)], Before)
})

test_that("rmw discovers cells, requires their Mag_Dist export and plans without writing", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  dir.create(Root, recursive = TRUE, showWarnings = FALSE)
  Root <- normalizePath(Root, winslash = "/")
  Output <- file.path(Root, "output")
  Contract <- writeContract(Root, dirs = c(output = Output, disagg = file.path(Root, "disagg"), data = Root),
                            TR.gmdp = TR.gmdp)
  expect_error(processProject(Contract, root = Root, steps = "rmw"), "Directory not found")
  for (Site in c("A", "B")) dir.create(file.path(Output, "disaggregation", "M", Site), recursive = TRUE)
  expect_error(processProject(Contract, root = Root, steps = "rmw", modelID = "OTHER"),
               "No matching disagg output cells")
  file.copy(file.path(SABP0.fixture, "disaggregation", "disagg_mag_dist.SABP0.caldera.zip"),
            file.path(Output, "disaggregation", "M", "A", "disagg_mag_dist.M.A.zip"))
  Before <- treeDigest(Root)
  expect_error(processProject(Contract, root = Root, steps = "rmw", dryRun = TRUE),
               paste0("Missing Mag_Dist export for rmw: ",
                      file.path(Output, "disaggregation", "M", "B", "disagg_mag_dist.*.zip")),
               fixed = TRUE)
  expect_error(processProject(Contract, root = Root, steps = "rmw"), "Missing Mag_Dist export for rmw")
  expect_identical(treeDigest(Root), Before)
  # VS30 does not select the cells of rmw.
  Effects <- suppressMessages(processProject(Contract, root = Root, steps = "rmw", siteID = "A", VS30 = "999",
                                             dryRun = TRUE))
  expect_identical(unique(Effects$step), "rmw")
  Effects <- suppressMessages(processProject(Contract, root = Root, steps = "rmw", siteID = "A", dryRun = TRUE))
  expect_identical(Effects$path, c("disagg/M/A/RMwTable.Rds", "RMwTable.Rds"))
  expect_identical(treeDigest(Root), Before)
})

test_that("rmw publishes the leaf of buildRMwTable with the investigation time of the exports", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = character())
  suppressMessages(processProject(Contract, root = Root, steps = "rmw"))
  Cell <- file.path(SABP0.fixture, "disaggregation")
  IT <- unique(suppressMessages(readHazardCurves(Cell))$IT)
  Expected <- suppressMessages(buildRMwTable(readDisaggregation(Cell, IT = IT), IT = IT, modelID = "SABP0",
                                             siteID = "caldera", VS30 = 760L, TR = TR.gmdp))
  Leaf <- readRDS(file.path(Root, "disagg", "SABP0", "caldera", "RMwTable.Rds"))
  expect_equal(Leaf, Expected)
  expect_identical(typeof(Leaf$Vs30), "integer")
  Global <- readRDS(file.path(Root, "data", "RMwTable.Rds"))
  expect_equal(Global, setcolorder(copy(Expected), esteva:::COLS.RMw))

  # The investigation time comes from the header of any export of the cell;
  # the PGA curve is not needed.
  Only <- file.path(Root, "only")
  dir.create(Only)
  file.copy(file.path(Cell, "disagg_mag_dist.SABP0.caldera.zip"), Only)
  expect_equal(esteva:::.readInvestigationTime(Only), IT)
  expect_error(esteva:::.readInvestigationTime(file.path(Root, "data")), "No export in .* declares investigation_time")
  Stage <- file.path(Root, "stage")
  dir.create(Stage)
  writeLines(c("#,\"generated_by='OpenQuake engine', investigation_time=50.0, imt='PGA'\"", "lon,lat"),
             file.path(Stage, "hazard_curve-mean-PGA_1.csv"))
  Previous <- setwd(Stage)
  utils::zip("hazard_curves.M.S.zip", "hazard_curve-mean-PGA_1.csv", flags = "-q")
  setwd(Previous)
  file.copy(file.path(Stage, "hazard_curves.M.S.zip"), Only)
  expect_error(esteva:::.readInvestigationTime(Only), "declare several investigation times: 1, 50")
})

test_that("rmw assembles the parts of a disaggregation as its whole export, whatever their order (checks 2 and 4)", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = character())
  suppressMessages(processProject(Contract, root = Root, steps = "rmw"))
  Leaf <- file.path(Root, "disagg", "SABP0", "caldera", "RMwTable.Rds")
  Whole <- readRDS(Leaf)
  Global <- readRDS(file.path(Root, "data", "RMwTable.Rds"))
  # The cell as extract publishes the parts, one per probability of the recipe.
  Cell <- file.path(Root, "output", "disaggregation", "SABP0", "caldera")
  unlink(list.files(Cell, full.names = TRUE))
  Parts <- writeDisaggregationParts(Cell)
  writeDisaggregationRecipe(Root)
  unlink(c(Leaf, file.path(Root, "data", "RMwTable.Rds")))
  suppressMessages(processProject(Contract, root = Root, steps = "rmw"))
  expect_equal(readRDS(Leaf), Whole)
  expect_equal(readRDS(file.path(Root, "data", "RMwTable.Rds")), Global)
  Native <- suppressMessages(esteva:::.readDisaggregationParts(Parts, POEs = SABP0.POEs, IT = 1, VS30 = "760"))
  expect_equal(suppressMessages(esteva:::.readDisaggregationParts(rev(Parts), POEs = SABP0.POEs, IT = 1, VS30 = "760")),
               Native)
  # Without a level inside the requested return periods the contributions
  # still normalize: coverage is the recipe's list exactly, in both directions.
  expect_no_error(suppressMessages(buildRMwTable(Native[POE != 5e-4], IT = 1, "SABP0", "caldera", 760L, TR.gmdp)))
  writeDisaggregationRecipe(Root, POEs = c(SABP0.POEs, "0.0003"))
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "rmw", dryRun = TRUE)),
               "rmw cell SABP0/caldera .*the parts do not cover the probabilities of the recipe; missing: 0[.]0003$")
  writeDisaggregationRecipe(Root, POEs = setdiff(SABP0.POEs, "0.0005"))
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "rmw", dryRun = TRUE)),
               "the parts do not cover the probabilities of the recipe; not in the recipe: 0[.]0005$")
  # A cell that holds a whole export beside its parts stops when rmw is planned.
  file.copy(file.path(SABP0.fixture, "disaggregation", "disagg_mag_dist.SABP0.caldera.zip"), Cell)
  expect_error(processProject(Contract, root = Root, steps = "rmw", dryRun = TRUE),
               "caldera holds the export of a whole disaggregation \\(disagg_mag_dist[.]SABP0[.]caldera[.]zip\\) and parts")
  unlink(file.path(Cell, "disagg_mag_dist.SABP0.caldera.zip"))
  unlink(list.files(Parts[["0.001"]], pattern = "[.]zip$", full.names = TRUE))
  expect_error(processProject(Contract, root = Root, steps = "rmw", dryRun = TRUE),
               paste0("Missing Mag_Dist export for rmw: ", normalizePath(Parts[["0.001"]], winslash = "/"),
                      "/disagg_mag_dist.*.zip"), fixed = TRUE)
})

test_that("a dry run of rmw checks TR.gmdp against the exported levels without writing", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = character(), TR.gmdp = c(TR.gmdp, 50000))
  Before <- treeDigest(Root)
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "rmw", dryRun = TRUE)),
               "rmw cell SABP0/caldera .*coverage does not include all requested TR levels; missing: 50000")
  expect_identical(treeDigest(Root), Before)
})

test_that("the global RMwTable takes normalized leaves only", {
  Root <- tempfile("process-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Disagg <- file.path(Root, "disagg")
  dir.create(file.path(Disagg, "M", "S"), recursive = TRUE)
  Leaf <- CJ(imt = "PGA", Mw = c(6, 7), R = c(10, 50), Tn = 0, IT = 50, SID = "S", Vs30 = 760,
             SM = "M", TR = c(475, 2475), ID = "M", siteID = "S")
  Leaf[, p := 0.25]
  setkey(Leaf, NULL)
  saveRDS(Leaf, file.path(Disagg, "M", "S", "RMwTable.Rds"))
  Global <- esteva:::.assembleRMwTable(Disagg, list())
  expect_equal(Global, setcolorder(copy(Leaf), esteva:::COLS.RMw))
  # A level that holds only zeros stays.
  saveRDS(copy(Leaf)[TR == 475, p := 0], file.path(Disagg, "M", "S", "RMwTable.Rds"))
  expect_equal(suppressMessages(esteva:::.assembleRMwTable(Disagg, list()))[TR == 475, unique(p)], 0)
  # A sum other than one, missing or negative is not a normalized contribution.
  for (Bad in list(copy(Leaf)[, p := 0.5], copy(Leaf)[1L, p := NA], copy(Leaf)[TR == 475, p := -0.25])) {
    saveRDS(Bad, file.path(Disagg, "M", "S", "RMwTable.Rds"))
    expect_error(suppressMessages(esteva:::.assembleRMwTable(Disagg, list())), "not a normalized contribution")
  }
  saveRDS(Leaf[, !"SM"], file.path(Disagg, "M", "S", "RMwTable.Rds"))
  expect_error(suppressMessages(esteva:::.assembleRMwTable(Disagg, list())), "Invalid table schema")
})
