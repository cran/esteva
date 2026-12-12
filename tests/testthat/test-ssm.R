library(data.table)

ssmLeaf <- function(model, site) {
  Sources <- data.frame(sourceID = "A:1", sourceName = "A", maxMag = 6)
  Distances <- data.frame(sourceID = "A:1", siteID = site, hostKind = "zone",
                          Rjb = 0, Rrup = 10, distMethod = "example")
  buildSSMTable(sources = Sources, distances = Distances, modelID = model, siteID = site)
}

test_that("ssm checks its inputs when it is planned, builds its leaves on a dry run and stays fatal", {
  skip_on_os("windows")
  Root <- tempfile("ssm-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Previous <- setwd(Root)
  on.exit(setwd(Previous), add = TRUE)
  Old <- Sys.getenv("ESTEVA_PYTHON", unset = NA)
  on.exit(if (is.na(Old)) Sys.unsetenv("ESTEVA_PYTHON") else Sys.setenv(ESTEVA_PYTHON = Old),
          add = TRUE)
  Contract <- writeContract(Root)

  expect_error(processProject(Contract, root = Root, steps = "ssm"), "Sites directory not found: sites")
  dir.create("sites")
  expect_error(processProject(Contract, root = Root, steps = "ssm"), "No matching calc JSONs under calcs/classical")
  dir.create("calcs/classical", recursive = TRUE)
  jsonlite::write_json(list(modelID = "M"), "calcs/classical/M.json", auto_unbox = TRUE)
  expect_error(processProject(Contract, root = Root, steps = "ssm"), "No matching site JSON under sites")
  jsonlite::write_json(list(siteID = "S", lon = -70.5, lat = -33.4), "sites/S.json",
                       auto_unbox = TRUE, digits = NA)

  # A dry run builds the leaves as the run does, so a recipe without its
  # source model stops it before any write.
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "ssm", dryRun = TRUE)),
               "^ssm cell M \\(calcs/classical/M[.]json\\): Calc spec has no ssmDir/ssmFile")
  dir.create("ssm")
  jsonlite::write_json(list(modelID = "M", ssmDir = file.path(Root, "ssm"), ssmFile = "ssmLT.xml"),
                       "calcs/classical/M.json", auto_unbox = TRUE)

  # Production is fatal: the step stops the run instead of recording a failure.
  # /bin/false fails as a command, which system2() also warns about.
  Sys.setenv(ESTEVA_PYTHON = "/bin/false")
  expect_error(suppressWarnings(suppressMessages(processProject(Contract, root = Root, steps = "ssm", dryRun = TRUE))),
               "hazardlib is unavailable")
  expect_error(suppressWarnings(suppressMessages(processProject(Contract, root = Root, steps = c("ssm", "deq")))),
               "hazardlib is unavailable")
  expect_false(dir.exists("data"))
})

test_that("ssm and gmpe read their specs from the contract's calcs and sites directories", {
  skip_on_os("windows")
  Root <- tempfile("specs-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")
  Contract <- writeContract(Root, dirs = c(calcs = "oq/calcs", sites = "oq/sites"))
  expect_error(processProject(Contract, root = Root, steps = "ssm"),
               paste0("Sites directory not found: ", Project, "/oq/sites"), fixed = TRUE)
  for (Mode in c("classical", "gmpe")) {
    dir.create(file.path(Root, "oq", "calcs", Mode), recursive = TRUE)
    jsonlite::write_json(list(modelID = "M"), file.path(Root, "oq", "calcs", Mode, "M.json"),
                         auto_unbox = TRUE)
  }
  dir.create(file.path(Root, "oq", "sites"))
  jsonlite::write_json(list(lon = -70.5, lat = -33.4), file.path(Root, "oq", "sites", "S.json"),
                       auto_unbox = TRUE, digits = NA)

  # The working directory is not the project root, and nothing is read from
  # it: each recipe is read where the contract puts it.
  Messages <- character()
  Error <- tryCatch(withCallingHandlers(processProject(Contract, root = Root, steps = "gmpe", dryRun = TRUE),
                                        message = function(m) {
                                          Messages <<- c(Messages, conditionMessage(m))
                                          invokeRestart("muffleMessage")
                                        }), error = identity)
  expect_true(any(startsWith(Messages, paste0("gmpe cell M (", Project, "/oq/calcs/gmpe/M.json): GMPE recipe"))))
  expect_match(conditionMessage(Error), "^1 of 1 cell\\(s\\) failed$")
  expect_error(suppressMessages(processProject(Contract, root = Root, steps = "ssm", dryRun = TRUE)),
               paste0("ssm cell M (", Project, "/oq/calcs/classical/M.json): Calc spec has no ssmDir/ssmFile"),
               fixed = TRUE)
})

test_that("readSSMSites enforces identity and coordinates", {
  Root <- tempfile("ssm-sites-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Sites <- file.path(Root, "sites")
  dir.create(Sites)
  expect_error(esteva:::.readSSMSites(Sites, character()), "No matching site JSON")
  jsonlite::write_json(list(siteID = "OTHER", lon = 1, lat = 2),
                       file.path(Sites, "S.json"), auto_unbox = TRUE)
  expect_error(esteva:::.readSSMSites(Sites, character()), "identity does not match")
  jsonlite::write_json(list(siteID = "S"), file.path(Sites, "S.json"), auto_unbox = TRUE)
  expect_error(esteva:::.readSSMSites(Sites, character()), "has no lon/lat")
  jsonlite::write_json(list(lon = -70.5, lat = -33.4), file.path(Sites, "S.json"),
                       auto_unbox = TRUE, digits = NA)
  OUT <- esteva:::.readSSMSites(Sites, character())
  expect_identical(OUT$siteID, "S")
  expect_error(esteva:::.readSSMSites(Sites, "ELSEWHERE"), "No matching site JSON")
})

test_that("the global SSMTable assembles the validated leaves alone", {
  Root <- tempfile("ssm-agg-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  SSM <- file.path(Root, "data", "ssm")
  expect_error(esteva:::.assembleSSMTable(SSM, list()), "No SSM site products")

  Leaf.A <- ssmLeaf("M", "A")
  Leaf.B <- ssmLeaf("M", "B")
  Meta <- esteva:::.buildTableMetadata(
    producer = "ssm / runSSM.R", units = c(Rjb = "km", Rrup = "km"),
    keyRule = "k", selection = "s", engine = "e", inputs = "i")
  for (Site in c("A", "B")) dir.create(file.path(SSM, "M", Site), recursive = TRUE, showWarnings = FALSE)
  esteva:::.writeTable(Leaf.A, file.path(SSM, "M", "A", "SSMTable.Rds"), meta = Meta)
  Global <- esteva:::.assembleSSMTable(SSM, setNames(list(Leaf.B), file.path(SSM, "M", "B", "SSMTable.Rds")))
  expect_identical(Global$tables$SSMTable$siteID, c("A", "B"))
  expect_null(Global$metas$SSMTable)
  esteva:::.writeTable(Leaf.B, file.path(SSM, "M", "B", "SSMTable.Rds"), meta = Meta)
  Global <- esteva:::.assembleSSMTable(SSM, list())
  expect_identical(Global$metas$SSMTable$producer, "ssm / aggregateSSM.R")
  expect_identical(Global$metas$SSMTable[c("units", "keyRule", "selection", "engine")],
                   Meta[c("units", "keyRule", "selection", "engine")])

  # A leaf under a directory that breaks the cell name rule is not read.
  dir.create(file.path(SSM, "M", "1B"), recursive = TRUE, showWarnings = FALSE)
  esteva:::.writeTable(ssmLeaf("M", "1B"), file.path(SSM, "M", "1B", "SSMTable.Rds"), meta = Meta)
  expect_identical(unique(esteva:::.assembleSSMTable(SSM, list())$tables$SSMTable$siteID), c("A", "B"))

  # A leaf whose identity disagrees with its path rejects the assembly.
  esteva:::.writeTable(Leaf.B, file.path(SSM, "M", "A", "SSMTable.Rds"))
  expect_error(esteva:::.assembleSSMTable(SSM, list()), "identity does not match its path")
})
