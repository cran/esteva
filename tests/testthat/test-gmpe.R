library(data.table)

test_that("gmpe plans its recipes on a dry run and honors the model filter", {
  skip_on_os("windows")
  Root <- tempfile("gmpe-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Previous <- setwd(Root)
  on.exit(setwd(Previous), add = TRUE)
  Contract <- writeContract(Root)

  expect_error(processProject(Contract, root = Root, steps = "gmpe"), "No matching calc JSONs under calcs/gmpe")
  dir.create("calcs/gmpe", recursive = TRUE)
  jsonlite::write_json(list(modelID = "A"), "calcs/gmpe/A.json", auto_unbox = TRUE)
  jsonlite::write_json(list(modelID = "B"), "calcs/gmpe/B.json", auto_unbox = TRUE)

  # A dry run evaluates every selected recipe as the run does: recipes
  # without their mechanism fail, each one named, before any write.
  Cells <- function(...) {
    Messages <- character()
    tryCatch(withCallingHandlers(processProject(Contract, root = Root, steps = "gmpe", dryRun = TRUE, ...),
                                 message = function(m) {
                                   Messages <<- c(Messages, conditionMessage(m))
                                   invokeRestart("muffleMessage")
                                 }), error = function(e) NULL)
    sub(" .*", "", sub("^gmpe cell ", "", grep("^gmpe cell ", Messages, value = TRUE)))
  }
  expect_identical(Cells(), c("A", "B"))
  expect_identical(Cells(modelID = "B"), "B")
  expect_false(dir.exists("data"))
})

test_that("gmpe records a failed step and lets the remaining steps run", {
  skip_on_os("windows")
  Root <- tempfile("gmpe-fail-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Previous <- setwd(Root)
  on.exit(setwd(Previous), add = TRUE)
  Old <- Sys.getenv("ESTEVA_PYTHON", unset = NA)
  on.exit(if (is.na(Old)) Sys.unsetenv("ESTEVA_PYTHON") else Sys.setenv(ESTEVA_PYTHON = Old),
          add = TRUE)

  dir.create("calcs/gmpe", recursive = TRUE)
  jsonlite::write_json(list(modelID = "A"), "calcs/gmpe/A.json", auto_unbox = TRUE)
  dir.create("data")
  saveRDS(readRDS(system.file("extdata", "deq.rds", package = "esteva")),
          file.path("data", "UHSTable.Rds"))
  Contract <- writeContract(Root)

  # /bin/false carries no hazardlib; gmpe is reported, deq still produces.
  Sys.setenv(ESTEVA_PYTHON = "/bin/false")
  expect_message(Error <- tryCatch(processProject(Contract, root = Root, steps = c("gmpe", "deq")), error = identity),
                 "gmpe failed")
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(Error$failed, "gmpe")
  expect_false(Error$stopped)
  expect_identical(unique(Error$effects$step), "deq")
  expect_false(file.exists("data/GMPETable.Rds"))
  expect_true(file.exists("data/DEQTable.Rds"))
})
