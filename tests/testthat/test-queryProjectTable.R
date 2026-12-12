library(data.table)

test_that("a query selects one product file, filters its rows and selects its columns", {
  Root <- tempfile("query-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root)
  suppressMessages(processProject(Contract, root = Root, steps = c("aep", "rmw")))
  query <- function(...) queryProjectTable(Contract, root = Root, ...)

  Global <- readRDS(file.path(Root, "data", "AEPTable.Rds"))
  expect_equal(as.data.frame(query(table = "AEPTable", modelID = NULL, siteID = NULL, VS30 = NULL, where = list(),
                                   columns = NULL)),
               as.data.frame(Global))
  Leaf <- readRDS(file.path(Root, "uhs", "SABP0", "caldera", "760", "UHSTable.Rds"))
  expect_equal(as.data.frame(query(table = "UHSTable", modelID = "SABP0", siteID = "caldera", VS30 = "760",
                                   where = list(p = c("mean", "0.16"), TR = "1000"), columns = c("p", "Tn", "SaF"))),
               as.data.frame(Leaf[p %in% c("mean", "0.16") & TR == 1000, .(p, Tn, SaF)]))
  Rock <- readRDS(file.path(Root, "uhs", "SABP0", "caldera", "UHSRock.Rds"))
  expect_identical(nrow(query(table = "UHSRock", modelID = "SABP0", siteID = "caldera", VS30 = NULL, where = list(),
                              columns = NULL)), nrow(Rock))

  # The 17 significant digits of a stored value select it.
  Value <- Global$Sa[[7L]]
  Selected <- query(table = "AEPTable", modelID = NULL, siteID = NULL, VS30 = NULL,
                    where = list(Sa = format(Value, digits = 17L)), columns = "Sa")
  expect_true(nrow(Selected) > 0L && all(Selected$Sa == Value))

  expect_error(query(table = "Bogus", modelID = NULL, siteID = NULL, VS30 = NULL, where = list(), columns = NULL),
               "unknown table Bogus")
  expect_error(query(table = "UHSTable", modelID = "SABP0", siteID = "caldera", VS30 = "999", where = list(),
                     columns = NULL),
               "no product file of UHSTable with modelID = SABP0, siteID = caldera, VS30 = 999")
  expect_error(query(table = "UHSTable", modelID = NULL, siteID = NULL, VS30 = NULL, where = list(), columns = NULL),
               "no product file of UHSTable")
  expect_error(query(table = "AEPTable", modelID = NULL, siteID = NULL, VS30 = NULL, where = list(bogus = "1"),
                     columns = NULL), "data/AEPTable[.]Rds has no column bogus")
  expect_error(query(table = "AEPTable", modelID = NULL, siteID = NULL, VS30 = NULL, where = list(TR = "1001"),
                     columns = NULL), "where.TR gives values that column TR of data/AEPTable[.]Rds never takes: 1001")
  expect_error(query(table = "AEPTable", modelID = NULL, siteID = NULL, VS30 = NULL, where = list(TR = "1e"),
                     columns = NULL), "where.TR gives text that is not a number")
  expect_error(query(table = "AEPTable", modelID = NULL, siteID = NULL, VS30 = NULL, where = list("1000"),
                     columns = NULL), "where must be a list of non-empty character vectors named by distinct columns")
  expect_error(query(table = "AEPTable", modelID = 1, siteID = NULL, VS30 = NULL, where = list(), columns = NULL),
               "modelID must be NULL or one directory name")
})

test_that("the values of a query are those of readRDS after the JSON transport of 17 digits", {
  Root <- tempfile("query-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root)
  suppressMessages(processProject(Contract, root = Root, steps = c("aep", "rmw")))
  Cases <- list(list(table = "AEPTable", path = "data/AEPTable.Rds"),
                list(table = "RMwTable", path = "data/RMwTable.Rds"),
                list(table = "UHSRock", modelID = "SABP0", siteID = "caldera", path = "uhs/SABP0/caldera/UHSRock.Rds"),
                list(table = "UHSTable", modelID = "SABP0", siteID = "caldera", VS30 = "270",
                     path = "uhs/SABP0/caldera/270/UHSTable.Rds"))
  for (Row in Cases) {
    Result <- queryProjectTable(Contract, root = Root, table = Row$table, modelID = Row$modelID, siteID = Row$siteID,
                                VS30 = Row$VS30, where = list(), columns = NULL)
    Stored <- readRDS(file.path(Root, Row$path))
    Back <- jsonlite::fromJSON(jsonlite::toJSON(Result, digits = I(17L), na = "null"))
    expect_identical(names(Back), names(Stored), label = Row$table)
    for (Name in names(Stored)) {
      if (is.numeric(Stored[[Name]])) {
        expect_identical(as.numeric(Back[[Name]]), as.numeric(Stored[[Name]]), label = paste(Row$table, Name))
      } else {
        expect_identical(Back[[Name]], Stored[[Name]], label = paste(Row$table, Name))
      }
    }
  }
})
