library(data.table)

test_that("the listing holds the files that processProject published, in the order of the steps", {
  Root <- tempfile("products-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root)
  dir.create(file.path(Root, "data"))
  Empty <- listProjectTables(Contract, root = Root)
  expect_identical(names(Empty), c("table", "step", "modelID", "siteID", "Vs30", "path", "bytes", "rows", "columns",
                                   "key", "date"))
  expect_identical(nrow(Empty), 0L)

  Effects <- suppressMessages(processProject(Contract, root = Root, steps = c("aep", "rmw")))
  # Files that are not at a destination of a step are not products.
  writeLines("foreign", file.path(Root, "uhs", "UHSTable.Rds"))
  writeLines("foreign", file.path(Root, "data", "AEPTable.csv"))
  dir.create(file.path(Root, "uhs", "SABP0", "1pit", "760"), recursive = TRUE)
  saveRDS(data.table(x = 1), file.path(Root, "uhs", "SABP0", "1pit", "760", "UHSTable.Rds"))
  Listing <- listProjectTables(Contract, root = Root)
  expect_identical(Listing$path, c("uhs/SABP0/caldera/270/AEPTable.Rds", "uhs/SABP0/caldera/270/UHSTable.Rds",
                                   "uhs/SABP0/caldera/760/AEPTable.Rds", "uhs/SABP0/caldera/760/UHSTable.Rds",
                                   "uhs/SABP0/caldera/UHSRock.Rds", "data/AEPTable.Rds",
                                   "disagg/SABP0/caldera/RMwTable.Rds", "data/RMwTable.Rds"))
  expect_setequal(Listing$path, Effects$path)
  Record <- Effects[match(Listing$path, Effects$path)]
  expect_identical(Listing[, .(step, modelID, siteID, Vs30, table, rows)], Record[, .(step, modelID, siteID, Vs30,
                                                                                       table = product, rows)])
  expect_equal(Listing$bytes, file.size(file.path(Root, Listing$path)))
  expect_identical(Listing$columns[[6L]], names(readRDS(file.path(Root, "data", "AEPTable.Rds"))))
  expect_identical(Listing$key, rep(list(character()), 8L))
  expect_s3_class(Listing$date, "POSIXct")

  # A product file that holds no table stops the listing naming it.
  writeLines("not a table", file.path(Root, "data", "RMwTable.Rds"))
  expect_error(listProjectTables(Contract, root = Root), "could not read .*data/RMwTable[.]Rds")
  saveRDS(list(a = 1), file.path(Root, "data", "RMwTable.Rds"))
  expect_error(listProjectTables(Contract, root = Root), "data/RMwTable[.]Rds does not hold a table")
})

test_that("the listing names the composed leaves with the .site suffix of their site", {
  skip_if_not_installed("newmark")
  Root <- tempfile("products-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Contract <- writeProcessProject(Root, classical = "760", disaggregation = FALSE)
  suppressMessages(processProject(Contract, root = Root, steps = c("aep", "uhs")))
  Listing <- listProjectTables(Contract, root = Root)
  expect_identical(Listing[step == "uhs", .(table, siteID, Vs30, path)],
                   data.table(table = c("UHSTable", "UHSRock", "UHSTable"), siteID = c("caldera.site", NA, NA),
                              Vs30 = c("760", NA, NA),
                              path = c("uhs/SABP0/caldera.site/760/UHSTable.Rds", "data/UHSRock.Rds",
                                       "data/UHSTable.Rds")))
  expect_identical(Listing[path == "data/AEPTable.Rds", step], "aep")
})
