library(data.table)

CLASSICAL <- file.path(SABP0.fixture, "classical")

test_that("buildAEPTables builds direct leaves with the classical cell schema", {
  Curves <- suppressMessages(readHazardCurves(CLASSICAL))
  Before <- copy(Curves)
  for (Vs in c(760, 270)) {
    Cell <- buildAEPTables(Curves, modelID = "SABP0", siteID = "caldera", VS30 = Vs, TR = rev(TR.gmdp))
    expect_identical(names(Cell), c("UHSTable", "AEPTable", "UHSRock", "calibration"))
    expect_identical(is.null(Cell$UHSRock), Vs != 760)
    expect_identical(names(Cell$UHSTable), COLS.UHS.direct)
    expect_identical(unique(Cell$AEPTable$p), "mean")
    expect_true(esteva:::.checkUHSDirect(Cell$UHSTable))
  }
  expect_identical(Curves, Before)
  # Registered difference D5: one reference predicate, |Vs30 - VREF| <= VREFTOL.
  # The rock mixture is the reference condition: Vs30 and Vref are VREF.
  Rock <- buildAEPTables(Curves, "SABP0", "caldera", VS30 = 760 + 1e-13, TR = TR.gmdp)$UHSRock
  expect_identical(unique(Rock[, c(Vs30, Vref)]), VREF)
  expect_error(buildAEPTables(Curves, "SABP0", "caldera", VS30 = 760, TR = c(100, 1e9)), "exceeds imported curve range")
  expect_error(buildAEPTables(Curves, "SABP0", "caldera", VS30 = 0, TR = TR.gmdp), "VS30 must be one finite positive value")
  expect_error(buildAEPTables(Curves[p != "mean"], "SABP0", "caldera", VS30 = 760, TR = TR.gmdp), "lognormal fit failed")
})

test_that("buildUHSTable builds three-branch spectra with the reference lineage", {
  Fixture <- makeUHSFixture()
  Snapshot <- copy(Fixture)
  for (Vs in c(270, 760)) {
    Cell <- buildUHSTable(Fixture$rock, Fixture[[paste0("direct", Vs)]], modelID = "M", siteID = "S", VS30 = Vs, OQWeight = 0.35)
    expect_identical(names(Cell), c("UHSTable", "siteDelta"))
    expect_true(esteva:::.checkUHSProduct(Cell$UHSTable))
    expect_true(.checkUHSReference(Cell$UHSTable, Fixture$rock))
  }
  expect_identical(Fixture, Snapshot)
  Curves <- suppressMessages(readHazardCurves(CLASSICAL))
  Rock <- buildAEPTables(Curves, "SABP0", "caldera", VS30 = 760, TR = TR.gmdp)$UHSRock
  Direct <- buildAEPTables(Curves, "SABP0", "caldera", VS30 = 270, TR = TR.gmdp)$UHSTable
  Cell <- buildUHSTable(Rock, Direct, modelID = "SABP0", siteID = "caldera", VS30 = 270, OQWeight = 0.5)
  expect_true(esteva:::.checkUHSProduct(Cell$UHSTable))
  expect_error(buildUHSTable(Fixture$rock, Fixture$direct270, "M", "S", 270, OQWeight = 2), "OQWeight")
  expect_error(buildUHSTable(Fixture$rock, Fixture$direct270, "M", "OTHER", 270, OQWeight = 0.5), "does not match")
})

test_that("siteDelta is the change of the accepted refinement order (registered difference D3)", {
  Fixture <- makeUHSFixture()
  Cell <- buildUHSTable(Fixture$rock, Fixture$direct270, "M", "S", VS30 = 270, OQWeight = 0.35)
  Change <- vapply(unique(Fixture$rock$TR), function(x) {
    max(summarizeSiteMixture(Fixture$rock[TR == x, .(Tn, k, muLn, sigmaLn, w)], VS30 = 270, Vref = VREF,
                             nodes = FALSE)$change)
  }, numeric(1L))
  expect_equal(Cell$siteDelta, max(Change))
  expect_equal(buildUHSTable(Fixture$rock, Fixture$direct760, "M", "S", VS30 = 760, OQWeight = 0.35)$siteDelta, 0)
})

test_that("the composed leaf carries the cell velocity as a double (H4-A6)", {
  Fixture <- makeUHSFixture()
  Cell <- buildUHSTable(Fixture$rock, Fixture$direct270, "M", "S", VS30 = 270, OQWeight = 0.35)
  # A caller that types the velocity as an integer, in the argument and in
  # the direct leaf, gets the same leaf.
  Direct <- copy(Fixture$direct270)[, Vs30 := as.integer(Vs30)]
  Integer <- buildUHSTable(Fixture$rock, Direct, "M", "S", VS30 = 270L, OQWeight = 0.35)
  expect_equal(Integer, Cell)
  expect_identical(unname(vapply(Integer$UHSTable[, .(Vs30, Vref)], typeof, "")), c("double", "double"))
})

test_that("buildAEPTables leaves the std curves out and returns its tables without index (A6, A7)", {
  Curves <- suppressMessages(readHazardCurves(CLASSICAL))
  Cell <- buildAEPTables(Curves, "SABP0", "caldera", VS30 = 760, TR = TR.gmdp)
  for (Field in names(Cell)) expect_null(indices(Cell[[Field]]), label = Field)
  # readHazardCurves keeps every std row, whose POE is a standard deviation
  # and whose AEP and TR are missing.
  Std <- Curves[p == "mean"][, `:=`(p = "std", POE = 0.1, AEP = NA_real_, TR = NA_real_)]
  expect_equal(buildAEPTables(rbind(Curves, Std), "SABP0", "caldera", VS30 = 760, TR = TR.gmdp), Cell)
})

test_that("the composed leaf checks the reference identity with the reference predicate (A8)", {
  Fixture <- makeUHSFixture()
  Velocity <- VREF + 1e-13
  Direct <- copy(Fixture$direct760)[, `:=`(Vs30 = Velocity, Vref = Velocity)]
  Product <- buildUHSTable(Fixture$rock, Direct, "M", "S", VS30 = Velocity, OQWeight = 0.35)$UHSTable
  expect_true(.checkUHSProduct(Product))
  # A site branch that is not the identity fails inside the band as at VREF.
  Product[branch == "st20", AF := 1.01]
  expect_error(.checkUHSProduct(Product), "violates the exact Vs30=760 identity bypass")
})

test_that("the rock-reference checks of the UHS leaves read the reference predicate (VREFTOL band)", {
  # The reference products compared Vs30 and Vref of the rock mixture, and Vref of the
  # st20 and design-mixture rows, with VREF exactly.
  Fixture <- makeUHSFixture()
  Expected <- buildUHSTable(Fixture$rock, Fixture$direct270, "M", "S", VS30 = 270, OQWeight = 0.35)
  Rock <- copy(Fixture$rock)[, `:=`(Vs30 = VREF + 5e-13, Vref = VREF + 5e-13)]
  expect_true(.checkUHSRock(Rock))
  expect_equal(buildUHSTable(Rock, Fixture$direct270, "M", "S", VS30 = 270, OQWeight = 0.35), Expected)
  Rock <- copy(Fixture$rock)[, `:=`(Vs30 = VREF + 1e-9, Vref = VREF + 1e-9)]
  expect_error(.checkUHSRock(Rock), "invalid analytic 760-m/s rock lineage")
  expect_error(buildUHSTable(Rock, Fixture$direct270, "M", "S", VS30 = 270, OQWeight = 0.35),
               "invalid analytic 760-m/s rock lineage")
  Messages <- c(st20 = "invalid ST20 lineage", `design-mixture` = "invalid design-mixture lineage")
  for (Branch in names(Messages)) {
    Product <- copy(Expected$UHSTable)[branch == Branch, Vref := Vref + 5e-13]
    expect_true(.checkUHSProduct(Product), label = Branch)
    Product <- copy(Expected$UHSTable)[branch == Branch, Vref := Vref + 1e-9]
    expect_error(.checkUHSProduct(Product), Messages[[Branch]])
  }
})

test_that("the direct cell names its data and the arguments of buildAEPTables in its errors (A9)", {
  Cell <- buildAEPTables(suppressMessages(readHazardCurves(CLASSICAL)), "SABP0", "caldera", VS30 = 760, TR = TR.gmdp)
  expect_error(.buildDirectTables(copy(Cell$UHSTable), copy(Cell$AEPTable), "SABP0", "caldera", VS30 = 760,
                                  TR = TR.gmdp[-1L]),
               "^UHSTable return periods differ from TR$")
  expect_error(.buildDirectTables(copy(Cell$UHSTable), Cell$AEPTable[0L], "SABP0", "caldera", VS30 = 760, TR = TR.gmdp),
               "^AEPTable contains no mean curve$")
})
