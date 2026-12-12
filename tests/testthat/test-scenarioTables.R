library(data.table)

SCENARIO.tables <- c("MCEBranchTable", "UHSRock", "UHSTable", "ScenarioTable", "GmmMixture", "ScenarioQuantileTable")

test_that("buildScenarioTables preserves the reference scenario inputs and table families", {
  skip_on_cran()
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Fixtures <- list(M2V4D = list(cells = m2v4dCells(), site = "CFD"),
                   synthetic = list(cells = syntheticCells(Root), site = "S"))
  for (Name in names(Fixtures)) for (Model in names(Fixtures[[Name]]$cells)) {
    for (Vs in names(Fixtures[[Name]]$cells[[Model]])) {
      Path <- Fixtures[[Name]]$cells[[Model]][[Vs]]
      Exports <- readScenarioExports(Path)
      Before <- copy(Exports)
      Cell <- buildScenarioTables(Exports, modelID = Model, siteID = Fixtures[[Name]]$site, VS30 = as.numeric(Vs))
      expect_identical(Exports, Before)
      expect_identical(names(Cell), SCENARIO.tables)
    }
  }
})

test_that("buildScenarioTables weights the rupture variants and the GMM branches available at each period", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Cell <- buildScenarioTables(readScenarioExports(syntheticCells(Root)$S1$`760`), modelID = "S1", siteID = "S", VS30 = 760)
  Mixture <- Cell$GmmMixture
  # w = v_g / N_R with the branch weights conditioned on the branches present
  # at the period: two variants, A 0.6 and B 0.4 at PGA, A alone at SA(1.0).
  expect_identical(Mixture$k, c("0:[A]", "0:[B]", "1:[A]", "1:[B]", "0:[A]", "1:[A]"))
  expect_equal(Mixture$w, c(0.3, 0.2, 0.3, 0.2, 0.5, 0.5), tolerance = 1e-15)
  expect_equal(Mixture[, sum(w), by = Tn]$V1, c(1, 1), tolerance = 1e-15)
  # The direct leaf is the summary of that mixture at the cell velocity, and
  # its mean is the analytic mean of the mixture.
  expect_equal(Cell$UHSTable[p == "mean", Sa], Mixture[, sum(w / sum(w) * exp(muLn + sigmaLn^2 / 2)), by = Tn]$V1)
  expect_true(all(is.na(Cell$UHSTable$AF)))
  expect_equal(unique(Cell$UHSTable[, .(Vs30, Vref, ID, siteID)]), data.table(Vs30 = 760, Vref = 760, ID = "S1", siteID = "S"))
  # One branch row per event and IMT, identified by the cell; the scenario is
  # its model (AB20).
  expect_identical(nrow(Cell$MCEBranchTable), 8L)
  expect_equal(unique(Cell$MCEBranchTable[, .(modelID, scenarioID, siteID, Vs30, Vref)]),
               data.table(modelID = "S1", scenarioID = "S1", siteID = "S", Vs30 = 760, Vref = 760))
  expect_identical(sort(unique(Cell$MCEBranchTable$model)), c("A", "B"))
  expect_equal(Cell$ScenarioTable[, .(ID, siteID, TRT, Mw, variants.n, models.n)],
               data.table(ID = "S1", siteID = "S", TRT = "ASC", Mw = 6.5, variants.n = 2L, models.n = 2L))
  expect_identical(Cell$ScenarioQuantileTable[, .N, by = Tn]$N, c(GLORDER, GLORDER))
})

test_that("buildScenarioTables identifies the cell with its velocity", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Path <- syntheticCells(Root)$S1$`270`
  Exports <- readScenarioExports(Path)
  # Registered difference: the velocity of the engine site must be the cell
  # velocity (one predicate, .isReferenceVs30); the reference products published the
  # mismatch.
  expect_error(buildScenarioTables(Exports, modelID = "S1", siteID = "S", VS30 = 760),
               "site_model vs30 270 differs from the cell velocity VS30 = 760")
  expect_error(buildScenarioTables(Exports, modelID = "S1", siteID = "S", VS30 = c(270, 760)), "VS30 must be one finite positive velocity")
  Exports$gmm_stats <- NULL
  expect_error(buildScenarioTables(Exports, modelID = "S1", siteID = "S", VS30 = 270), "exports is missing tables: gmm_stats")
})

test_that("buildScenarioTables publishes the cell velocity as a double and reads vs30 by its exact name (H4-A6, H4-A4)", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Exports <- readScenarioExports(syntheticCells(Root)$S1$`270`)
  Cell <- buildScenarioTables(Exports, modelID = "S1", siteID = "S", VS30 = 270)
  # An integer cell velocity gives the same leaves, with double velocities.
  Integer <- buildScenarioTables(Exports, modelID = "S1", siteID = "S", VS30 = 270L)
  expect_equal(Integer, Cell)
  for (Table in c("MCEBranchTable", "UHSRock", "UHSTable", "ScenarioQuantileTable")) {
    expect_identical(unname(vapply(Integer[[Table]][, .(Vs30, Vref)], typeof, "")), c("double", "double"), label = Table)
  }
  # Without vs30, site_model stops naming the column instead of reading
  # vs30measured by partial matching.
  Exports[["site_model"]] <- copy(Exports[["site_model"]])[, vs30 := NULL]
  expect_error(buildScenarioTables(Exports, modelID = "S1", siteID = "S", VS30 = 270), "site_model is missing columns: vs30",
               fixed = TRUE)
})

test_that("a column of an export named like a value of buildScenarioTables does not change the cell", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Exports <- readScenarioExports(syntheticCells(Root)$S2$`270`)
  Cell <- buildScenarioTables(Exports, modelID = "S2", siteID = "S", VS30 = 270)
  for (Table in c("gmf-data", "site_model", "rupture_variants", "rupture_distances", "events")) {
    Exports[[Table]] <- copy(Exports[[Table]])[, `:=`(Velocity = 1, ModelID = "X", SiteID = "Y", modelID = "Z")]
  }
  expect_equal(buildScenarioTables(Exports, modelID = "S2", siteID = "S", VS30 = 270), Cell)
})

test_that("readScenarioExports names a missing export of the cell", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Path <- syntheticCells(Root)$S1$`760`
  unlink(file.path(Path, "rupture_variants.csv"))
  expect_error(readScenarioExports(Path), "rupture_variants.csv not found")
})
