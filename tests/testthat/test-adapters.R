library(data.table)

test_that("scenario exports preserve branch and analytic identities", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeScenarioFixture(Root)
  Product <- buildScenarioTables(readScenarioExports(Root), modelID = "S1", siteID = "S", VS30 = 760)
  expect_identical(Product$ScenarioTable$ID, "S1")
  expect_identical(Product$ScenarioTable$TRT, "SCC")
  expect_equal(Product$ScenarioTable$Mw, 6)
  expect_identical(unique(Product$MCEBranchTable$siteID), "S")
  expect_identical(names(Product$UHSTable), COLS.MCE)
  expect_identical(nrow(Product$ScenarioQuantileTable), 1024L)
  Gmm <- fread(file.path(Root, "gmm_stats.csv"))
  expect_equal(Product$UHSTable[p == "mean", Sa], exp(Gmm$mea + Gmm$sig^2/2))
  unlink(file.path(Root, "gmm_stats.csv"))
  expect_error(readScenarioExports(Root), "gmm_stats.csv not found")
})

test_that("realizations exports keep one row per realization when the label spans lines", {
  Rlz <- esteva:::.readOQRealizations(test_path("fixtures", "realizations_66.nbcc-20261015.csv"))
  expect_identical(names(Rlz), c("rlz_id", "branch_path", "weight"))
  expect_identical(nrow(Rlz), 16L)
  expect_identical(class(Rlz$rlz_id), "integer")
  expect_identical(class(Rlz$branch_path), "character")
  expect_identical(class(Rlz$weight), "numeric")
  expect_equal(sum(Rlz$weight), 1)
  expect_identical(uniqueN(Rlz$branch_path), 16L)
  expect_identical(Rlz$branch_path[[1L]], "[CanadaSHM6_StableCrust_NGAEast]\nsubmodel = \"\"01\"\"")
  # A one-line export reads exactly as the generic export reader reads it.
  Old <- test_path("fixtures", "realizations_22.general-trees-20260922.csv")
  expect_equal(esteva:::.readOQRealizations(Old), esteva:::.readOQCSV(Old))
})

test_that("a scenario cell with parametrized GSIM labels keeps every branch", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeScenarioFixture(Root)
  # One event per realization of the real NBCC export (16 realizations).
  fwrite(data.table(event_id = 0:15, custom_site_id = "S", gmv_PGA = .2), file.path(Root, "gmf-data_1.csv"))
  fwrite(data.table(event_id = 0:15, rup_id = 0L, rlz_id = 0:15), file.path(Root, "events_1.csv"))
  fwrite(data.table(event_id = 0:15, rlz_id = 0:15, sig_inter_PGA = .3, eps_inter_PGA = 0),
         file.path(Root, "sigma_epsilon_1.csv"))
  file.copy(test_path("fixtures", "realizations_66.nbcc-20261015.csv"), file.path(Root, "realizations_1.csv"),
            overwrite = TRUE)
  Product <- buildScenarioTables(readScenarioExports(Root), modelID = "S1", siteID = "S", VS30 = 760)
  expect_identical(nrow(Product$MCEBranchTable), 16L)
  expect_identical(Product$MCEBranchTable$model[[1L]], "CanadaSHM6_StableCrust_NGAEast\nsubmodel = \"\"01\"\"")
  expect_identical(uniqueN(Product$MCEBranchTable$model), 16L)
  expect_false(anyNA(Product$MCEBranchTable$weight))
  expect_equal(sum(Product$MCEBranchTable$weight), 1)
  expect_identical(Product$ScenarioTable$models.n, 16L)
})

test_that("the generic export reader keeps the NAN token numeric", {
  Root <- tempfile("sigma-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeLines(c("#,,\"generated_by='OpenQuake engine 3.26.2'\"", "event_id,rlz_id,sig_inter_PGA,eps_inter_PGA", "0,0,NAN,NAN"),
             file.path(Root, "sigma_epsilon_1.csv"))
  Sigmas <- esteva:::.readSigmas(Root, calc = "1")
  expect_true(is.nan(Sigmas$sig.inter))
  expect_true(is.nan(Sigmas$eps.inter))
})

test_that("a missing specification is named before anything is packed", {
  Root <- tempfile("pack-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Absent <- file.path(Root, "absent.json")
  expect_error(packOpenQuake(site = Absent, calc = Absent, runDir = file.path(Root, "run"), root = Root, dryRun = TRUE),
               paste0("Specification file not found: ", Absent), fixed = TRUE)
  expect_error(readCalculationSpecification(Absent), paste0("Specification file not found: ", Absent), fixed = TRUE)
  expect_false(dir.exists(file.path(Root, "run")))
})

test_that("DEQ keeps both bound rows and declared fractiles", {
  UHS <- readRDS(system.file("extdata", "deq.rds", package = "esteva"))
  Snapshot <- copy(UHS)
  Product <- buildDEQTable(UHS = UHS)
  expect_identical(UHS, Snapshot)
  expect_identical(nrow(Product), 456L)
  expect_setequal(Product$p, c("mean", "0.50", "0.84"))
  expect_setequal(Product$Bound, c("lower", "upper"))
  expect_error(buildDEQTable(UHS = UHS[p != "0.05"]), "seven quantiles")
})
