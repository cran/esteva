library(data.table)

# A gmpe recipe under `root` with a one-branch GMM tree for TRT ASC; `vs30`
# NULL leaves the velocity out of the recipe.
writeGMMRecipe <- function(root, rupture = list(rake = 0, strike = 0, dip = 90, msr = "WC1994"),
                           IMTs = NULL, vs30 = 760, name = "G.json") {
  dir.create(file.path(root, "gmm", "ASC"), recursive = TRUE, showWarnings = FALSE)
  writeLines(c(
    '<?xml version="1.0" encoding="utf-8"?>',
    '<nrml xmlns="http://openquake.org/xmlns/nrml/0.5">',
    '  <logicTree logicTreeID="lt1">',
    '    <logicTreeBranchSet uncertaintyType="gmpeModel" branchSetID="bs1" applyToTectonicRegionType="Active Shallow Crust">',
    '      <logicTreeBranch branchID="b1"><uncertaintyModel>BooreEtAl2014</uncertaintyModel><uncertaintyWeight>1.0</uncertaintyWeight></logicTreeBranch>',
    '    </logicTreeBranchSet>',
    '  </logicTree>', '</nrml>'), file.path(root, "gmm", "ASC", "gmmLT_T.xml"))
  Recipe <- list(modelID = "G", mode = "gmpe", gmmDir = file.path(root, "gmm"), TRT = list(ASC = "T"),
                 grid = list(Mw = list(min = 5, max = 5.2, step = 0.1),
                             Repi = list(min = 10, max = 20, n = 2)),
                 dep = 10, rupture = rupture)
  Recipe$vs30 <- vs30
  if (!is.null(IMTs)) Recipe$intensity_measure_types <- IMTs
  FILE <- file.path(root, name)
  jsonlite::write_json(Recipe, FILE, auto_unbox = TRUE, digits = NA)
  FILE
}

test_that("buildGMPETable preserves the AR-M2V4D grid cell identities and schema", {
  # grid-cell.csv: the rows that gmpe_grid.py of the reference products wrote for
  # specs/calcs/gmpe/GMPEASC.json of the frozen AR-M2V4D copy at Mw 6, Repi
  # 5 km and dep 15 km, with the column names of the reference products (weight, mea,
  # sig); GMPETable-cell.rds: the rows of the stored
  # data/hazard/tables/GMPETable.Rds of that copy for the same cell.
  Grid <- fread(test_path("fixtures", "gmpe-M2V4D", "grid-cell.csv"))
  setnames(Grid, c("weight", "mea", "sig"), c("w", "muLn", "sigmaLn"))
  Expected <- readRDS(test_path("fixtures", "gmpe-M2V4D", "GMPETable-cell.rds"))
  OUT <- buildGMPETable(Grid, modelID = "GMPEASC", TRT = "ASC", VS30 = 760)
  expect_equal(OUT[, !"Sa"], Expected[, !"Sa"])
  expect_true(all(is.finite(OUT$Sa) & OUT$Sa > 0))
})

test_that("buildGMPETable gives model quantiles and the analytic ensemble", {
  Grid <- data.frame(Mw = 6, Repi = 1, dep = 10, gsim = "G", w = 1, IMT = "PGA",
                     muLn = log(.2), sigmaLn = .4)
  Snapshot <- data.table::copy(Grid)
  OUT <- buildGMPETable(Grid, modelID = "M", TRT = "SCC", VS30 = 760)
  expect_identical(Grid, Snapshot)
  expect_identical(names(OUT), c("ID", "TRT", "model", "Mw", "Repi", "dep", "Tn", "p", "Sa", "Vs30", "Vref"))
  expect_identical(OUT$p, c("0.16", "0.50", "0.84", "0.05", "0.10", "0.16", "0.50", "0.84",
                            "0.90", "0.95", "mean"))
  expect_equal(OUT[model == "G", Sa], exp(Grid$muLn + Grid$sigmaLn * qnorm(c(.16, .50, .84))))
  expect_equal(OUT[model == "ensemble" & p == "mean", Sa], exp(Grid$muLn + Grid$sigmaLn^2 / 2))
  expect_equal(unique(OUT[, .(ID, TRT, Tn, Vs30, Vref)]),
               data.table(ID = "M", TRT = "SCC", Tn = 0, Vs30 = 760, Vref = 760))

  Grid <- data.frame(Mw = 6, Repi = 1, dep = 10, gsim = c("G1", "G2"), w = c(0.6, 0.4),
                     IMT = "SA(0.1)", muLn = log(c(.2, .3)), sigmaLn = c(.4, .6))
  OUT <- buildGMPETable(Grid, modelID = "M", TRT = "ASC", VS30 = 400)
  expect_identical(OUT$model, rep(c("G1", "G2", "ensemble"), c(3L, 3L, 8L)))
  expect_equal(OUT[model == "ensemble" & p == "mean", Sa], sum(Grid$w * exp(Grid$muLn + Grid$sigmaLn^2 / 2)))
  expect_true(all(diff(OUT[model == "ensemble" & p != "mean", Sa]) > 0))
  expect_equal(unique(OUT$Tn), 0.1)
})

test_that("buildGMPETable admits PGA and SA(T) alone", {
  Grid <- data.frame(Mw = 6, Repi = 1, dep = 10, gsim = "G", w = 1, IMT = c("PGA", "PGV"),
                     muLn = log(.2), sigmaLn = .4)
  # The reference products gave PGV the period 0 of PGA (BUG-AUDIT-16).
  expect_error(buildGMPETable(Grid, modelID = "M", TRT = "SCC", VS30 = 760), "unsupported IMT 'PGV'")
})

test_that("evaluateGMMGrid requires the recipe mechanism and admitted IMTs before Python", {
  Root <- tempfile("gmpe-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  expect_error(evaluateGMMGrid(file.path(Root, "absent.json")), "GMPE recipe not found")
  # The reference products used 760 m/s, rake 90, strike 0, dip 90 and WC1994 when they
  # were absent.
  Recipe <- writeGMMRecipe(Root, rupture = list(strike = 0, dip = 90), vs30 = NULL)
  expect_error(evaluateGMMGrid(Recipe), "does not declare vs30, rupture.rake, rupture.msr")
  Recipe <- writeGMMRecipe(Root, IMTs = "PGA, PGV")
  expect_error(evaluateGMMGrid(Recipe), "unsupported IMT 'PGV'")
  skip_on_os("windows")
  Old <- Sys.getenv("ESTEVA_PYTHON", unset = NA)
  on.exit(if (is.na(Old)) Sys.unsetenv("ESTEVA_PYTHON") else Sys.setenv(ESTEVA_PYTHON = Old), add = TRUE)
  Sys.setenv(ESTEVA_PYTHON = "/bin/false")
  Recipe <- writeGMMRecipe(Root)
  # system2() warns when /bin/false exits with an error status.
  expect_error(suppressWarnings(evaluateGMMGrid(Recipe)), "hazardlib is unavailable in /bin/false")
  expect_identical(Sys.getenv("ESTEVA_PYTHON"), "/bin/false")
})

test_that("evaluateGMMGrid evaluates the tree on the recipe grid", {
  skip_on_cran()
  skip_if(!hasHazardlib(), "no interpreter with OpenQuake hazardlib")
  Root <- tempfile("gmpe-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Recipe <- writeGMMRecipe(Root, IMTs = c("PGA", "SA(0.10)"))
  Grid <- suppressMessages(evaluateGMMGrid(Recipe))
  expect_identical(names(Grid), c("Mw", "Repi", "dep", "gsim", "w", "IMT", "muLn", "sigmaLn", "tau", "phi"))
  expect_identical(nrow(Grid), 12L)
  expect_equal(sort(unique(Grid$Mw)), c(5, 5.1, 5.2))
  expect_equal(sort(unique(Grid$Repi)), c(10, 20))
  expect_identical(sort(unique(Grid$IMT)), c("PGA", "SA(0.1)"))
  expect_identical(unique(Grid$gsim), "[BooreEtAl2014]")
  # The recipe velocity sets the site term.
  Soft <- suppressMessages(evaluateGMMGrid(writeGMMRecipe(Root, IMTs = c("PGA", "SA(0.10)"),
                                                          vs30 = 300, name = "soft.json")))
  expect_equal(Soft[, .(Mw, Repi, IMT)], Grid[, .(Mw, Repi, IMT)])
  expect_true(all(Soft$muLn != Grid$muLn))
})
