library(data.table)

DISAGGREGATION <- file.path(SABP0.fixture, "disaggregation")

# A native magnitude-distance table at four exported levels: three bins with
# interior and trailing zeros (the case of test-products).
makeNativeRMw <- function() {
  Levels <- c(100, 200, 500, 5000)
  Native <- data.table(imt = "PGA", Tn = 0, Mw = rep(1:3, each = 4), R = 10, IT = 50,
                       POE = rep(signif(-expm1(-50 / Levels), 6L), 3), p = c(.1, 0, .2, .3, 0, .4, 0, 0, rep(0, 4)))
  Native[, TR := -IT / log1p(-POE)]
}

test_that("remeshDisaggregation keeps native levels and interpolates the rest in log p and log TR", {
  Native <- makeNativeRMw()
  Before <- copy(Native)
  OUT <- remeshDisaggregation(Native, TR = c(100, 200, 500, 5000))
  expect_identical(Native, Before)
  expect_identical(names(OUT), c("imt", "Tn", "Mw", "R", "IT", "TR", "p"))
  # A native observation, zeros included, is kept; between two positive
  # levels the contribution is linear in log p and log TR; outside the
  # positive span it is zero.
  expect_equal(OUT[Mw == 1, p], c(.1, 0, .2, .3))
  Mid <- remeshDisaggregation(Native, TR = c(100, 1000, 5000))
  # 100 and 5000 are requested and take their exact values; 500 keeps the
  # return period of its exported PoE.
  T500 <- Native[Mw == 1 & p == .2, TR]
  W <- (log(1000) - log(T500)) / (log(5000) - log(T500))
  expect_equal(Mid[Mw == 1 & TR == 1000, p], exp(log(.2) + W * (log(.3) - log(.2))), tolerance = 1e-14)
  expect_equal(Mid[Mw == 2 & TR == 1000, p], 0)
  expect_error(remeshDisaggregation(Native, TR = c(50, 100)), "coverage does not include all requested TR")
  expect_error(remeshDisaggregation(Native, TR = -1), "TR must contain finite positive return periods")
  expect_error(remeshDisaggregation(as.data.frame(Native)[, -7], TR = 100), "missing columns")
})

test_that("buildRMwTable normalizes the SABP0 disaggregation cell and preserves its schema", {
  IT <- unique(suppressMessages(readHazardCurves(DISAGGREGATION))$IT)
  Disaggregation <- suppressMessages(readDisaggregation(DISAGGREGATION, IT = IT))
  Before <- copy(Disaggregation)
  RMw <- buildRMwTable(Disaggregation, IT = IT, modelID = "SABP0", siteID = "caldera", VS30 = 760L, TR = TR.gmdp)
  expect_identical(Disaggregation, Before)
  expect_identical(names(RMw), c("imt", "Mw", "R", "Tn", "IT", "SID", "Vs30", "SM", "TR", "p", "ID", "siteID"))
  expect_identical(unique(RMw$imt[RMw$Tn == 0]), "Sa(0.0)")
  expect_identical(unique(RMw$SID), newmark::classifySite(760))
  Sums <- RMw[, .(s = sum(p)), by = .(Tn, TR)]$s
  expect_true(all(abs(Sums - 1) <= 1e-12 | Sums == 0))
  expect_error(buildRMwTable(Disaggregation[0L], IT = IT, "SABP0", "caldera", 760L, TR.gmdp), "No magnitude-distance")
})

test_that("RMw contributions are normalized per (Tn, TR) after a finite non-negative sum (BUG-AUDIT-08)", {
  Native <- makeNativeRMw()
  Product <- buildRMwTable(asDisaggregation(Native), IT = 50, "M", "S", VS30 = 760L, TR = c(100, 200, 500, 5000))
  expect_equal(Product$p, c(1, 0, 1, 1, 0, 1, 0, 0, rep(0, 4)))
  # Registered difference D7: a group whose sum overflows stops instead of
  # publishing NaN contributions.
  Native[Mw %in% 1:2, p := 1e308]
  expect_error(buildRMwTable(asDisaggregation(Native), IT = 50, "M", "S", VS30 = 760L, TR = c(100, 200, 500, 5000)),
               "not finite")
})

test_that("a cell column named like a local value of remeshDisaggregation is only a cell column (A2)", {
  Native <- makeNativeRMw()
  Expected <- suppressMessages(remeshDisaggregation(Native, TR = c(100, 1000, 5000)))
  OUT <- suppressMessages(remeshDisaggregation(copy(Native)[, Target := 500], TR = c(100, 1000, 5000)))
  expect_equal(OUT[, !"Target"], Expected)
  expect_equal(unique(OUT$Target), 500)
})

test_that("buildRMwTable takes IT only as the investigation time of the disaggregation (A3)", {
  IT <- unique(suppressMessages(readHazardCurves(DISAGGREGATION))$IT)
  Disaggregation <- suppressMessages(readDisaggregation(DISAGGREGATION, IT = IT))
  expect_error(buildRMwTable(Disaggregation, IT = IT + 1, "SABP0", "caldera", 760L, TR.gmdp),
               "differs from the investigation time of disaggregation")
  expect_error(buildRMwTable(Disaggregation, IT = c(IT, IT), "SABP0", "caldera", 760L, TR.gmdp),
               "IT must be one finite positive investigation time")
})

test_that("parts that are not one disaggregation stop the assembly, naming the part (check 3)", {
  Cell <- tempfile("parts-")
  on.exit(unlink(Cell, recursive = TRUE), add = TRUE)
  assemble <- function(parts) {
    suppressMessages(.readDisaggregationParts(parts, POEs = SABP0.POEs, IT = 1, VS30 = "760"))
  }
  fresh <- function() {
    unlink(Cell, recursive = TRUE)
    writeDisaggregationParts(Cell)
  }
  # The Mag_Dist members of a part rewritten by edit(lines, name); NULL drops one.
  editPart <- function(dir, edit) {
    FILE <- list.files(dir, pattern = "^disagg_mag_dist.*[.]zip$", full.names = TRUE)
    Stage <- tempfile("edit-")
    on.exit(unlink(Stage, recursive = TRUE), add = TRUE)
    utils::unzip(FILE, exdir = Stage)
    for (Member in list.files(Stage, full.names = TRUE)) {
      Lines <- edit(readLines(Member), basename(Member))
      if (is.null(Lines)) unlink(Member) else writeLines(Lines, Member)
    }
    unlink(FILE)
    utils::zip(file.path(normalizePath(dir), basename(FILE)), list.files(Stage, full.names = TRUE), flags = "-jq")
  }
  Parts <- fresh()
  expect_error(assemble(Parts[-3L]), "the parts do not cover the probabilities of the recipe; missing: 0[.]0002$")
  # One probability twice: a second spelling of it is not a part of the recipe.
  dir.create(file.path(Cell, "copy"))
  file.copy(Parts[["0.0001"]], file.path(Cell, "copy"), recursive = TRUE)
  expect_error(assemble(c(Parts, "0.00010" = file.path(Cell, "copy", "0.0001"))), "; not in the recipe: 0[.]00010$")
  # A part that holds the exports of another probability.
  unlink(list.files(Parts[["0.0002"]], pattern = "[.]zip$", full.names = TRUE))
  file.copy(list.files(Parts[["0.0001"]], pattern = "[.]zip$", full.names = TRUE), Parts[["0.0002"]])
  expect_error(assemble(Parts), "^part 0[.]0002 \\(.*\\) exports the probabilities 1[.]00000E-04$")
  # Another site, engine, realization weights or bins; a part without the mean.
  Parts <- fresh()
  editPart(Parts[["0.001"]], function(x, name) {
    x[[1L]] <- sub("lon=-70.3425", "lon=-70.5", sub("3.26.2", "3.26.3", sub("eps_bin_edges=[-2.0, 2.0]", "eps_bin_edges=[-3.0, 3.0]",
               sub("weights=[0.02000001259148121", "weights=[0.03", x[[1L]], fixed = TRUE), fixed = TRUE), fixed = TRUE), fixed = TRUE)
    x
  })
  expect_error(assemble(Parts), "^part 0[.]001 \\(.*\\) differs from part 0[.]00005 in eps_bin_edges, generated_by, lon, weights$")
  Parts <- fresh()
  editPart(Parts[["0.001"]], function(x, name) if (!grepl("mean", name)) x)
  expect_error(assemble(Parts), "^part 0[.]001 \\(.*\\) differs from part 0[.]00005 in member$")
  # Another investigation time, another velocity, no receipt.
  Parts <- fresh()
  editPart(Parts[["0.001"]], function(x, name) { x[[1L]] <- sub("investigation_time=1.0", "investigation_time=50.0", x[[1L]]); x })
  expect_error(assemble(Parts), "^part 0[.]001 \\(.*\\): investigation time 50; the recipe's is 1$")
  Parts <- fresh()
  Receipt <- file.path(Parts[["0.001"]], ".oqt-remote.json")
  writeLines(sub("VS30s=760", "VS30s=270", readLines(Receipt), fixed = TRUE), Receipt)
  expect_error(assemble(Parts), "^part 0[.]001 \\(.*\\): its receipt names VS30s=270; the recipe's velocity is 760$")
  unlink(Receipt)
  expect_error(assemble(Parts), "^part 0[.]001 \\(.*\\): no receipt [.]oqt-remote[.]json names its velocity \\(VS30s\\)$")
})
