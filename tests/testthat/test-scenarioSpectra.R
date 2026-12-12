library(data.table)

test_that("summarizeGMMSpectra accepts the reference 760 m/s cells without modifying them", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Cells <- c(m2v4dCells()$S1$`760`, file.path(Root, "S1", "S", "760"), file.path(Root, "S2", "S", "760"))
  writeScenarioTree(Root)
  for (Path in Cells) {
    Mixture <- .buildGMMMixture(readScenarioExports(Path)$gmm_stats)
    Before <- copy(Mixture)
    Spectra <- summarizeGMMSpectra(Mixture)
    expect_identical(Mixture, Before)
    expect_true(all(is.finite(Spectra$Sa) & Spectra$Sa > 0))
    expect_identical(names(Spectra), c("model", "Tn", "p", "Sa"))
  }
})

test_that("summarizeGMMSpectra integrates the rupture variants of each model and summarizes the ensemble", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Mixture <- .buildGMMMixture(readScenarioExports(syntheticCells(Root)$S1$`760`)$gmm_stats)
  Spectra <- summarizeGMMSpectra(Mixture)
  expect_identical(unique(Spectra$model), c("A", "B", "ensemble"))
  expect_equal(Spectra[model == "B", Tn], 0)
  expect_identical(unique(Spectra[model != "ensemble", p]), "0.50")
  # Two equally weighted variants with the same dispersion: the median of
  # model A is exp of the mean of their logarithmic medians (root search to
  # 1e-12 in ln Sa).
  expect_equal(Spectra[model == "A" & Tn == 1, Sa], sqrt(0.12 * 0.10), tolerance = 1e-10)
  # The ensemble is the summary of the whole mixture.
  expect_equal(Spectra[model == "ensemble", .(Tn, p, Sa)],
               summarizeMixtureSpectrum(Mixture, nodes = FALSE)$report[, .(Tn, p, Sa)])
  expect_error(summarizeGMMSpectra(copy(Mixture)[, k := sub(":", "-", k)]), "rupture:GMM identities")
  expect_error(summarizeGMMSpectra(copy(Mixture)[, k := sub("A", "ensemble", k)]), "Invalid scenario GMM model identity")
})

test_that("combineScenarioBranches preserves the reference scenario inputs and output schema", {
  skip_on_cran()
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Fixtures <- list(M2V4D = list(cells = m2v4dCells(), site = "CFD", weights = 0.5),
                   synthetic = list(cells = syntheticCells(Root), site = "S", weights = c(0.35, 0, 1)))
  for (Name in names(Fixtures)) {
    Paths <- assembleScenarioPaths(Fixtures[[Name]]$cells, siteID = Fixtures[[Name]]$site, targets = c(270, 760))
    Before <- copy(Paths)
    for (Weight in Fixtures[[Name]]$weights) {
      Mixed <- combineScenarioBranches(Paths$spectra, Paths$quantiles, OQWeight = Weight)
      expect_identical(names(Mixed), COLS.MCE)
    }
    expect_identical(Paths, Before)
  }
})

test_that("combineScenarioBranches mixes the direct and the site-response branch with OQWeight", {
  Paths <- makeScenarioPaths()
  Mixed <- combineScenarioBranches(Paths$spectra, Paths$quantiles, OQWeight = 0.35)
  Direct <- Paths$spectra[!grepl("[.]site$", ID)]
  Site <- Paths$spectra[grepl("[.]site$", ID)][, ID := sub("[.]site$", "", ID)]
  # Diagnostic rows: the direct branch as <ID>.oq and the site branch as <ID>.site.
  expect_equal(Mixed[grepl("[.]oq$", ID)][, ID := sub("[.]oq$", "", ID)][], Direct[order(ID, siteID, Vs30, Tn, p)])
  expect_equal(Mixed[grepl("[.]site$", ID)], Paths$spectra[grepl("[.]site$", ID)][order(ID, siteID, Vs30, Tn, p)])
  # The mean of the design mixture is the weighted mean of the branch means.
  Means <- merge(Direct[p == "mean", .(ID, Vs30, Tn, direct = SaF)], Site[p == "mean", .(ID, Vs30, Tn, site = SaF)])
  Design <- merge(Mixed[p == "mean" & !grepl("[.]", ID), .(ID, Vs30, Tn, SaF)], Means)
  expect_equal(Design[Vs30 == 270, SaF], Design[Vs30 == 270, 0.35 * direct + 0.65 * site], tolerance = 1e-14)
  # Rock ordinate of the mixed rows: the 760 m/s reference of the site branch.
  expect_equal(Mixed[!grepl("[.]", ID)][order(ID, Vs30, Tn, p), Sa], Site[order(ID, Vs30, Tn, p), Sa])
  # At the reference both branches are the reference population: the mixed
  # rows copy the direct report with AF = 1.
  expect_true(Mixed[!grepl("[.]", ID) & Vs30 == 760, all(Sa == SaF & AF == 1 & Vref == 760)])
  # Each endpoint weight is one branch alone.
  One <- combineScenarioBranches(Paths$spectra, Paths$quantiles, OQWeight = 1)
  Zero <- combineScenarioBranches(Paths$spectra, Paths$quantiles, OQWeight = 0)
  expect_equal(One[!grepl("[.]", ID) & Vs30 == 270][order(ID, Tn, p), SaF], Direct[Vs30 == 270][order(ID, Tn, p), SaF])
  expect_equal(Zero[!grepl("[.]", ID) & Vs30 == 270][order(ID, Tn, p), SaF], Site[Vs30 == 270][order(ID, Tn, p), SaF])
  expect_error(combineScenarioBranches(Paths$spectra, Paths$quantiles, OQWeight = 2), "OQWeight must be one finite value between 0 and 1")
  expect_error(combineScenarioBranches(Paths$spectra[, !"AF"], Paths$quantiles, OQWeight = 0.5), "spectra is missing columns: AF")
  expect_error(combineScenarioBranches(Paths$spectra[!grepl("[.]site$", ID)], Paths$quantiles, OQWeight = 0.5),
               "one OQ-direct and one ST20 report")
})

test_that("combineScenarioBranches normalizes its labels once, reads only its columns and has one reference test", {
  Paths <- makeScenarioPaths()
  Mixed <- combineScenarioBranches(Paths$spectra, Paths$quantiles, OQWeight = 0.35)
  # Registered difference (A1): "0.1" and "MEAN" are the canonical labels.
  Labels <- copy(Paths$spectra)[p == "0.10", p := "0.1"][p == "mean", p := "MEAN"]
  expect_equal(combineScenarioBranches(Labels, Paths$quantiles, OQWeight = 0.35), Mixed)
  # Registered difference (A2): columns outside the contract do not enter the
  # expressions.
  Extra <- copy(Paths$spectra)[, `:=`(OQWeight = 0, VREF = 1, PTARGET = 0.5, Groups = "x", branch = "y")]
  Nodes <- copy(Paths$quantiles)[, `:=`(OQWeight = 0, componentWeight = 2)]
  expect_equal(combineScenarioBranches(Extra, Nodes, OQWeight = 0.35), Mixed)
  # Registered difference (AB4): the reference is |Vs30 - 760| <= VREFTOL.
  Near <- copy(Paths)
  Near$spectra[Vs30 == 760 & !grepl("[.]site$", ID), Vref := 760 + 1e-13]
  Near$spectra[Vs30 == 760, Vs30 := 760 + 1e-13]
  Near$quantiles[Vs30 == 760 & !grepl("[.]site$", ID), Vref := 760 + 1e-13]
  Near$quantiles[Vs30 == 760, Vs30 := 760 + 1e-13]
  Shifted <- combineScenarioBranches(Near$spectra, Near$quantiles, OQWeight = 0.35)
  expect_true(Shifted[!grepl("[.]", ID) & Vs30 > 700, all(Sa == SaF & AF == 1)])
})

test_that("combineScenarioBranches and buildMCETable check the lineage of both branches with one owner (H4-A1)", {
  Paths <- makeScenarioPaths()
  Cases <- list(
    # A site branch declared on another reference velocity.
    list(spectra = copy(Paths$spectra)[ID == "S1.site", Vref := 700], quantiles = Paths$quantiles,
         message = "MCE site-response paths have invalid Sa/SaF/AF/Vref lineage"),
    # A direct row whose reference is not the velocity of its cell.
    list(spectra = copy(Paths$spectra)[ID == "S1" & Vs30 == 270, Vref := 760], quantiles = Paths$quantiles,
         message = "Direct MCE paths do not describe an OpenQuake surface result"),
    # A scenario identifier carrying the reserved suffix .oq.
    list(spectra = copy(Paths$spectra)[, ID := sub("^S1", "S1.oq", ID)],
         quantiles = copy(Paths$quantiles)[, ID := sub("^S1", "S1.oq", ID)],
         message = "Per-path MCE inputs contain an invalid diagnostic ID")
  )
  for (Case in Cases) {
    expect_error(combineScenarioBranches(Case$spectra, Case$quantiles, OQWeight = 0.35), Case$message, fixed = TRUE)
    expect_error(buildMCETable(Case$spectra, Case$quantiles, Paths$scenario, OQWeight = 0.35), Case$message, fixed = TRUE)
  }
})

test_that("the rock ordinate of a site row is the Sa of the direct 760 m/s report (H4-A2)", {
  Paths <- makeScenarioPaths()
  # A stale site leaf at 270 m/s whose rock is 10 % off the direct 760 m/s
  # report of its scenario.
  Stale <- copy(Paths$spectra)[ID == "S1.site" & Vs30 == 270, Sa := 1.1 * Sa]
  Message <- "MCE site-response path rock Sa does not match the 760 m/s direct report: ID=S1.site, siteID=S, Vs30=270, Tn="
  expect_error(combineScenarioBranches(Stale, Paths$quantiles, OQWeight = 0.35), Message, fixed = TRUE)
  expect_error(buildMCETable(Stale, Paths$quantiles, Paths$scenario, OQWeight = 0.35), Message, fixed = TRUE)
  # Without the direct 760 m/s report the site rows have no rock to match.
  Unanchored <- Paths$spectra[!(ID == "S2" & Vs30 == 760)]
  expect_error(combineScenarioBranches(Unanchored, Paths$quantiles, OQWeight = 0.35),
               "MCE site-response path rock Sa does not match the 760 m/s direct report: ID=S2.site", fixed = TRUE)
})
