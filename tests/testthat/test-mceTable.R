library(data.table)

test_that("buildMCETable validates the assembled reference paths without modifying them", {
  skip_on_cran()
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Fixtures <- list(M2V4D = list(cells = m2v4dCells(), site = "CFD", weights = 0.5),
                   synthetic = list(cells = syntheticCells(Root), site = "S", weights = c(0.35, 0, 1)))
  for (Name in names(Fixtures)) {
    Paths <- assembleScenarioPaths(Fixtures[[Name]]$cells, siteID = Fixtures[[Name]]$site, targets = c(270, 760))
    Before <- copy(Paths)
    for (Weight in Fixtures[[Name]]$weights) {
      MCE <- buildMCETable(Paths$spectra, Paths$quantiles, Paths$scenario, OQWeight = Weight)
      expect_identical(indices(MCE), NULL)
      expect_identical(key(MCE), NULL)
      expect_true(esteva:::.checkMCE(MCE))
    }
    expect_identical(Paths, Before)
  }
})

test_that("the MCE rows are the envelope of the mixed scenarios at every period, velocity and label", {
  Paths <- makeScenarioPaths()
  MCE <- buildMCETable(Paths$spectra, Paths$quantiles, Paths$scenario, OQWeight = 0.35)
  Mixed <- MCE[!grepl("[.]", ID) & ID != "MCE"]
  Winner <- Mixed[order(-SaF, ID), .SD[1L], by = .(siteID, Vs30, Tn, p)]
  Envelope <- MCE[ID == "MCE"]
  expect_equal(Envelope[order(siteID, Vs30, Tn, p), .(Sa, SaF, AF, Vref)],
               Winner[order(siteID, Vs30, Tn, p), .(Sa, SaF, AF, Vref)])
  # The winners change with the period: S1 at PGA, S2 at SA(1.0).
  expect_identical(Winner[order(Tn), unique(ID), by = Tn]$V1, c("S1", "S2"))
  expect_identical(sort(unique(MCE$ID)), c("MCE", "S1", "S1.oq", "S1.site", "S2", "S2.oq", "S2.site"))
})

test_that(".checkScenarioGrid accepts a complete grid and stops on a missing spectrum or a scenario mismatch", {
  Paths <- makeScenarioPaths()
  MCE <- buildMCETable(Paths$spectra, Paths$quantiles, Paths$scenario, OQWeight = 0.35)
  expect_true(.checkScenarioGrid(Paths$scenario, MCE[ID != "MCE"]))
  expect_invisible(.checkScenarioGrid(Paths$scenario, MCE[ID != "MCE"]))
  expect_true(esteva:::.checkScenarioGrid(Paths$scenario, MCE[ID != "MCE"]))
  # validateScenarioGrid() of the reference products without the S2 rows at Vs30 270, Tn 1 and p mean.
  Missing <- MCE[ID != "MCE" & !(grepl("^S2", ID) & Vs30 == 270 & Tn == 1 & p == "mean")]
  expect_error(.checkScenarioGrid(Paths$scenario, Missing), "MCE scenario spectrum grid is incomplete: scenarioID=S2, siteID=S, Vs30=270, Tn=1, p=mean", fixed = TRUE)
  expect_error(.checkScenarioGrid(rbind(Paths$scenario, Paths$scenario[1L][, ID := "S9"]), MCE[ID != "MCE"]),
               "ScenarioTable and MCE spectrum scenario coverage differ")
})

test_that("buildMCETable reads no sentinel; the caller reads AF = 1 of a direct path as missing", {
  Paths <- makeScenarioPaths()
  Sentinel <- copy(Paths$spectra)[!grepl("[.]site$", ID), AF := 1]
  # Registered difference (M17): a direct path with AF stops buildMCETable.
  expect_error(buildMCETable(Sentinel, Paths$quantiles, Paths$scenario, OQWeight = 0.35),
               "Direct MCE paths do not describe an OpenQuake surface result")
  # Converting the sentinel restores the same input meaning as the direct path.
  Sentinel[!grepl("[.]site$", ID), AF := NA_real_]
  expect_equal(buildMCETable(Sentinel, Paths$quantiles, Paths$scenario, OQWeight = 0.35),
               buildMCETable(Paths$spectra, Paths$quantiles, Paths$scenario, OQWeight = 0.35))
})

test_that("buildMCETable normalizes its labels, reads only its columns and has one reference test", {
  Paths <- makeScenarioPaths()
  MCE <- buildMCETable(Paths$spectra, Paths$quantiles, Paths$scenario, OQWeight = 0.35)
  Labels <- copy(Paths$spectra)[p == "0.10", p := "0.1"][p == "mean", p := "MEAN"]
  expect_equal(buildMCETable(Labels, Paths$quantiles, Paths$scenario, OQWeight = 0.35), MCE)
  Extra <- copy(Paths$spectra)[, `:=`(Groups = "x", IDX = 0L, VREF = 1)]
  expect_equal(buildMCETable(Extra, Paths$quantiles, Paths$scenario, OQWeight = 0.35), MCE)
  # Registered difference (AB4): the lineage check reads .isReferenceVs30;
  # the reference products admitted |Vref - 760| <= 1e-9 in the amplified rows.
  Drift <- copy(MCE)[ID == "S1.site" & Vs30 == 270 & Tn == 0 & p == "mean", Vref := 760 + 5e-10]
  expect_error(esteva:::.checkMCE(Drift), "Invalid MCETable Sa/SaF/AF/Vs30/Vref lineage")
  expect_error(buildMCETable(Paths$spectra[, !"Vref"], Paths$quantiles, Paths$scenario, OQWeight = 0.35),
               "spectra is missing columns: Vref")
  expect_error(buildMCETable(Paths$spectra, Paths$quantiles[, !"w"], Paths$scenario, OQWeight = 0.35),
               "quantiles is missing columns: w")
})
