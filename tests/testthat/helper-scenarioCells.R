# Fixtures of the scenario and MCE family. The analytic cases cite the
# relation they check.

library(data.table)

# Two extracted cells (760 and 270 m/s) of scenario S1 at site CFD of
# AR-M2V4D, copied unchanged from the frozen oracle (provenance.json).
M2V4D.scenario <- test_path("fixtures", "scenario-M2V4D")

# A synthetic extracted scenario cell at site S: two rupture variants, two
# GMM branches A (weight 0.6) and B (0.4) and the IMTs PGA and SA(1.0), with
# B absent at SA(1.0) as a GMM beyond its period range. Scenario S2 is
# weaker at PGA and stronger at SA(1.0) than S1, so the envelope takes its
# winners from both.
writeScenarioCell <- function(path, scenario, Vs30) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  Scale <- if (scenario == "S1") c(PGA = 1, SA = 1) else c(PGA = 0.8, SA = 1.3)
  Site <- if (Vs30 == 760) c(PGA = 1, SA = 1) else c(PGA = 1.25, SA = 1.6)
  Calc <- if (Vs30 == 760) "11" else "12"
  Events <- data.table(event_id = 0:3, rup_id = c(0L, 0L, 1L, 1L), rlz_id = c(0L, 1L, 0L, 1L), year = 0L, ses_id = 1L)
  Gmf <- data.table(event_id = 0:3,
                    `gmv_PGA` = c(0.31, 0.24, 0.27, 0.21) * Scale[["PGA"]] * Site[["PGA"]],
                    `gmv_SA(1.0)` = c(0.12, 0.09, 0.11, 0.08) * Scale[["SA"]] * Site[["SA"]],
                    custom_site_id = "S")
  Stats <- data.table(rup.id = c(0L, 0L, 0L, 1L, 1L, 1L),
                      gsim = c("[A]", "[B]", "[A]", "[A]", "[B]", "[A]"),
                      weight = c(0.6, 0.4, 0.6, 0.6, 0.4, 0.6),
                      IMT = c("PGA", "PGA", "SA(1.0)", "PGA", "PGA", "SA(1.0)"),
                      mea = log(c(0.30, 0.25, 0.12, 0.28, 0.22, 0.10) *
                                  c(Scale[["PGA"]], Scale[["PGA"]], Scale[["SA"]])[c(1, 2, 3, 1, 2, 3)] *
                                  c(Site[["PGA"]], Site[["PGA"]], Site[["SA"]])[c(1, 2, 3, 1, 2, 3)]),
                      sig = c(0.55, 0.60, 0.70, 0.55, 0.60, 0.70),
                      tau = 0, phi = 0)
  Tables <- list(
    "events_CALC.csv" = Events,
    "gmf-data_CALC.csv" = Gmf,
    "realizations_CALC.csv" = data.table(rlz_id = 0:1, branch_path = c("[A]", "[B]"), weight = c(0.6, 0.4)),
    "site_model_CALC.csv" = data.table(sids = 0L, lon = -70, lat = -30, depth = 0, vs30 = Vs30, vs30measured = 0L,
                                       z1pt0 = 40, backarc = 0L, z2pt5 = 0.6, custom_site_id = "S"),
    "sigma_epsilon_CALC.csv" = data.table(event_id = 0:3, rlz_id = c(0L, 1L, 0L, 1L),
                                          `sig_inter_PGA` = c(0.3, 0.35, 0.3, 0.35), `sig_inter_SA(1.0)` = c(0.4, 0.45, 0.4, 0.45),
                                          `eps_inter_PGA` = c(0.2, -0.1, 0.4, -0.3), `eps_inter_SA(1.0)` = c(-0.5, 0.1, 0.3, 0.6)),
    "rupture_variants.csv" = data.table(rup.id = 0:1, variant.id = c("v1", "v2"), TRT = "ASC",
                                        rup.lon = c(-70.2, -70.3), rup.lat = c(-30.1, -30.2), rup.dep = c(10, 15),
                                        rup.mag = 6.5, rup.rake = 90, rup.strike = c(0, 10), rup.dip = c(60, 75),
                                        rup.msr = "WC1994", rup.aspectRatio = NA, rup.occurrenceRate = 1, rup.multiplicity = 1L),
    "rupture_distances.csv" = data.table(rup.id = 0:1, site.id = "S", rup.repi = c(20, 25),
                                         rup.rhypo = c(sqrt(500), sqrt(850)), rup.rrup = c(18, 22), rup.rjb = c(17, 21)),
    "gmm_stats.csv" = Stats
  )
  for (Name in names(Tables)) fwrite(Tables[[Name]], file.path(path, sub("CALC", Calc, Name)))
  invisible(path)
}

# A tree of synthetic cells: scenario/<S1|S2>/S/<760|270>.
writeScenarioTree <- function(root) {
  for (Scenario in c("S1", "S2")) for (Vs30 in c(760, 270)) {
    writeScenarioCell(file.path(root, Scenario, "S", Vs30), scenario = Scenario, Vs30 = Vs30)
  }
  invisible(root)
}

# The per-path inputs of the MCE composition, assembled as the mce step
# assembles them: for every scenario, its direct cells read with
# readScenarioExports and buildScenarioTables (UHSTable and
# ScenarioQuantileTable leaves), its site-response leaves at every target
# velocity from the 760 m/s GmmMixture with summarizeSiteMixture, and the
# ScenarioTable; leaves in the order of the files that the mce step of the
# reference products listed (models, then site and site.site, then velocity directories as
# text).
assembleScenarioPaths <- function(cells, siteID, targets) {
  Columns <- c("Tn", "p", "Sa", "SaF", "AF", "Vs30", "Vref", "ID", "siteID")
  Nodes <- c("Tn", "u", "w", "SaF", "Vs30", "Vref", "ID", "siteID")
  Spectra <- list(); Quantiles <- list(); Scenario <- list()
  for (Model in sort(names(cells))) {
    Velocities <- sort(as.character(names(cells[[Model]])))
    for (Vs in Velocities) {
      Cell <- buildScenarioTables(readScenarioExports(cells[[Model]][[Vs]]), modelID = Model, siteID = siteID,
                                  VS30 = as.numeric(Vs))
      Spectra[[length(Spectra) + 1L]] <- Cell$UHSTable
      Quantiles[[length(Quantiles) + 1L]] <- Cell$ScenarioQuantileTable
      Scenario[[length(Scenario) + 1L]] <- Cell$ScenarioTable
      if (Vs == "760") Mixture <- Cell$GmmMixture
    }
    for (Vs in sort(as.character(targets))) {
      Site <- summarizeSiteMixture(Mixture, VS30 = as.numeric(Vs), Vref = 760, nodes = TRUE)
      Report <- Site$report
      Report[, `:=`(Vs30 = as.numeric(Vs), Vref = 760, ID = paste0(Model, ".site"), siteID = siteID)]
      Spectra[[length(Spectra) + 1L]] <- Report[, ..Columns]
      Node <- Site$nodes
      Node[, `:=`(Vs30 = as.numeric(Vs), Vref = 760, ID = paste0(Model, ".site"), siteID = siteID)]
      Quantiles[[length(Quantiles) + 1L]] <- Node[, ..Nodes]
    }
  }
  list(spectra = rbindlist(Spectra, use.names = TRUE), quantiles = rbindlist(Quantiles, use.names = TRUE),
       scenario = unique(rbindlist(Scenario, use.names = TRUE)))
}

# The cells of the two fixtures, by scenario and velocity.
syntheticCells <- function(root) {
  writeScenarioTree(root)
  list(S1 = list(`760` = file.path(root, "S1", "S", "760"), `270` = file.path(root, "S1", "S", "270")),
       S2 = list(`760` = file.path(root, "S2", "S", "760"), `270` = file.path(root, "S2", "S", "270")))
}

# Composition tests share these inputs; each receives its own mutable tables.
makeScenarioPaths <- local({
  Paths <- NULL
  function() {
    if (is.null(Paths)) {
      Root <- tempfile("scenario-")
      on.exit(unlink(Root, recursive = TRUE), add = TRUE)
      Paths <<- assembleScenarioPaths(syntheticCells(Root), siteID = "S", targets = c(270, 760))
    }
    copy(Paths)
  }
})

m2v4dCells <- function() {
  list(S1 = list(`760` = file.path(M2V4D.scenario, "760"), `270` = file.path(M2V4D.scenario, "270")))
}
