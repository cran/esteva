# A minimal export-shaped fixture, independent of an engine/database.
writeScenarioFixture <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  Tables <- list(
    "gmf-data_1.csv" = data.table(event_id = 0L, custom_site_id = "S", gmv_PGA = .2),
    "events_1.csv" = data.table(event_id = 0L, rup_id = 0L, rlz_id = 0L),
    "realizations_1.csv" = data.table(rlz_id = 0L, branch_path = "[G]", weight = 1),
    "site_model_1.csv" = data.table(custom_site_id = "S", lon = -70, lat = -30,
      vs30 = 760, vs30measured = 0L, z1pt0 = 30, z2pt5 = 1, backarc = 0L),
    "sigma_epsilon_1.csv" = data.table(event_id = 0L, rlz_id = 0L,
      sig_inter_PGA = .3, eps_inter_PGA = 0),
    "rupture_variants.csv" = data.table(rup.id = 0L, variant.id = "v1", TRT = "SCC",
      rup.lon = -70, rup.lat = -30, rup.dep = 10, rup.mag = 6,
      rup.rake = 90, rup.strike = 0, rup.dip = 90, rup.msr = "WC1994",
      rup.occurrenceRate = 1, rup.multiplicity = 1L),
    "rupture_distances.csv" = data.table(rup.id = 0L, site.id = "S",
      rup.repi = 1, rup.rhypo = sqrt(101), rup.rrup = 10, rup.rjb = 1),
    "gmm_stats.csv" = data.table(rup.id = 0L, gsim = "G", weight = 1,
      IMT = "PGA", mea = log(.2), sig = .4)
  )
  for (Name in names(Tables)) fwrite(Tables[[Name]], file.path(path, Name))
  invisible(path)
}
