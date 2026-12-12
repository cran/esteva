# Readers of OpenQuake exports. Reference columns and digests below check
# parsed SRMw and scenario exports; derived rates are checked against the
# Poisson conversion.

CLASSICAL <- file.path(SABP0.fixture, "classical")
DISAGGREGATION <- file.path(SABP0.fixture, "disaggregation")

test_that("convertPOE states a probability over IT as a Poisson rate and return period", {
  OUT <- convertPOE(c(0.1, 0.5), IT = 50)
  expect_equal(OUT, data.table(AEP = -log1p(-c(0.1, 0.5)) / 50, TR = 50 / -log1p(-c(0.1, 0.5))))
  expect_equal(convertPOE(c(0.1, 0.1), IT = c(1, 50))$AEP, -log1p(-0.1) / c(1, 50))
  # The expression of the reference products at the ends: POE 0 gives AEP 0 and TR -Inf
  # (the sign of the zero of -log1p(-0)); POE 1 gives AEP Inf and TR 0.
  expect_equal(convertPOE(c(0, 1), IT = 1), data.table(AEP = c(0, Inf), TR = c(-Inf, 0)))
  expect_error(convertPOE(c(0.1, 0.2, 0.3), IT = c(1, 50)), "Investigation time must be scalar or match")
  expect_error(convertPOE(0.1, IT = 0), "Investigation time must be finite and > 0")
})

# The common conformance case of .resolveIMTPeriod and its Python twin
# _resolveIMTPeriod (the Python tests of scenario_inputs.py hold the same table).
IMT.cases <- c("PGA" = 0, "SA(0.10)" = 0.1, "SA(1.0)" = 1, "SA(10)" = 10, "SA(0.075)" = 0.075)
IMT.rejected <- c("PGV", "SA(abc)", "sa(1.0)", "SA()")

test_that("an IMT maps to its period only for PGA and SA(T) (Q14)", {
  expect_equal(esteva:::.resolveIMTPeriod(names(IMT.cases)), unname(IMT.cases))
  for (IMT in IMT.rejected) expect_error(esteva:::.resolveIMTPeriod(IMT), "unsupported IMT")
  expect_error(esteva:::.resolveIMTPeriod(c("PGA", "PGV")), "unsupported IMT 'PGV'")
  expect_error(esteva:::.resolveIMTPeriod("SA(abc)"), "unsupported IMT 'SA\\(abc\\)'")
  # N12: the rejection is an ordinary error, with no condition class beyond
  # those the design declares.
  expect_identical(class(tryCatch(esteva:::.resolveIMTPeriod("PGV"), error = identity)),
                   c("simpleError", "error", "condition"))
})

test_that("readHazardCurves reads the AR-SABP0 exports and converts their probabilities", {
  # Only the hazard_curves family is read: the by-source family beside it is
  # not, and raises no warning (N3).
  expect_no_warning(Curves <- suppressMessages(readHazardCurves(CLASSICAL)))
  expect_named(Curves, c("lon", "lat", "depth", "Tn", "p", "IT", "Sa", "POE", "AEP", "TR"))
  expect_identical(nrow(Curves), 1454L)
  expect_setequal(unique(Curves$p), c("mean", "0.05", "0.1", "0.16", "0.5", "0.84", "0.9", "0.95"))
  expect_equal(Curves[, .(AEP, TR)], convertPOE(Curves$POE, Curves$IT))
  expect_no_warning(Disagg <- suppressMessages(readHazardCurves(DISAGGREGATION)))
  expect_equal(c(nrow(Disagg), unique(Disagg$IT)), c(186, 1))
  expect_equal(Disagg[, .(AEP, TR)], convertPOE(Disagg$POE, Disagg$IT))
})

test_that("an unreadable archive is skipped by name while an unsupported IMT stops (Q14)", {
  Root <- tempfile("curves-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  file.copy(file.path(CLASSICAL, "hazard_curves.SABP0.caldera.760.zip"), Root)
  writeLines("not a curve", file.path(Root, "notes.csv"))
  utils::zip(file.path(Root, "hazard_curves.empty.zip"), file.path(Root, "notes.csv"), flags = "-jq")
  expect_warning(Curves <- suppressMessages(readHazardCurves(Root)), "Skipping .*hazard_curves[.]empty[.]zip")
  expect_equal(Curves, suppressMessages(readHazardCurves(CLASSICAL)))
  Stage <- file.path(Root, "stage")
  dir.create(Stage)
  writeLines(c("#,,,,\"generated_by='OpenQuake engine 3.26.2', kind='mean', investigation_time=1.0, imt='PGV'\"",
               "lon,lat,depth,poe-0.1,poe-0.2", "-70.3,-33.2,0.0,0.01,0.001"), file.path(Stage, "hazard_curve-mean-PGV_1.csv"))
  utils::zip(file.path(Root, "hazard_curves.pgv.zip"), file.path(Stage, "hazard_curve-mean-PGV_1.csv"), flags = "-jq")
  expect_warning(expect_error(suppressMessages(readHazardCurves(Root)), "unsupported IMT 'PGV'"),
                 "Skipping .*hazard_curves[.]empty[.]zip")
  expect_error(readHazardCurves(Stage), "No hazard_curves ZIP files found in")
})

test_that("a cell without a PGA curve stops the reading, as documented (N2)", {
  Root <- tempfile("curves-")
  Stage <- file.path(Root, "stage")
  dir.create(Stage, recursive = TRUE)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeLines(c("#,,,,\"generated_by='OpenQuake engine 3.26.2', kind='mean', investigation_time=1.0, imt='SA(1.0)'\"",
               "lon,lat,depth,poe-0.1,poe-0.2", "-70.3,-33.2,0.0,0.01,0.001"),
             file.path(Stage, "hazard_curve-mean-SA(1.0)_1.csv"))
  utils::zip(file.path(Root, "hazard_curves.sa.zip"), file.path(Stage, "hazard_curve-mean-SA(1.0)_1.csv"), flags = "-jq")
  expect_error(suppressMessages(readHazardCurves(Root)), "No PGA curve in")
  # A cell whose every archive is skipped returns no empty table: it stops.
  unlink(file.path(Root, "hazard_curves.sa.zip"))
  writeLines("not a curve", file.path(Stage, "notes.csv"))
  utils::zip(file.path(Root, "hazard_curves.empty.zip"), file.path(Stage, "notes.csv"), flags = "-jq")
  expect_warning(expect_error(suppressMessages(readHazardCurves(Root)), "No PGA curve in"), "Skipping")
})

test_that("the investigation time is the whole numeric token of the header, or the header is malformed (C3)", {
  Root <- tempfile("curves-")
  Stage <- file.path(Root, "stage")
  dir.create(Stage, recursive = TRUE)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeCurve <- function(time, name) {
    FILE <- file.path(Stage, "hazard_curve-mean-PGA_1.csv")
    writeLines(c(paste0("#,,,,\"generated_by='OpenQuake engine 3.26.2', kind='mean', investigation_time=", time,
                        ", imt='PGA'\""), "lon,lat,depth,poe-0.1,poe-0.2", "-70.3,-33.2,0.0,0.01,0.001"), FILE)
    utils::zip(file.path(Root, name), FILE, flags = "-jq")
  }
  # 5e+01 is the time 50 of the fixture written in exponential notation.
  writeCurve("5e+01", "hazard_curves.exponential.zip")
  Curves <- suppressMessages(readHazardCurves(Root))
  expect_equal(unique(Curves$IT), 50)
  expect_equal(Curves[, .(AEP, TR)], convertPOE(c(0.01, 0.001), IT = 50))
  # A token that is not a number is rejected whole, never read by its prefix.
  unlink(file.path(Root, "hazard_curves.exponential.zip"))
  writeCurve("5x", "hazard_curves.malformed.zip")
  expect_warning(expect_error(suppressMessages(readHazardCurves(Root)), "No PGA curve in"), "Malformed header")
})

test_that("readDisaggregation keeps every exported member with its header weight", {
  IT <- unique(suppressMessages(readHazardCurves(DISAGGREGATION))$IT)
  RMw <- readDisaggregation(DISAGGREGATION, IT = IT)
  expect_named(RMw, c("lon", "lat", "IMT", "Sa", "POE", "Mw", "R", "member", "w", "p", "Tn", "IT", "AEP", "TR"))
  expect_identical(nrow(RMw), 1080L)
  expect_equal(RMw[, .(AEP, TR)], convertPOE(RMw$POE, RMw$IT))
  expect_true(all(is.na(RMw[member == "mean", w])))
  expect_null(key(RMw))
  Empty <- tempfile("empty-")
  dir.create(Empty)
  on.exit(unlink(Empty, recursive = TRUE), add = TRUE)
  expect_message(Table <- readDisaggregation(Empty, IT = IT), "No 'Mag_Dist' files found")
  expect_identical(names(Table), names(RMw))
  expect_identical(nrow(Table), 0L)
  writeLines("not,a,disaggregation", file.path(Empty, "Mag_Dist-0_1.csv"))
  expect_warning(Table <- readDisaggregation(Empty, IT = IT), "Skipping .*Mag_Dist-0_1[.]csv")
  expect_identical(nrow(Table), 0L)
  expect_error(readDisaggregation(file.path(Empty, "absent"), IT = IT), "Path does not exist")
})

test_that("readSRMw reads a source-disaggregation export and rejects malformed archives", {
  Root <- tempfile("srmw-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Archive <- writeSRMwArchive(file.path(Root, "output"), "M1", "S1", "760", "00123", SRMW.rows, includeMetadata = TRUE)
  SRMw <- readSRMw(Archive, modelID = "M1", siteID = "S1", VS30 = "760")
  expect_identical(nrow(SRMw), 4L)
  expect_equal(tableColumns(SRMw), referenceColumns("readSRMw"))
  Cases <- list(
    ambiguous = list(memberIDs = c("8", "9"), error = "Multi-site|Expected exactly one mean_disagg_by_src"),
    extraTarget = list(rows = c(SRMW.rows, "SRC3,6.8,20,0,SA(0.2),0.05"), error = "CSV rows must contain exactly"),
    vs30Mismatch = list(vs30Meta = 759, error = "Owning-cell VS30 disagrees with OpenQuake metadata"),
    siteQualified = list(memberNames = "mean_disagg_by_src-S6_12.csv", error = "Multi-site mean_disagg_by_src members"),
    duplicateKey = list(rows = c(SRMW.rows, SRMW.rows[[1L]]), error = "natural key is not unique"),
    malformed = list(header = "source_id,mag,dist,eps,imt,rate", error = "Invalid or empty mean_disagg_by_src CSV schema"),
    domain = list(rows = c("SRC_BAD,0,15,0.5,SA(1.0),0.03", "SRC_BAD,6.0,10,-1,PGA,0.01"),
                  error = "Invalid mean_disagg_by_src row domain"))
  for (Case in names(Cases)) {
    ARGS <- utils::modifyList(list(outputDir = file.path(Root, Case), modelID = "M", siteID = "S", vs30 = "760",
                                   calcID = "7", rows = SRMW.rows), Cases[[Case]][setdiff(names(Cases[[Case]]), "error")])
    FILE <- do.call(writeSRMwArchive, ARGS)
    expect_error(readSRMw(FILE, modelID = "M", siteID = "S", VS30 = "760"), Cases[[Case]]$error, label = Case)
  }
  expect_error(readSRMw(Archive, modelID = "1bad", siteID = "S1", VS30 = "760"), "Invalid modelID: 1bad")
  expect_error(readSRMw(Archive, modelID = "M1", siteID = "S1", VS30 = "x760"), "Invalid VS30 directory token")
})

test_that("readScenarioExports reads every export of a scenario cell", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeScenarioFixture(Root)
  Exports <- readScenarioExports(Root)
  expect_named(Exports, c("calcID", "gmf-data", "events", "realizations", "site_model", "sigma_epsilon",
                          "rupture_variants", "rupture_distances", "gmm_stats"))
  expect_identical(Exports$calcID, "1")
  Digests <- c(events = "1e4ba5098507483a098724c813fb562e65082b3002e85e384a2804110af2e857",
               site_model = "e25f55407059d701e5551bf879c77a40c332e58a3261625fbf2da5d177dd9e65",
               rupture_variants = "5ab26703b65079046e19922019fa7a8e55c994aa9fb5da48c2d2fa4afb563e22")
  expect_identical(vapply(Exports[names(Digests)], tableDigest, ""), Digests)
  Reference <- referenceColumns("readScenarioExports")
  expect_equal(lapply(Exports[names(Reference)], tableColumns), Reference)
  unlink(file.path(Root, "gmm_stats.csv"))
  expect_error(readScenarioExports(Root), "gmm_stats[.]csv not found")
  expect_error(readScenarioExports(file.path(Root, "absent")), "scenario cell not found")
})

test_that("realizations keep one row per realization when a label spans lines", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeScenarioFixture(Root)
  file.copy(test_path("fixtures", "realizations_66.nbcc-20261015.csv"), file.path(Root, "realizations_1.csv"),
            overwrite = TRUE)
  Rlz <- readScenarioExports(Root)$realizations
  expect_identical(nrow(Rlz), 16L)
  expect_equal(tableColumns(Rlz), referenceColumns("realizations_66.nbcc-20261015"))
  expect_identical(Rlz$branch_path[[1L]], "[CanadaSHM6_StableCrust_NGAEast]\nsubmodel = \"\"01\"\"")
})

test_that("the generic export reader keeps the NAN token numeric", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeScenarioFixture(Root)
  writeLines(c("#,,\"generated_by='OpenQuake engine 3.26.2'\"", "event_id,rlz_id,sig_inter_PGA,eps_inter_PGA", "0,0,NAN,NAN"),
             file.path(Root, "sigma_epsilon_1.csv"))
  Sigmas <- readScenarioExports(Root)$sigma_epsilon
  expect_true(is.nan(Sigmas$sig.inter))
  expect_true(is.nan(Sigmas$eps.inter))
})
