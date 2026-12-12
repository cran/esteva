# Conformance of the recipe readers and of the template writer.

test_that("readSiteSpecification returns the declared site with integer velocities", {
  Site <- readSiteSpecification(file.path(PACK.fixture, "specs", "sites", "S.json"))
  expect_named(Site, c("siteID", "lon", "lat", "vs30", "siteParamsModel", "siteParams"))
  expect_identical(Site$siteID, "S")
  expect_equal(Site$lon, -70.25)
  expect_equal(Site$lat, -33.5)
  expect_identical(Site$vs30, c(270L, 760L))
  expect_identical(Site$siteParamsModel, "hybrid")
  expect_identical(Site$siteParams, list(reference_vs30_type = "inferred"))
})

test_that("readSiteSpecification names the file and the datum it rejects", {
  Root <- tempfile("site-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeSite <- function(name, ...) {
    Site <- utils::modifyList(list(siteID = "S", lon = -70.25, lat = -33.5, vs30 = c(270, 760)), list(...))
    FILE <- file.path(Root, paste0(name, ".json"))
    jsonlite::write_json(Site, FILE, auto_unbox = TRUE, digits = I(17))
    FILE
  }
  expect_error(readSiteSpecification(file.path(Root, "absent.json")), "Specification file not found: .*absent[.]json")
  expect_error(readSiteSpecification(writeSite("T")), "T[.]json: siteID 'S' != filename basename 'T'")
  expect_error(readSiteSpecification(writeSite("S", vs30 = c(760.1, 760.9))), "vs30 entries must be positive integers")
  expect_error(readSiteSpecification(writeSite("S", vs30 = c(760, 760))), "vs30 has duplicates")
  expect_error(readSiteSpecification(writeSite("S", lon = 190)), "lon out of range")
  expect_error(readSiteSpecification(writeSite("S", siteParamsModel = "mars")), "invalid siteParamsModel: 'mars'")
})

test_that("readCalculationSpecification returns the validated recipe and its path, with the fields of the reference description", {
  FILE <- file.path(PACK.fixture, "specs", "calcs", "classical", "M.json")
  Spec <- readCalculationSpecification(FILE)
  expect_named(Spec, c("spec", "path"))
  expect_identical(Spec$path, normalizePath(FILE))
  # The description the reference products gave of specs/calcs/classical/M.json, without its path.
  expect_identical(Spec$spec[c("modelID", "mode", "ssmDir", "ssmFile", "gmmDir", "gmmFile", "TRT")],
                   list(modelID = "M", mode = "classical", ssmDir = "ssm", ssmFile = "ssmLT.xml", gmmDir = "gmm",
                        gmmFile = "gmmLT.xml", TRT = list(ASC = "ASC", SCC = "SCC")))
  expect_null(Spec$spec$job$calculation$investigation_time)
})

# A recipe tree in a temporary project for the cases that rewrite it.
recipe <- function(root, mode = "classical") {
  copyPackFixture(root)
  file.path(root, "specs", "calcs", mode, "M.json")
}

test_that("Te and the probabilities belong to the IT_*.ini of ssmDir, and poesExtra extends them", {
  Root <- tempfile("calc-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- recipe(Root)
  Owned <- " comes from the IT_[*][.]ini of ssmDir \\(ssm\\); remove it from the recipe"
  editCalc(Calc, function(x) { x$job$calculation$investigation_time <- 50; x })
  expect_error(readCalculationSpecification(Calc), paste0("M[.]json: job[.]calculation[.]investigation_time", Owned))
  editCalc(Calc, function(x) { x$job$calculation$investigation_time <- NULL; x$job$output$poes <- "0.1"; x })
  expect_error(readCalculationSpecification(Calc), paste0("job[.]output[.]poes", Owned))
  editCalc(Calc, function(x) { x$job$output$poes <- NULL; x$poesExtra <- "0.00002 0.00001"; x })
  expect_identical(readCalculationSpecification(Calc)$spec$poesExtra, "0.00002 0.00001")
  for (Value in list("0.1 1.0", "0.1, 0.2", list(0.1, 0.2), 0.1)) {
    editCalc(Calc, function(x) { x$poesExtra <- Value; x })
    expect_error(readCalculationSpecification(Calc), "poesExtra must (be one text of probabilities separated by spaces|hold probabilities in \\(0, 1\\))")
  }
  # Each probability once, compared by value.
  editCalc(Calc, function(x) { x$poesExtra <- "0.00002 0.00001 2e-5"; x })
  expect_error(readCalculationSpecification(Calc), "M[.]json: poesExtra repeats 2e-05$")

  Calc <- recipe(Root, "disaggregation")
  for (Key in c("poes_disagg", "iml_disagg")) {
    editCalc(Calc, function(x) { x$job$disaggregation[[Key]] <- "0.1"; x })
    expect_error(readCalculationSpecification(Calc), paste0("job[.]disaggregation[.]", Key, Owned))
    editCalc(Calc, function(x) { x$job$disaggregation[[Key]] <- NULL; x })
  }
  expect_silent(readCalculationSpecification(Calc))
})

test_that("each job.erf key of a classical or disaggregation recipe holds one value", {
  Root <- tempfile("calc-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  for (Mode in c("classical", "disaggregation")) {
    Calc <- recipe(Root, Mode)
    editCalc(Calc, function(x) { x$job$erf$rupture_mesh_spacing <- list(1, 2); x })
    expect_error(readCalculationSpecification(Calc), "M[.]json: job[.]erf[.]rupture_mesh_spacing must be one value")
    editCalc(Calc, function(x) { x$job$erf$rupture_mesh_spacing <- 1; x$job$erf$discard_trts <- list(a = "x"); x })
    expect_error(readCalculationSpecification(Calc), "job[.]erf[.]discard_trts must be one value")
    editCalc(Calc, function(x) { x$job$erf$discard_trts <- "Volcanic"; x })
    expect_identical(readCalculationSpecification(Calc)$spec$job$erf$discard_trts, "Volcanic")
  }
})

test_that("a job.erf that is not an object stops naming the key", {
  Root <- tempfile("calc-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- recipe(Root, "classical")
  for (Value in list(5, "x", list(1, 2))) {
    editCalc(Calc, function(x) { x$job$erf <- Value; x })
    expect_error(readCalculationSpecification(Calc), "M[.]json: job[.]erf must be an object of keys")
  }
})

test_that("a null left from the template names every key to complete (Q12, Q13)", {
  Root <- tempfile("calc-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- recipe(Root)
  editCalc(Calc, function(x) {
    x$job$calculation["investigation_time"] <- list(NULL)
    x$job$general["random_seed"] <- list(NULL)
    x
  })
  expect_error(readCalculationSpecification(Calc),
               "complete the template values: job[.]general[.]random_seed, job[.]calculation[.]investigation_time")
})

test_that("a scenario recipe declares rake, msr and random_seed (Q13)", {
  Root <- tempfile("scenario-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  dir.create(file.path(Root, "calcs", "scenario", "S"), recursive = TRUE)
  Calc <- file.path(Root, "calcs", "scenario", "S", "M.json")
  Base <- list(modelID = "M", mode = "scenario", description = "fixture", gmmDir = "gmm",
               TRT = list(SCC = "SCC"),
               ruptureBase = list(lon = -70, lat = -33, dep = 15, mag = 7, rake = 90, strike = 15,
                                  dip = 18, msr = "WC1994", occurrenceRate = 1, multiplicity = 1),
               ruptureVariants = list(list(variantID = "base")),
               job = list(general = list(concurrent_tasks = 0),
                          calculation = list(random_seed = 42, maximum_distance = 1000,
                                             truncation_level = 3, number_of_ground_motion_fields = 1)))
  write <- function(x) jsonlite::write_json(x, Calc, auto_unbox = TRUE, digits = I(17), null = "null")
  write(Base)
  expect_identical(readCalculationSpecification(Calc, siteID = "S")$spec$mode, "scenario")
  expect_error(readCalculationSpecification(Calc, siteID = "T"), "per-site calc dir 'S' != siteID 'T'")

  AUX <- Base; AUX$ruptureBase$rake <- NULL; write(AUX)
  expect_error(readCalculationSpecification(Calc), "ruptureBase[.]rake is missing for variant 1")
  AUX$ruptureVariants <- list(list(variantID = "a", rake = 75)); write(AUX)
  expect_silent(readCalculationSpecification(Calc))
  AUX <- Base; AUX$ruptureBase$msr <- NULL; write(AUX)
  expect_error(readCalculationSpecification(Calc), "ruptureBase[.]msr is missing for variant 1")
  AUX <- Base; AUX$job$calculation$random_seed <- NULL; write(AUX)
  expect_error(readCalculationSpecification(Calc), "job[.]calculation[.]random_seed is missing")
  # B1, D3b: the seed has one place; a seed only in job.general is an error.
  AUX$job$general$random_seed <- 42; write(AUX)
  expect_error(readCalculationSpecification(Calc), "random_seed belongs in job[.]calculation, not only in job[.]general")
  # N6: scenario_inputs.py writes [site_params] itself.
  AUX <- Base; AUX$job$site_params <- list(reference_vs30_type = "measured"); write(AUX)
  expect_error(readCalculationSpecification(Calc), "job[.]site_params is forbidden")

  # The camel-case spelling is no longer an alias (no legacy handling).
  AUX <- Base; AUX$job$calculation$intensityMeasureTypes <- "PGA"; write(AUX)
  expect_error(readCalculationSpecification(Calc), "intensityMeasureTypes is not a recipe key; use intensity_measure_types")
  # Q14: only PGA and SA(T) are admitted.
  AUX <- Base; AUX$job$calculation$intensity_measure_types <- "PGA, PGV"; write(AUX)
  expect_error(readCalculationSpecification(Calc), "unsupported IMT 'PGV'")
  # C2: the recipe returns the list the scenario package is written with.
  AUX <- Base; AUX$job$calculation$intensity_measure_types <- "PGA, SA(1.0)"; write(AUX)
  expect_identical(readCalculationSpecification(Calc)$spec$job$calculation$intensity_measure_types, c("PGA", "SA(1.0)"))
  AUX <- Base; AUX$poesExtra <- "0.00001"; write(AUX)
  expect_error(readCalculationSpecification(Calc), "poesExtra extends a classical or disaggregation recipe only")
})

test_that("a gmpe recipe declares its rupture geometry (Q13)", {
  Root <- tempfile("gmpe-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  dir.create(file.path(Root, "calcs", "gmpe"), recursive = TRUE)
  Calc <- file.path(Root, "calcs", "gmpe", "G.json")
  Base <- list(modelID = "G", mode = "gmpe", description = "fixture", gmmDir = "gmm",
               TRT = list(SCC = "SCC"),
               grid = list(Mw = list(min = 4.5, max = 9, step = 0.1), Repi = list(min = 5, max = 1000, n = 42)),
               dep = 15, vs30 = 760, rupture = list(rake = 90, strike = 0, dip = 45, msr = "Leonard2014_SCR"))
  jsonlite::write_json(Base, Calc, auto_unbox = TRUE, digits = I(17))
  expect_identical(readCalculationSpecification(Calc)$spec$mode, "gmpe")
  jsonlite::write_json(c(Base, intensity_measure_types = "PGA,SA(0.2)"), Calc, auto_unbox = TRUE, digits = I(17))
  expect_identical(readCalculationSpecification(Calc)$spec$intensity_measure_types, c("PGA", "SA(0.2)"))
  for (Key in c("rake", "strike", "dip", "msr")) {
    AUX <- Base
    AUX$rupture[[Key]] <- NULL
    jsonlite::write_json(AUX, Calc, auto_unbox = TRUE, digits = I(17))
    expect_error(readCalculationSpecification(Calc), paste0("rupture[.]", Key, " is missing"))
  }
})

test_that("disaggregation IMTs are PGA or SA(T) (Q14)", {
  Root <- tempfile("calc-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- recipe(Root, "disaggregation")
  editCalc(Calc, function(x) { x$job$disaggregation$imts <- list("PGA", "PGV"); x })
  expect_error(readCalculationSpecification(Calc), "unsupported IMT 'PGV'")
})

test_that("a disaggregation IMT list is normalized once, to the names the package carries (C2)", {
  Root <- tempfile("calc-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- recipe(Root, "disaggregation")
  editCalc(Calc, function(x) { x$job$disaggregation$imts <- "PGA, SA(0.20), SA(1.00)"; x })
  expect_identical(readCalculationSpecification(Calc)$spec$job$disaggregation$imts, c("PGA", "SA(0.20)", "SA(1.00)"))
  editCalc(Calc, function(x) { x$job$disaggregation$imts <- list("PGA ", " SA(1.00)"); x })
  expect_identical(readCalculationSpecification(Calc)$spec$job$disaggregation$imts, c("PGA", "SA(1.00)"))
  editCalc(Calc, function(x) { x$job$disaggregation$imts <- " , "; x })
  expect_error(readCalculationSpecification(Calc), "disagg requires job[.]disaggregation[.]imts")
  editCalc(Calc, function(x) { x$job$disaggregation$imts <- NULL; x })
  expect_error(readCalculationSpecification(Calc), "disagg requires job[.]disaggregation[.]imts")
})

test_that("job sections the packer writes itself cannot be declared (Q11)", {
  Root <- tempfile("calc-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- recipe(Root)
  editCalc(Calc, function(x) { x$job$site_params <- list(reference_vs30_type = "measured"); x })
  expect_error(readCalculationSpecification(Calc), "job[.]site_params is written by the packer")
  editCalc(Calc, function(x) { x$job$site_params <- NULL; x$job$logic_tree <- list(bogus = 1); x })
  expect_error(readCalculationSpecification(Calc), "unsupported job[.]logic_tree keys: bogus")
})

test_that("readCalculationSpecification enforces the rules of a recipe", {
  Root <- tempfile("calc-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- recipe(Root)
  editCalc(Calc, function(x) { x$sourceDisagg$imts <- list("PGA"); x })
  expect_error(readCalculationSpecification(Calc), "exactly one of sourceDisagg.TR and sourceDisagg.poe")
  editCalc(Calc, function(x) { x$sourceDisagg$imts <- NULL; x$TRT <- list(XYZ = "XYZ"); x })
  expect_error(readCalculationSpecification(Calc), "non-canonical TRTs: XYZ")
  editCalc(Calc, function(x) { x$TRT <- list(SCC = "SCC"); x$job$disaggregation <- list(imts = list("PGA")); x })
  expect_error(readCalculationSpecification(Calc), "classical mode forbids job[.]disaggregation")
  editCalc(Calc, function(x) { x$job$disaggregation <- NULL; x$imtl$min <- 10; x })
  expect_error(readCalculationSpecification(Calc), "imtl[.]min must be < imtl[.]max")
  editCalc(Calc, function(x) { x$imtl$min <- 1e-5; x$modelID <- "N"; x })
  expect_error(readCalculationSpecification(Calc), "modelID 'N' != filename basename 'M'")
  expect_error(readCalculationSpecification(file.path(Root, "absent.json")), "Specification file not found")
})

test_that("writeSpecificationTemplate scaffolds every kind with the values left to the user", {
  Root <- tempfile("init-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")
  expect_message(Target <- writeSpecificationTemplate("site", "caldera", root = Root),
                 "site: writes .*sites/caldera[.]json")
  expect_identical(Target, file.path(Project, "sites", "caldera.json"))
  expect_identical(jsonlite::fromJSON(Target)$siteID, "caldera")

  expect_error(readSiteSpecification(Target), "missing lon")
  expect_message(writeSpecificationTemplate("site", "pit", root = Root), "Complete before packing: lon, lat")

  Message <- capture_messages(Target <- writeSpecificationTemplate("classical", "e2", root = Root))
  expect_match(Message, paste0("investigation_time and poes come from the IT_[*][.]ini of ssmDir when packing; ",
                               "poesExtra adds probabilities to them.\nWhen not declared: job.erf rupture_mesh_spacing 2, ",
                               "complex_fault_mesh_spacing 10, width_of_mfd_bin 0.1, area_source_discretization 5; ",
                               "truncation_level 3; job.general.random_seed is required when the logic tree is sampled."),
               fixed = FALSE)
  expect_false(grepl("Complete before packing", Message))
  Calc <- jsonlite::read_json(Target)
  expect_identical(Calc$modelID, "e2")
  expect_false(any(c("investigation_time", "truncation_level") %in% names(Calc$job$calculation)))
  expect_false(any(c("erf", "disaggregation") %in% names(Calc$job)) || "random_seed" %in% names(Calc$job$general) ||
                 "poes" %in% names(Calc$job$output))
  expect_silent(readCalculationSpecification(Target))

  expect_message(Target <- writeSpecificationTemplate("disaggregation", "e2", root = Root),
                 "investigation_time and poes_disagg come from the IT_[*][.]ini of ssmDir")
  expect_false("poes_disagg" %in% names(jsonlite::read_json(Target)$job$disaggregation))
  expect_message(Target <- writeSpecificationTemplate("scenario", "S1", siteID = "caldera", root = Root),
                 paste0("Complete before packing: ruptureBase[.]lon, ruptureBase[.]lat, ruptureBase[.]dep, ",
                        "ruptureBase[.]mag, ruptureBase[.]rake, ruptureBase[.]strike, ruptureBase[.]dip, ",
                        "ruptureBase[.]msr, job[.]calculation[.]random_seed, job[.]calculation[.]truncation_level, ",
                        "job[.]calculation[.]number_of_ground_motion_fields\n"))
  expect_identical(Target, file.path(Project, "calcs", "scenario", "caldera", "S1.json"))
  expect_error(readCalculationSpecification(Target), "complete the template values")
  expect_false("erf" %in% names(jsonlite::read_json(Target)$job))

  expect_error(writeSpecificationTemplate("classical", "e2", root = Root), "Target already exists")
  expect_silent(suppressMessages(writeSpecificationTemplate("classical", "e2", force = TRUE, root = Root)))
  expect_error(writeSpecificationTemplate("bogus", "m2", root = Root), "Invalid kind: bogus")
  expect_error(writeSpecificationTemplate("site", "2bad", root = Root), "Invalid ID: 2bad")
  expect_error(writeSpecificationTemplate("scenario", "m3", root = Root), "siteID is required for kind scenario")
  expect_error(writeSpecificationTemplate("classical", "m4", siteID = "caldera", root = Root),
               "siteID applies to kind scenario only")
  expect_error(writeSpecificationTemplate("scenario", "m5", siteID = "absent", root = Root), "Site file not found")
})

test_that("writeSpecificationTemplate writes where the contract says, and target overrides it", {
  Root <- tempfile("init-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")
  writeContract(Root, dirs = c(sites = "specs/sites", calcs = "specs/calcs"))
  expect_identical(suppressMessages(writeSpecificationTemplate("site", "caldera", root = Root)),
                   file.path(Project, "specs/sites", "caldera.json"))
  expect_identical(suppressMessages(writeSpecificationTemplate("scenario", "S1", siteID = "caldera", root = Root)),
                   file.path(Project, "specs/calcs", "scenario", "caldera", "S1.json"))
  Custom <- file.path(Root, "elsewhere.json")
  expect_identical(suppressMessages(writeSpecificationTemplate("classical", "m1", target = Custom, root = Root)), Custom)
  expect_false(any(dir.exists(file.path(Root, c("sites", "calcs")))))
  writeLines('{"path": {"sites": 5}}', file.path(Root, "esteva.json"))
  expect_error(writeSpecificationTemplate("site", "pit", root = Root), "path[.]sites in .*esteva[.]json must be one non-empty string")
})
