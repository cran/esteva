# Packages of the portable fixture through packOpenQuake, which esteva pack
# calls. The member hashes and signatures are those of the packages the reference
# products wrote from the same fixture with the recipes of 483d722, which
# declared the investigation time and probabilities that IT_FIXTURE.ini now
# holds (f1-reopen); ZIP containers carry
# timestamps, so the members are compared.

EXPECTED.packs <- list(
  "classical/M/M.S.270.zip" = list(signature = "4dc38828fa6ca86a", members = c(
    "gmmLT.xml" = "38a7114717eefa74f98ffb095ae2440ea2e84fa695e2e616b690509eea74ff8a",
    "job.ini" = "ddaf64903de5c2f22300f6233e4b65a9a62637c1fccdeba5a25c1b3fde78ec5c",
    "model/alternative.xml" = "3b6dc1b3c0b21af7cd5baa6a8700b79f0c7e3080da2e341ae705451528ecf609",
    "model/source.xml" = "3b6dc1b3c0b21af7cd5baa6a8700b79f0c7e3080da2e341ae705451528ecf609",
    "ssmLT.xml" = "920d03a2257f2a83d4bf98c94b05e887020a9e508c7f9adb205ec82af736e613")),
  "classical/M/M.S.760.zip" = list(signature = "9586b808694c97e1", members = c(
    "gmmLT.xml" = "38a7114717eefa74f98ffb095ae2440ea2e84fa695e2e616b690509eea74ff8a",
    "job.ini" = "c7962df41817feb81fc33060d864cb1dcda8a016266067a836b409744693a5d8",
    "model/alternative.xml" = "3b6dc1b3c0b21af7cd5baa6a8700b79f0c7e3080da2e341ae705451528ecf609",
    "model/source.xml" = "3b6dc1b3c0b21af7cd5baa6a8700b79f0c7e3080da2e341ae705451528ecf609",
    "ssmLT.xml" = "920d03a2257f2a83d4bf98c94b05e887020a9e508c7f9adb205ec82af736e613")),
  "disaggregation/M/M.S.zip" = list(signature = "6a78522d03b88537", members = c(
    "gmmLT.xml" = "38a7114717eefa74f98ffb095ae2440ea2e84fa695e2e616b690509eea74ff8a",
    "job.ini" = "f313e0247c2b4ea8cf6230846022c9c250ac5532a0de57ad2372741e7112a513",
    "model/alternative.xml" = "3b6dc1b3c0b21af7cd5baa6a8700b79f0c7e3080da2e341ae705451528ecf609",
    "model/source.xml" = "3b6dc1b3c0b21af7cd5baa6a8700b79f0c7e3080da2e341ae705451528ecf609",
    "ssmLT.xml" = "920d03a2257f2a83d4bf98c94b05e887020a9e508c7f9adb205ec82af736e613"))
)

# The fixture's IT_FIXTURE.ini rewritten with some lines replaced.
editIT <- function(root, edit) {
  FILE <- file.path(root, "ssm", "IT_FIXTURE.ini")
  writeLines(edit(readLines(FILE)), FILE)
  FILE
}

packFixture <- function(root, mode = "classical", ...) {
  suppressMessages(packOpenQuake(site = file.path(root, "specs", "sites", "S.json"),
                                 calc = file.path(root, "specs", "calcs", mode, "M.json"),
                                 root = root, ...))
}

signatureOf <- function(FILE) sub(".*OQT_SIG=([0-9a-f]{16}).*", "\\1", grep("^description", zipJob(FILE), value = TRUE))

test_that("the fixture classical packages are those of the reference products, member by member", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Effects <- packFixture(Root)
  Classical <- EXPECTED.packs[startsWith(names(EXPECTED.packs), "classical/")]
  expect_named(Effects, c("mode", "modelID", "siteID", "Vs30", "path", "action", "signature"))
  expect_identical(Effects$path, file.path("run", names(Classical)))
  expect_identical(Effects$Vs30, c("270", "760"))
  expect_identical(Effects$action, rep("writes", 2L))
  for (Name in names(Classical)) {
    FILE <- file.path(Root, "run", Name)
    expect_identical(zipMembers(FILE), Classical[[Name]]$members, label = Name)
    expect_identical(signatureOf(FILE), Classical[[Name]]$signature, label = Name)
  }
  expect_identical(Effects$signature, vapply(Classical, `[[`, "", "signature", USE.NAMES = FALSE))
  expect_false(dir.exists(file.path(Root, "run", "_staging", "classical", "M", "S.760")))
})

test_that("a disaggregation packs one part per probability, each the reference package but for poes_disagg (check 1)", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Whole <- EXPECTED.packs[["disaggregation/M/M.S.zip"]]
  POEs <- c("0.39346934028736658", "0.0099501662508319471")
  Effects <- packFixture(Root, "disaggregation")
  expect_identical(Effects$path, paste0("run/disaggregation/M/M.S.", POEs, ".zip"))
  expect_identical(Effects$Vs30, rep("760", 2L))
  for (i in seq_along(POEs)) {
    FILE <- file.path(Root, Effects$path[[i]])
    Members <- zipMembers(FILE)
    expect_identical(Members[names(Members) != "job.ini"], Whole$members[names(Whole$members) != "job.ini"])
    expect_identical(signatureOf(FILE), Effects$signature[[i]])
    Job <- zipJob(FILE)
    expect_identical(grep("^poes_disagg", Job, value = TRUE), paste("poes_disagg =", POEs[[i]]))
    # With the whole list and the description of the whole package back, the
    # job.ini of a part is the reference job.ini of the whole disaggregation.
    Job[startsWith(Job, "poes_disagg")] <- paste("poes_disagg =", paste(POEs, collapse = " "))
    Job[startsWith(Job, "description")] <- sub("OQT_SIG=[0-9a-f]{16}", paste0("OQT_SIG=", Whole$signature),
                                               Job[startsWith(Job, "description")])
    expect_identical(digest::digest(charToRaw(paste0(paste(Job, collapse = "\n"), "\n")), algo = "sha256",
                                    serialize = FALSE), Whole$members[["job.ini"]])
  }
  # Packing again writes the same parts, which the server knows by signature.
  Again <- packFixture(Root, "disaggregation")
  expect_identical(Again$signature, Effects$signature)
  expect_identical(Again$action, rep("replaces", 2L))
  # Two probabilities that the exports write as one level stop the package.
  editCalc(file.path(Root, "specs", "calcs", "disaggregation", "M.json"), function(x) { x$poesExtra <- "0.393469"; x })
  expect_error(packFixture(Root, "disaggregation", dryRun = TRUE),
               "IT_FIXTURE[.]ini: the probabilities 0[.]39346934028736658, 0[.]393469 of poes_disagg and poesExtra are one level")
})

test_that("a disaggregation at another site velocity packs its parts at that velocity, up to the remote client (C1)", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- file.path(Root, "specs", "calcs", "disaggregation", "M.json")
  editCalc(Calc, function(x) { x$vs30 <- 270; x })
  Effects <- packFixture(Root, "disaggregation")
  POEs <- c("0.39346934028736658", "0.0099501662508319471")
  expect_identical(Effects[, .(mode, siteID, Vs30, path)],
                   data.table(mode = "disaggregation", siteID = "S", Vs30 = "270",
                              path = paste0("run/disaggregation/M/M.S.", POEs, ".zip")))
  for (FILE in file.path(Root, Effects$path)) {
    Job <- zipJob(FILE)
    expect_true("reference_vs30_value = 270" %in% Job)
    expect_match(grep("^description", Job, value = TRUE), "VS30s=270 OQT_MODE=DISAGG OQT_SIG=[0-9a-f]{16}[.]$")
  }
  # A velocity the site does not declare stops before anything is written.
  for (Value in list(560, c(270, 760))) {
    editCalc(Calc, function(x) { x$vs30 <- Value; x })
    expect_error(packFixture(Root, "disaggregation", dryRun = TRUE),
                 paste0("vs30 \\(", paste(Value, collapse = ", "), "\\) not in site vs30: 270, 760"))
  }
  # Without a declared velocity the parts are at VREF.
  editCalc(Calc, function(x) { x$vs30 <- NULL; x })
  expect_identical(packFixture(Root, "disaggregation", dryRun = TRUE)$Vs30, c("760", "760"))
  # The cells the remote client builds for run, extract and its listing, one
  # per part, read with python3; -B keeps the import from writing __pycache__
  # beside remote.py.
  skip_on_cran()
  Code <- paste("import importlib.util, sys", "from pathlib import Path", "from types import SimpleNamespace",
                "Spec = importlib.util.spec_from_file_location('remote', sys.argv[1])",
                "Remote = importlib.util.module_from_spec(Spec)", "Spec.loader.exec_module(Remote)",
                "Args = SimpleNamespace(mode='all', model=None, site=None, vs30=None, run_dir=Path(sys.argv[2]))",
                "print(*[Key for Key, _ in Remote._listPackages(Args)])", sep = "\n")
  Keys <- system2(esteva:::.resolvePython(), shQuote(c("-B", "-c", Code, system.file("exec", "remote.py", package = "esteva"),
                                                       file.path(Root, "run"))), stdout = TRUE)
  expect_identical(Keys, paste0("disaggregation/M/S/", rev(POEs), collapse = " "))
})

test_that("disaggregation IMTs written as comma-separated text reach job.ini as separate measures (C2)", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  editCalc(file.path(Root, "specs", "calcs", "disaggregation", "M.json"),
           function(x) { x$job$disaggregation$imts <- "PGA, SA(0.20), SA(1.00)"; x })
  packFixture(Root, "disaggregation")
  FILE <- file.path(Root, "run", "disaggregation", "M", "M.S.0.0099501662508319471.zip")
  # The part of the array spelling, whose package is the reference one but for its job.ini.
  Members <- zipMembers(FILE)
  Whole <- EXPECTED.packs[["disaggregation/M/M.S.zip"]]$members
  expect_identical(Members[names(Members) != "job.ini"], Whole[names(Whole) != "job.ini"])
  Job <- zipJob(FILE)
  Lines <- Job[which(Job == "intensity_measure_types_and_levels = {") + 1:3]
  IMTs <- sub('^ *"([^"]+)" *:.*$', "\\1", Lines)
  expect_identical(IMTs, c("PGA", "SA(0.20)", "SA(1.00)"))
  skip_on_cran()
  Python <- tryCatch(esteva:::.resolveHazardlibPython(), error = function(e) NULL)
  skip_if(is.null(Python), "no interpreter with OpenQuake hazardlib")
  Code <- "import sys; from openquake.hazardlib.imt import from_string; print(*[str(from_string(s)) for s in sys.argv[1:]])"
  expect_identical(system2(Python, shQuote(c("-c", Code, IMTs)), stdout = TRUE), "PGA SA(0.2) SA(1.0)")
})

test_that("repacking replaces each package with a fresh archive of the same members", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  packFixture(Root, VS30 = 760)
  FILE <- file.path(Root, "run", "classical", "M", "M.S.760.zip")
  # zip updates an existing archive; an old member must not survive a repack.
  Stale <- file.path(Root, "stale.txt")
  writeLines("previous generation", Stale)
  utils::zip(FILE, Stale, flags = "-jq")
  expect_true("stale.txt" %in% utils::unzip(FILE, list = TRUE)$Name)
  Sys.sleep(1.1)
  Effects <- packFixture(Root, VS30 = 760)
  expect_identical(Effects$action, "replaces")
  expect_identical(zipMembers(FILE), EXPECTED.packs[["classical/M/M.S.760.zip"]]$members)
})

test_that("a dry run validates and plans without writing, naming the packages it replaces", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Plan <- capture_messages(Effects <- packOpenQuake(site = file.path(Root, "specs", "sites", "S.json"),
                                                      calc = file.path(Root, "specs", "calcs", "classical", "M.json"),
                                                      root = Root, dryRun = TRUE))
  expect_identical(Effects$path, file.path("run", "classical", "M", c("M.S.270.zip", "M.S.760.zip")))
  expect_identical(Effects$signature, rep(NA_character_, 2L))
  expect_match(Plan, "^classical: writes .*/run/classical/M/M[.]S[.](270|760)[.]zip")
  expect_false(dir.exists(file.path(Root, "run")))
  # Specs relative to the root resolve against it, as esteva pack --root gives them.
  expect_identical(packOpenQuake(site = "specs/sites/S.json", calc = "specs/calcs/classical/M.json", root = Root,
                                 VS30 = "760", dryRun = TRUE)$path, "run/classical/M/M.S.760.zip")
  packFixture(Root, VS30 = 760)
  # A written package leaves no staging directory, empty or not.
  expect_false(dir.exists(file.path(Root, "run", "_staging")))
  expect_identical(packFixture(Root, dryRun = TRUE)$action, c("writes", "replaces"))
  # The IT channel and the source regions are checked before any staging.
  unlink(file.path(Root, "run"), recursive = TRUE)
  editCalc(file.path(Root, "specs", "calcs", "classical", "M.json"),
           function(x) { x$TRT <- list(ASC = "ASC"); x })
  expect_error(packFixture(Root, dryRun = TRUE), "without sources|missing: SCC")
  expect_error(packFixture(Root), "missing: SCC")
  expect_false(dir.exists(file.path(Root, "run")))
})

test_that("packages go under path.run, a run directory overriding it", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeContract(Root, dirs = c(run = "engine/packages"))
  expect_identical(packFixture(Root, VS30 = 760, dryRun = TRUE)$path,
                   "engine/packages/classical/M/M.S.760.zip")
  expect_identical(packFixture(Root, runDir = "elsewhere", VS30 = 760, dryRun = TRUE)$path,
                   "elsewhere/classical/M/M.S.760.zip")
  Outside <- tempfile("outside-")
  on.exit(unlink(Outside, recursive = TRUE), add = TRUE)
  expect_identical(packFixture(Root, runDir = Outside, VS30 = 760, dryRun = TRUE)$path,
                   file.path(Outside, "classical/M/M.S.760.zip"))
  expect_error(packFixture(Root, VS30 = 999, dryRun = TRUE), "no vs30 selected after filter")
  expect_error(packOpenQuake(site = file.path(Root, "absent.json"), calc = file.path(Root, "absent.json"),
                             root = Root, dryRun = TRUE), "Specification file not found")
})

test_that("a zip failure stops before the staging is removed (BUG-AUDIT-01)", {
  skip_on_os("windows")
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Count <- file.path(Root, "zip-calls")
  Zip <- file.path(Root, "fake-zip")
  writeLines(c("#!/bin/sh",
               paste0("n=$(cat '", Count, "' 2>/dev/null || echo 0); n=$((n+1)); echo $n > '", Count, "'"),
               "[ \"$n\" -ge 2 ] && exit 12",
               paste0("exec '", Sys.which("zip"), "' \"$@\"")), Zip)
  Sys.chmod(Zip, "0755")
  Previous <- Sys.getenv("R_ZIPCMD", unset = NA)
  Sys.setenv(R_ZIPCMD = Zip)
  on.exit(if (is.na(Previous)) Sys.unsetenv("R_ZIPCMD") else Sys.setenv(R_ZIPCMD = Previous), add = TRUE)
  Condition <- tryCatch(packFixture(Root), estevaPartialPublication = function(e) e)
  expect_s3_class(Condition, "estevaPartialPublication")
  expect_match(conditionMessage(Condition), "zip exited with status 12")
  expect_identical(Condition$effects$path, "run/classical/M/M.S.270.zip")
  expect_true(file.exists(file.path(Root, "run", "classical", "M", "M.S.270.zip")))
  expect_false(file.exists(file.path(Root, "run", "classical", "M", "M.S.760.zip")))
  expect_true(file.exists(file.path(Root, "run", "_staging", "classical", "M", "S.760", "job.ini")))
  # The first package failing is an ordinary error: nothing was published.
  writeLines("1", Count)
  expect_error(packFixture(Root, VS30 = 760), "zip exited with status 12", class = "simpleError")
})

test_that("a source that cannot be copied stops the package (BUG-AUDIT-03)", {
  skip_on_os("windows")
  skip_if(identical(Sys.info()[["effective_user"]], "root"), "root reads unreadable files")
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit({ Sys.chmod(file.path(Root, "ssm", "model", "alternative.xml"), "0644"); unlink(Root, recursive = TRUE) }, add = TRUE)
  Sys.chmod(file.path(Root, "ssm", "model", "alternative.xml"), "0000")
  # The regions of the sources are read before any staging, so the package
  # stops there; the copier keeps its own failure for a source it cannot copy.
  expect_error(packFixture(Root, VS30 = 760), "Source of ssmLT[.]xml not readable: .*alternative[.]xml")
  expect_false(file.exists(file.path(Root, "run", "classical", "M", "M.S.760.zip")))
  expect_error(.copySources(file.path(Root, "ssm"), "ssmLT.xml", file.path(Root, "staging")),
               "Could not copy .*alternative[.]xml")
})

test_that("a source at the root of ssmDir reaches the package (BUG-AUDIT-04)", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  file.copy(file.path(Root, "ssm", "model", "source.xml"), file.path(Root, "ssm", "flat.xml"))
  SMLT <- file.path(Root, "ssm", "ssmLT.xml")
  writeLines(sub("model/alternative.xml", "flat.xml", readLines(SMLT), fixed = TRUE), SMLT)
  packFixture(Root, VS30 = 760)
  Members <- zipMembers(file.path(Root, "run", "classical", "M", "M.S.760.zip"))
  # The first-level directory of a source is copied whole, as in the reference
  # products; the root-level source arrives as a file.
  expect_identical(names(Members), c("flat.xml", "gmmLT.xml", "job.ini", "model/alternative.xml", "model/source.xml",
                                     "ssmLT.xml"))
  expect_identical(Members[["flat.xml"]], Members[["model/source.xml"]])
})

test_that("a source directory with metacharacters packs the same members and signature (BUG-AUDIT-02)", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Odd <- "ssm(v1)++[x]"
  file.rename(file.path(Root, "ssm"), file.path(Root, Odd))
  editCalc(file.path(Root, "specs", "calcs", "classical", "M.json"), function(x) { x$ssmDir <- Odd; x })
  packFixture(Root, VS30 = 760)
  FILE <- file.path(Root, "run", "classical", "M", "M.S.760.zip")
  expect_identical(zipMembers(FILE), EXPECTED.packs[["classical/M/M.S.760.zip"]]$members)
  expect_identical(signatureOf(FILE), "9586b808694c97e1")
})

test_that("job.erf is the default [erf] discretization unless the recipe declares a value, byte for byte", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- file.path(Root, "specs", "calcs", "classical", "M.json")
  editCalc(Calc, function(x) { x$job$erf <- NULL; x })
  packFixture(Root, VS30 = 760)
  FILE <- file.path(Root, "run", "classical", "M", "M.S.760.zip")
  # A recipe without job.erf writes the [erf] of the default values.
  expect_identical(zipMembers(FILE), EXPECTED.packs[["classical/M/M.S.760.zip"]]$members)
  editCalc(Calc, function(x) { x$job$erf <- list(width_of_mfd_bin = 0.2, rupture_mesh_spacing = 1); x })
  packFixture(Root, VS30 = 760)
  Job <- zipJob(FILE)
  expect_identical(Job[seq(which(Job == "[erf]"), length.out = 6L)],
                   c("[erf]", "rupture_mesh_spacing = 1", "complex_fault_mesh_spacing = 10", "width_of_mfd_bin = 0.2",
                     "area_source_discretization = 5", ""))
})

test_that("extra erf keys and undeclared job sections reach job.ini in their JSON order (Q11)", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  editCalc(file.path(Root, "specs", "calcs", "classical", "M.json"), function(x) {
    x$job$erf$pointsource_distance <- 50
    x$job$erf$discard_trts <- "Volcanic"
    x$job$risk <- list(minimum_intensity = 0.01, asset_hazard_distance = 15)
    x
  })
  packFixture(Root, VS30 = 760)
  Job <- zipJob(file.path(Root, "run", "classical", "M", "M.S.760.zip"))
  Erf <- Job[seq(which(Job == "[erf]"), length.out = 8L)]
  expect_identical(Erf, c("[erf]", "rupture_mesh_spacing = 2", "complex_fault_mesh_spacing = 10",
                          "width_of_mfd_bin = 0.1", "area_source_discretization = 5",
                          "pointsource_distance = 50", "discard_trts = Volcanic", ""))
  expect_identical(tail(Job, 3L), c("[risk]", "minimum_intensity = 0.01", "asset_hazard_distance = 15"))
})

test_that("Te and the probabilities come from the single IT_*.ini of ssmDir, poesExtra extending them", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- file.path(Root, "specs", "calcs", "classical", "M.json")
  editIT(Root, function(x) sub("^investigation_time = 50.0$", "investigation_time = 1.0", x))
  packFixture(Root, VS30 = 760)
  Job <- zipJob(file.path(Root, "run", "classical", "M", "M.S.760.zip"))
  expect_true("investigation_time = 1" %in% Job)
  # The tabs of the file reduce to one space; the text is not recomputed.
  expect_true("poes = 0.39346934028736658 0.095162581964040427 0.0099501662508319471" %in% Job)
  editCalc(Calc, function(x) { x$poesExtra <- "0.00002  0.00001"; x })
  packFixture(Root, VS30 = 760)
  expect_true("poes = 0.39346934028736658 0.095162581964040427 0.0099501662508319471 0.00002 0.00001" %in%
                zipJob(file.path(Root, "run", "classical", "M", "M.S.760.zip")))
  editCalc(Calc, function(x) { x$poesExtra <- "0.0099501662508319471"; x })
  expect_error(packFixture(Root, dryRun = TRUE), "poesExtra repeats output[.]poes: 0[.]00995")

  # The disaggregation takes poes_disagg, extended by its own poesExtra, one
  # part per probability, and num_rlzs_disagg when the file declares it.
  Disaggregation <- file.path(Root, "specs", "calcs", "disaggregation", "M.json")
  editCalc(Disaggregation, function(x) { x$poesExtra <- "0.002"; x })
  expect_identical(packFixture(Root, "disaggregation")$path,
                   paste0("run/disaggregation/M/M.S.", c("0.39346934028736658", "0.0099501662508319471", "0.002"), ".zip"))
  Part <- file.path(Root, "run", "disaggregation", "M", "M.S.0.002.zip")
  Job <- zipJob(Part)
  expect_true("poes_disagg = 0.002" %in% Job)
  expect_true("num_rlzs_disagg = 50" %in% Job)
  editIT(Root, function(x) c(x, "num_rlzs_disagg = 20"))
  expect_error(packFixture(Root, "disaggregation", dryRun = TRUE),
               "IT_FIXTURE[.]ini: disaggregation[.]num_rlzs_disagg is declared here; remove job[.]disaggregation[.]num_rlzs_disagg")
  editCalc(Disaggregation, function(x) { x$job$disaggregation$num_rlzs_disagg <- NULL; x })
  packFixture(Root, "disaggregation")
  expect_true("num_rlzs_disagg = 20" %in% zipJob(Part))
  # 0 is every realization for the engine.
  editIT(Root, function(x) sub("^num_rlzs_disagg = 20$", "num_rlzs_disagg = 0", x))
  packFixture(Root, "disaggregation")
  expect_true("num_rlzs_disagg = 0" %in% zipJob(Part))
  editIT(Root, function(x) sub("^num_rlzs_disagg = 0$", "num_rlzs_disagg = -1", x))
  expect_error(packFixture(Root, "disaggregation", dryRun = TRUE),
               "IT_FIXTURE[.]ini: disaggregation[.]num_rlzs_disagg must be an integer >= 0")
})

test_that("an IT_*.ini that is absent, repeated or incomplete stops the package with its path", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  IT <- file.path(Root, "ssm", "IT_FIXTURE.ini")
  file.copy(IT, file.path(Root, "ssm", "IT_OTHER.ini"))
  expect_error(packFixture(Root, dryRun = TRUE), "holds 2 IT_[*][.]ini files; .*: IT_FIXTURE[.]ini, IT_OTHER[.]ini")
  unlink(file.path(Root, "ssm", c("IT_FIXTURE.ini", "IT_OTHER.ini")))
  expect_error(packFixture(Root, dryRun = TRUE), "ssmDir .*ssm holds 0 IT_[*][.]ini files; its source model needs exactly one")
  writeLines(c("[calculation]", "investigation_time = 50.0", "[output]", "poes = 0.1 1.5"), IT)
  expect_error(packFixture(Root, dryRun = TRUE), "IT_FIXTURE[.]ini: output[.]poes must hold probabilities in \\(0, 1\\)")
  writeLines(c("[calculation]", "investigation_time = fifty", "[output]", "poes = 0.1"), IT)
  expect_error(packFixture(Root, dryRun = TRUE), "calculation[.]investigation_time must be one number > 0")
  writeLines(c("[calculation]", "investigation_time = 50", "[output]", "poes = 0.1"), IT)
  expect_error(packFixture(Root, "disaggregation", dryRun = TRUE), "disaggregation[.]poes_disagg is missing")
  writeLines(c("[output]", "poes = 0.1", "poes = 0.2"), IT)
  expect_error(packFixture(Root, dryRun = TRUE), "output[.]poes is declared twice")
  # A key the channel does not read is named, not ignored.
  writeLines(c("[calculation]", "investigation_time = 50", "truncation_level = 2", "[erf]", "width_of_mfd_bin = 0.2",
               "[output]", "poes = 0.1"), IT)
  expect_error(packFixture(Root, dryRun = TRUE),
               paste0("IT_FIXTURE[.]ini: calculation[.]truncation_level, erf[.]width_of_mfd_bin is not read; the file ",
                      "declares only calculation[.]investigation_time, output[.]poes, disaggregation[.]poes_disagg, ",
                      "disaggregation[.]num_rlzs_disagg"))
  # Comma-separated probabilities of the file are compared with poesExtra by value.
  writeLines(c("[calculation]", "investigation_time = 50", "[output]", "poes = 0.00995, 0.0952, 0.393"), IT)
  editCalc(file.path(Root, "specs", "calcs", "classical", "M.json"), function(x) { x$poesExtra <- "0.00995"; x })
  expect_error(packFixture(Root, dryRun = TRUE), "poesExtra repeats output[.]poes: 0[.]00995$")
  expect_false(dir.exists(file.path(Root, "run")))
})

test_that("the recipe's regions are those of the sources of its source tree", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- file.path(Root, "specs", "calcs", "classical", "M.json")
  editCalc(Calc, function(x) { x$TRT$SIF <- "SIF"; x })
  expect_error(packFixture(Root, dryRun = TRUE),
               "TRT of the recipe \\(ASC, SCC, SIF\\) differs from the tectonic regions of the sources of ssmLT[.]xml \\(ASC, SCC\\); without sources: SIF")
  # A region is the text the source declares, which the engine matches with
  # the GMM tree: a region name stops the package although TRTMAP knows it.
  writeLines(sub('tectonicRegion="ASC"', 'tectonicRegion="Active Shallow Crust"',
                 readLines(file.path(Root, "ssm", "model", "alternative.xml")), fixed = TRUE),
             file.path(Root, "ssm", "model", "alternative.xml"))
  editCalc(Calc, function(x) { x$TRT$SIF <- NULL; x })
  expect_error(packFixture(Root, dryRun = TRUE), "; missing: Active Shallow Crust$")
  unlink(file.path(Root, "ssm", "model", "alternative.xml"))
  expect_error(packFixture(Root, dryRun = TRUE), "Source of ssmLT[.]xml not readable: .*alternative[.]xml")
})

test_that("the regions of a source file are read from its text, in either quote style", {
  FILE <- tempfile(fileext = ".xml")
  on.exit(unlink(FILE), add = TRUE)
  writeLines(c("<nrml><sourceModel>",
               "<areaSource id=\"1\" tectonicRegion=\"ASC\"/><pointSource id=\"2\" tectonicRegion = 'SCC'/>",
               "<pointSource id=\"3\" tectonicRegion=\"ASC\"/>", "</sourceModel></nrml>"), FILE)
  expect_identical(.readSourceRegions(FILE), c("ASC", "SCC"))
})

test_that("truncation_level is TRUNCATION when the recipe declares none, and random_seed is required only to sample", {
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- file.path(Root, "specs", "calcs", "classical", "M.json")
  editCalc(Calc, function(x) { x$job$calculation$truncation_level <- NULL; x$job$general$random_seed <- NULL; x })
  packFixture(Root, VS30 = 760)
  Job <- zipJob(file.path(Root, "run", "classical", "M", "M.S.760.zip"))
  expect_true("truncation_level = 3" %in% Job)
  expect_false(any(startsWith(Job, "random_seed")))
  expect_true("number_of_logic_tree_samples = 0" %in% Job)
  editCalc(Calc, function(x) { x$job$logic_tree <- list(number_of_logic_tree_samples = 2); x })
  expect_error(packFixture(Root, VS30 = 760), "job[.]general[.]random_seed is missing: the logic tree is sampled \\(2 of [0-9]+ paths\\)")
  editCalc(Calc, function(x) { x$job$general$random_seed <- 23; x })
  packFixture(Root, VS30 = 760)
  Job <- zipJob(file.path(Root, "run", "classical", "M", "M.S.760.zip"))
  expect_true(all(c("random_seed = 23", "number_of_logic_tree_samples = 2") %in% Job))
})

test_that("a scenario package carries its engine inputs and sidecars", {
  skip_on_cran()
  Python <- tryCatch(esteva:::.resolveHazardlibPython(), error = function(e) NULL)
  skip_if(is.null(Python), "no interpreter with OpenQuake hazardlib")
  Root <- copyPackFixture(tempfile("pack-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  dir.create(file.path(Root, "specs", "calcs", "scenario", "S"), recursive = TRUE)
  Calc <- file.path(Root, "specs", "calcs", "scenario", "S", "M.json")
  jsonlite::write_json(list(
    modelID = "M", mode = "scenario", description = "fixture", gmmDir = "gmm", TRT = list(SCC = "SCC"),
    ruptureBase = list(lon = -70.6, lat = -33.2, dep = 15, mag = 6.5, rake = 90, strike = 10, dip = 45,
                       msr = "WC1994", occurrenceRate = 1, multiplicity = 1),
    ruptureVariants = list(list(variantID = "base")),
    job = list(general = list(concurrent_tasks = 0), erf = list(rupture_mesh_spacing = 2),
               calculation = list(random_seed = 42, maximum_distance = 300, truncation_level = 3,
                                  number_of_ground_motion_fields = 1, intensity_measure_types = "PGA, SA(1.0)"),
               output = list(export_dir = "outputs/"))), Calc, auto_unbox = TRUE, digits = I(17))
  Effects <- suppressMessages(packOpenQuake(site = file.path(Root, "specs", "sites", "S.json"), calc = Calc,
                                            root = Root, VS30 = 760))
  FILE <- file.path(Root, Effects$path)
  expect_identical(names(zipMembers(FILE)), sort(c("gmmLT_SCC.xml", "gmm_stats.csv", "job.ini", "rupture_distances.csv",
                                                    "rupture_variants.csv", "ruptures.csv", "site_model.csv")))
  Site <- read.csv(unz(FILE, "site_model.csv"))
  expect_identical(Site$vs30measured, 0L)
  expect_match(grep("^description", zipJob(FILE), value = TRUE), "VS30s=760 OQT_MODE=SCENARIO OQT_SIG=[0-9a-f]{16}[.]$")
  editCalc(Calc, function(x) { x$ruptureBase$msr <- NULL; x })
  expect_error(packOpenQuake(site = file.path(Root, "specs", "sites", "S.json"), calc = Calc, root = Root,
                              VS30 = 760), "ruptureBase[.]msr is missing")
})

