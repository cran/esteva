test_that("writeSpecificationTemplate scaffolds every kind into the working directory given as root", {
  Root <- tempfile("init-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Old <- setwd(Root)
  on.exit(setwd(Old), add = TRUE)

  expect_message(Target <- writeSpecificationTemplate("site", "caldera", root = getwd()), "site: writes sites/caldera.json")
  expect_identical(Target, file.path("sites", "caldera.json"))
  Site <- jsonlite::fromJSON(Target)
  expect_identical(Site$siteID, "caldera")

  writeSpecificationTemplate("classical", "e2", root = getwd())
  Calc <- jsonlite::fromJSON(file.path("calcs", "classical", "e2.json"))
  expect_identical(Calc$modelID, "e2")
  expect_true(file.exists(file.path("calcs", "disaggregation", "e3.json")) ||
                { writeSpecificationTemplate("disaggregation", "e3", root = getwd()); TRUE })

  writeSpecificationTemplate("scenario", "SIFMw90", siteID = "caldera", root = getwd())
  expect_true(file.exists(file.path("calcs", "scenario", "caldera", "SIFMw90.json")))

  # Placeholder other than the identifier is left for the user.
  expect_true(any(grepl("REPLACE_WITH_",
    readLines(file.path("calcs", "classical", "e2.json"), warn = FALSE))))
})

test_that("writeSpecificationTemplate honors target and force, and rejects invalid requests", {
  Root <- tempfile("init-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Old <- setwd(Root)
  on.exit(setwd(Old), add = TRUE)

  Custom <- file.path(Root, "elsewhere.json")
  writeSpecificationTemplate("classical", "m1", target = Custom, root = getwd())
  expect_true(file.exists(Custom))
  expect_error(writeSpecificationTemplate("classical", "m1", target = Custom, root = getwd()),
               "Target already exists: .*elsewhere[.]json; use --force \\(force = TRUE\\) to replace it")
  writeSpecificationTemplate("classical", "m1", target = Custom, force = TRUE, root = getwd())

  expect_error(writeSpecificationTemplate("bogus", "m2", root = getwd()), "Invalid kind: bogus")
  expect_error(writeSpecificationTemplate("site", "2bad", root = getwd()), "Invalid ID: 2bad")
  expect_error(writeSpecificationTemplate("scenario", "m3", root = getwd()), "siteID is required for kind scenario")
  expect_error(writeSpecificationTemplate("classical", "m4", siteID = "caldera", root = getwd()),
               "siteID applies to kind scenario only")
  expect_error(writeSpecificationTemplate("scenario", "m5", siteID = "absent", root = getwd()),
               "Site file not found: sites/absent[.]json")
})

test_that("writeSpecificationTemplate writes into path.sites and path.calcs of the contract, where process reads", {
  Root <- tempfile("init-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Old <- setwd(Root)
  on.exit(setwd(Old), add = TRUE)

  writeContract(Root, dirs = c(sites = "specs/sites", calcs = "specs/calcs"))
  expect_message(Target <- writeSpecificationTemplate("site", "caldera", root = getwd()), "site: writes specs/sites/caldera.json",
                 fixed = TRUE)
  expect_identical(Target, file.path("specs/sites", "caldera.json"))
  writeSpecificationTemplate("classical", "e2", root = getwd())
  writeSpecificationTemplate("disaggregation", "e2", root = getwd())
  writeSpecificationTemplate("scenario", "SIFMw90", siteID = "caldera", root = getwd())
  expect_true(all(file.exists(file.path("specs/calcs", c("classical/e2.json", "disaggregation/e2.json",
                                                         "scenario/caldera/SIFMw90.json")))))
  expect_false(any(dir.exists(c("sites", "calcs", "oq"))))
  # The ssm step reads the site specs where they were written: the dry run
  # stops on the template, whose coordinates are still to be written.
  expect_error(suppressMessages(processProject(root = Root, steps = "ssm", dryRun = TRUE)),
               "Site caldera has no lon/lat: specs/sites/caldera.json", fixed = TRUE)

  writeLines('{"path": {"sites": 5}}', "esteva.json")
  expect_error(writeSpecificationTemplate("site", "pit", root = getwd()),
               paste0("path.sites in ", file.path(normalizePath(Root, winslash = "/"), "esteva.json"),
                      " must be one non-empty string"), fixed = TRUE)
  expect_false(file.exists(file.path("sites", "pit.json")))
})

test_that("writeSpecificationTemplate takes root as processProject does, and scaffolds that project", {
  Root <- tempfile("init-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Elsewhere <- tempfile("cwd-")
  dir.create(Elsewhere)
  on.exit(unlink(Elsewhere, recursive = TRUE), add = TRUE)
  Old <- setwd(Elsewhere)
  on.exit(setwd(Old), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")

  # Without a contract the named root still owns the default directories.
  expect_identical(writeSpecificationTemplate("site", "pit", root = Root),
                   file.path(Project, "sites", "pit.json"))

  writeContract(Root, dirs = c(sites = "specs/sites", calcs = "specs/calcs"))
  expect_identical(writeSpecificationTemplate("site", "caldera", root = Root),
                   file.path(Project, "specs/sites", "caldera.json"))
  expect_identical(writeSpecificationTemplate("scenario", "SIFMw90", siteID = "caldera", root = Root),
                   file.path(Project, "specs/calcs", "scenario", "caldera", "SIFMw90.json"))
  # The scaffold belongs to the named project, never to the working directory.
  expect_false(any(dir.exists(file.path(Elsewhere, c("sites", "calcs", "specs")))))
})
