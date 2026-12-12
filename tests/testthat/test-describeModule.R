# The report of describeModule() outside an installed command: the checks
# that read the resource directory fail with their reason and the report stays
# complete; hazardlib and zip, which are not required, warn instead of
# failing.

test_that("without resources the report is complete and its required checks fail", {
  Report <- describeModule()
  expect_identical(names(Report), c("schema", "package", "version", "summary", "checks"))
  expect_identical(Report$schema, 1L)
  expect_identical(Report$package, "esteva")
  expect_identical(Report$version, as.character(utils::packageVersion("esteva")))
  expect_identical(vapply(Report$checks, `[[`, "", "name"),
                   c("library", "exports", "packages", "tools", "receipt", "hazardlib", "zip"))
  expect_identical(vapply(Report$checks, `[[`, logical(1L), "required"), rep(c(TRUE, FALSE), c(5L, 2L)))
  for (Check in Report$checks[1:5]) {
    expect_identical(Check$status, "fail", info = Check$name)
    expect_identical(Check$detail, "no installed resources: run the installed command", info = Check$name)
  }
  for (Check in Report$checks[6:7]) {
    expect_true(Check$status %in% c("ok", "warn"), info = Check$name)
    expect_true(is.character(Check$detail) && length(Check$detail) == 1L, info = Check$name)
  }
  expect_identical(Report$summary, list(status = "fail"))
})

test_that("hazardlib and zip warn when what they look for is missing and pass when it is found", {
  skip_on_os("windows")
  Root <- tempfile("doctor-")
  dir.create(Root)
  Saved <- Sys.getenv(c("ESTEVA_PYTHON", "R_ZIPCMD"), unset = NA)
  on.exit({
    unlink(Root, recursive = TRUE)
    for (Name in names(Saved)) {
      if (is.na(Saved[[Name]])) Sys.unsetenv(Name)
      if (!is.na(Saved[[Name]])) do.call(Sys.setenv, stats::setNames(list(Saved[[Name]]), Name))
    }
  }, add = TRUE)
  # Shell executables stand in for the interpreter and the zip program.
  Found <- file.path(Root, "found")
  Lacking <- file.path(Root, "lacking")
  writeLines(c("#!/bin/sh", "exit 0"), Found)
  writeLines(c("#!/bin/sh", "exit 1"), Lacking)
  Sys.chmod(c(Found, Lacking), "0755")

  Sys.setenv(ESTEVA_PYTHON = Lacking, R_ZIPCMD = file.path(Root, "absent"))
  Checks <- describeModule()$checks[6:7]
  expect_identical(vapply(Checks, `[[`, "", "status"), c("warn", "warn"))
  expect_match(Checks[[1L]]$detail, paste("hazardlib is unavailable in", Lacking), fixed = TRUE)
  expect_identical(Checks[[2L]]$detail, paste0("the zip program ", file.path(Root, "absent"), " (R_ZIPCMD, or zip) is not on PATH"))

  Sys.setenv(ESTEVA_PYTHON = Found, R_ZIPCMD = Found)
  Checks <- describeModule()$checks[6:7]
  expect_identical(vapply(Checks, `[[`, "", "status"), c("ok", "ok"))
  expect_identical(Checks[[1L]]$detail, paste("OpenQuake hazardlib imports in", Found))
  expect_identical(Checks[[2L]]$detail, paste("zip program:", Found))
})
