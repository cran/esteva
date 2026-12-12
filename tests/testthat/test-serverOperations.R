# The server operations hand remote.py explicit arguments and read its JSON
# lines. A stand-in interpreter on PATH records the argument vector and
# prints the lines of ESTEVA_TEST_STDOUT, so no server is reached; the client
# itself has its own Python tests.

remoteStub <- function(root) {
  Bin <- file.path(root, "bin")
  dir.create(Bin, recursive = TRUE, showWarnings = FALSE)
  writeLines(c("#!/bin/sh",
               "printf '%s\\n' \"$@\" > \"$ESTEVA_TEST_ARGV\"",
               "[ -n \"$ESTEVA_TEST_STDOUT\" ] && cat \"$ESTEVA_TEST_STDOUT\"",
               "exit ${ESTEVA_TEST_EXIT:-0}"), file.path(Bin, "python3"))
  Sys.chmod(file.path(Bin, "python3"), "0755")
  Bin
}

withStub <- function(root, stdout = character(), exit = 0L, code) {
  Bin <- remoteStub(root)
  Argv <- file.path(root, "argv")
  Stdout <- file.path(root, "stdout")
  writeLines(stdout, Stdout)
  Previous <- Sys.getenv(c("PATH", "ESTEVA_TEST_ARGV", "ESTEVA_TEST_STDOUT", "ESTEVA_TEST_EXIT"), unset = NA)
  on.exit(for (Name in names(Previous)) {
    if (is.na(Previous[[Name]])) Sys.unsetenv(Name) else do.call(Sys.setenv, as.list(Previous[Name]))
  }, add = TRUE)
  Sys.setenv(PATH = paste(Bin, Sys.getenv("PATH"), sep = .Platform$path.sep),
             ESTEVA_TEST_ARGV = Argv, ESTEVA_TEST_STDOUT = Stdout, ESTEVA_TEST_EXIT = as.character(exit))
  Result <- force(code)
  list(result = Result, argv = readLines(Argv))
}

optionValue <- function(argv, option) argv[[match(option, argv) + 1L]]

RUN.columns <- c("mode", "modelID", "siteID", "Vs30", "path", "signature", "calcID", "status", "server", "serverSource")
EXTRACT.columns <- c("mode", "modelID", "siteID", "Vs30", "path", "action", "calcID", "server", "serverSource")

runLine <- function(calcID = 99, status = "executing") {
  paste0('{"mode":"classical","modelID":"M","siteID":"S","Vs30":"760","path":"engine/packages/classical/M/M.S.760.zip",',
         '"signature":"0123456789abcdef","calcID":', calcID, ',"status":"', status, '",',
         '"server":"http://127.0.0.1:8800","serverSource":"--server"}')
}

test_that("exactly one server is named before the client runs", {
  Root <- tempfile("remote-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  expect_error(submitCalculations(root = Root), "Name exactly one server")
  expect_error(submitCalculations(server = "http://127.0.0.1:8800", SSH = "host", root = Root), "Name exactly one server")
  expect_error(describeServer(), "Name exactly one server")
  expect_false(file.exists(file.path(Root, "argv")))
})

test_that("run hands the contract's run directory and the selection to the client", {
  skip_on_os("windows")
  Root <- tempfile("remote-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")
  writeContract(Root, dirs = c(run = "engine/packages", output = "engine/downloads"))
  OUT <- withStub(Root, runLine(), code = submitCalculations(server = "http://127.0.0.1:8800", modelID = c("M", "N"),
                                                               VS30 = "760", force = TRUE, root = Root))
  expect_identical(OUT$argv[1:2], c(system.file("exec", "remote.py", package = "esteva"), "run"))
  expect_identical(optionValue(OUT$argv, "--server"), "http://127.0.0.1:8800")
  expect_identical(optionValue(OUT$argv, "--run-dir"), file.path(Project, "engine/packages"))
  expect_identical(optionValue(OUT$argv, "--root"), Project)
  expect_identical(optionValue(OUT$argv, "--mode"), "all")
  expect_identical(optionValue(OUT$argv, "--model"), "M,N")
  expect_identical(optionValue(OUT$argv, "--vs30"), "760")
  # The client reads a disaggregation cell's velocity from its package (C1).
  expect_false(any(c("--site", "--vref") %in% OUT$argv))
  expect_true(all(c("--force", "--json") %in% OUT$argv))
  expect_identical(OUT$result, data.table(mode = "classical", modelID = "M", siteID = "S", Vs30 = "760",
                                          path = "engine/packages/classical/M/M.S.760.zip",
                                          signature = "0123456789abcdef", calcID = 99L, status = "executing",
                                          server = "http://127.0.0.1:8800", serverSource = "--server"))
  OUT <- withStub(Root, runLine(), code = submitCalculations(SSH = "tms9900", runDir = "elsewhere", root = Root))
  expect_identical(optionValue(OUT$argv, "--ssh"), "tms9900")
  expect_identical(optionValue(OUT$argv, "--run-dir"), file.path(Project, "elsewhere"))
  OUT <- withStub(Root, character(), code = submitCalculations(server = "http://127.0.0.1:8800", root = Root))
  expect_identical(names(OUT$result), RUN.columns)
  expect_identical(nrow(OUT$result), 0L)
})

test_that("a failed run reports the client's error", {
  skip_on_os("windows")
  Root <- tempfile("remote-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Lines <- c('{"error":"classical/M/S/760: HTTP transport failed"}', '{"error":"1 of 1 selected cells failed"}')
  expect_error(withStub(Root, Lines, exit = 1L, code = submitCalculations(server = "http://127.0.0.1:8800", root = Root)),
               "1 of 1 selected cells failed")
})

test_that("extract hands the output directory and --replace, and returns the effects", {
  skip_on_os("windows")
  Root <- tempfile("remote-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Project <- normalizePath(Root, winslash = "/")
  effect <- function(action, path) paste0('{"mode":"classical","modelID":"M","siteID":"S","Vs30":"760","path":"', path,
                                          '","action":"', action, '","calcID":99,"server":"http://127.0.0.1:8800",',
                                          '"serverSource":"--server"}')
  Lines <- c(effect("archives", "legacy/output/classical/M/S/760/hazard_curves.M.S.760.zip"),
             effect("writes", "output/classical/M/S/760/hazard_curves.M.S.760.zip"))
  OUT <- withStub(Root, Lines, code = extractCalculations(server = "http://127.0.0.1:8800", replace = TRUE, root = Root))
  expect_identical(optionValue(OUT$argv, "--run-dir"), file.path(Project, "run"))
  expect_identical(optionValue(OUT$argv, "--output-dir"), file.path(Project, "output"))
  expect_true("--replace" %in% OUT$argv)
  expect_identical(names(OUT$result), EXTRACT.columns)
  expect_identical(OUT$result$action, c("archives", "writes"))

  # A cell without a complete calculation is a warning, not a row.
  OUT <- withStub(Root, c('{"warning":"No complete server calculation: classical/M/S/1250"}', Lines[2]), code = {
    expect_warning(Effects <- extractCalculations(server = "http://127.0.0.1:8800", root = Root),
                   "No complete server calculation")
    Effects
  })
  expect_identical(OUT$result$action, "writes")

  # A failure after a publication is a partial publication carrying its effects.
  Condition <- tryCatch(withStub(Root, c(Lines, '{"error":"Result 7 returned HTTP 500"}'), exit = 1L,
                                 code = extractCalculations(server = "http://127.0.0.1:8800", replace = TRUE, root = Root)),
                        estevaPartialPublication = function(e) e)
  expect_s3_class(Condition, "estevaPartialPublication")
  expect_match(conditionMessage(Condition), "Result 7 returned HTTP 500")
  expect_identical(Condition$effects$action, c("archives", "writes"))
  # Without a publication the client's error is the error.
  expect_error(withStub(Root, '{"error":"Result 7 returned HTTP 500"}', exit = 1L,
                        code = extractCalculations(server = "http://127.0.0.1:8800", root = Root)),
               "Result 7 returned HTTP 500", class = "simpleError")
  # N1: a verified destination is not a publication; the partial publication
  # carries only the rows published or moved.
  Skipped <- effect("skipped", "output/classical/M/S/1250/hazard_curves.M.S.1250.zip")
  expect_error(withStub(Root, c(Skipped, '{"error":"Result 7 returned HTTP 500"}'), exit = 1L,
                        code = extractCalculations(server = "http://127.0.0.1:8800", root = Root)),
               "Result 7 returned HTTP 500", class = "simpleError")
  Condition <- tryCatch(withStub(Root, c(Skipped, Lines[2], '{"error":"Result 7 returned HTTP 500"}'), exit = 1L,
                                 code = extractCalculations(server = "http://127.0.0.1:8800", root = Root)),
                        estevaPartialPublication = function(e) e)
  expect_s3_class(Condition, "estevaPartialPublication")
  expect_identical(Condition$effects$action, "writes")
})

test_that("listCalculations lists packages and their calculations without publishing", {
  skip_on_os("windows")
  Root <- tempfile("remote-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  OUT <- withStub(Root, c(runLine(99, "complete"), runLine("null", "none")),
                  code = listCalculations(server = "http://127.0.0.1:8800", mode = "classical", root = Root))
  expect_identical(OUT$argv[2], "extract")
  expect_true(all(c("--list", "--json") %in% OUT$argv))
  expect_false("--output-dir" %in% OUT$argv)
  expect_identical(names(OUT$result), RUN.columns)
  expect_identical(OUT$result$calcID, c(99L, NA))
  expect_identical(OUT$result$status, c("complete", "none"))
})

test_that("info, webui and describeServer return the client's object", {
  skip_on_os("windows")
  Root <- tempfile("remote-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  OUT <- withStub(Root, '{"server":"http://127.0.0.1:8800","serverSource":"--server","calculation":{"id":99,"status":"complete"},"oqparam":null,"packages":[]}',
                  code = describeCalculation(99, server = "http://127.0.0.1:8800", root = Root))
  expect_identical(OUT$argv[2:3], c("info", "99"))
  expect_identical(OUT$result$calculation$id, 99L)
  OUT <- withStub(Root, '{"server":"http://127.0.0.1:8800","serverSource":"--server","engine":"3.26.2","api":"reachable"}',
                  code = describeServer(server = "http://127.0.0.1:8800"))
  expect_identical(OUT$argv[2], "check")
  expect_identical(OUT$result$engine, "3.26.2")
  OUT <- withStub(Root, '{"server":"http://127.0.0.1:8800","serverSource":"--server","url":"http://127.0.0.1:8800"}',
                  code = openServer(server = "http://127.0.0.1:8800", browser = FALSE))
  expect_true("--skip-browser" %in% OUT$argv)
  expect_identical(OUT$result, "http://127.0.0.1:8800")
})
