# A trivial shell executable stands in for the interpreter, so these cases
# need no OpenQuake, venv or hazardlib.
writeFakePython <- function(root) {
  FILE <- file.path(root, "python")
  writeLines(c(
    "#!/bin/sh",
    "printf 'arg=<%s>\\n' \"$@\"",
    "echo \"ld=${LD_LIBRARY_PATH-<unset>}\"",
    "exit ${ESTEVA_TEST_EXIT:-0}"
  ), FILE)
  Sys.chmod(FILE, "0755")
  FILE
}

test_that("the Python child never inherits R's LD_LIBRARY_PATH", {
  skip_on_os("windows")
  Root <- tempfile("python-")
  dir.create(Root)
  Previous <- Sys.getenv("LD_LIBRARY_PATH", unset = NA)
  on.exit({
    unlink(Root, recursive = TRUE)
    Sys.unsetenv("ESTEVA_TEST_EXIT")
    if (is.na(Previous)) Sys.unsetenv("LD_LIBRARY_PATH") else Sys.setenv(LD_LIBRARY_PATH = Previous)
  }, add = TRUE)
  Python <- writeFakePython(Root)
  Ld <- "/usr/lib/R/lib:/usr/lib/x86_64-linux-gnu"

  Sys.setenv(LD_LIBRARY_PATH = Ld)
  Arguments <- c("--input", "project with spaces.json", "owner's.json", "")
  OUT <- esteva:::.runPython(python = Python, script = "helper with spaces.py", args = Arguments)
  expect_true("ld=<unset>" %in% OUT)
  expect_identical(OUT[startsWith(OUT, "arg=<")],
                   paste0("arg=<", c("helper with spaces.py", Arguments), ">"))
  expect_identical(Sys.getenv("LD_LIBRARY_PATH"), Ld)

  Sys.setenv(ESTEVA_TEST_EXIT = "3")
  OUT <- esteva:::.runPython(python = Python, script = "helper.py", args = character())
  expect_identical(as.integer(attr(OUT, "status")), 3L)
  expect_true("ld=<unset>" %in% OUT)
  expect_identical(Sys.getenv("LD_LIBRARY_PATH"), Ld)
  Sys.unsetenv("ESTEVA_TEST_EXIT")

  Sys.unsetenv("LD_LIBRARY_PATH")
  OUT <- esteva:::.runPython(python = Python, script = "helper.py", args = character())
  expect_true("ld=<unset>" %in% OUT)
  expect_true(is.na(Sys.getenv("LD_LIBRARY_PATH", unset = NA)))
})
