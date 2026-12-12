# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The interpreter that carries OpenQuake hazardlib: an explicit
# ESTEVA_PYTHON, the configured venv (OQ_VENV or the packaged default), the
# newest autodiscovered ~/opt/openquake/oq-*/.venv, or PATH, where Windows
# tries `python` first because its `python3` may be the Store alias stub. The
# choice is vetted by importing hazardlib and returned; nothing is written to
# the session's environment.
.resolveHazardlibPython <- function() {
  Python <- Sys.getenv("ESTEVA_PYTHON")
  Venv <- Sys.getenv("OQ_VENV", Sys.getenv("ESTEVA_OQ_VENV_DEFAULT"))
  if (!nzchar(Python) && !nzchar(Venv) &&
      Sys.getenv("ESTEVA_DISABLE_OQ_VENV_AUTO") != "1") {
    DIR <- list.dirs(path.expand("~/opt/openquake"), recursive = FALSE)
    DIR <- DIR[grepl("^oq-[0-9]+(\\.[0-9]+){1,2}$", basename(DIR))]
    if (length(DIR)) {
      DIR <- DIR[order(numeric_version(sub("^oq-", "", basename(DIR))),
                       decreasing = TRUE)]
      for (s in DIR) {
        FILE <- file.path(s, ".venv", "bin", "activate")
        if (file.exists(FILE)) {
          Venv <- file.path(s, ".venv")
          break
        }
      }
    }
  }
  if (!nzchar(Python) && nzchar(Venv)) {
    FILE <- file.path(Venv, "bin", "python")
    if (.Platform$OS.type == "windows") FILE <- file.path(Venv, "Scripts", "python.exe")
    if (file.exists(FILE)) Python <- FILE
  }
  if (!nzchar(Python)) {
    Candidates <- c("python3", "python")
    if (.Platform$OS.type == "windows") Candidates <- c("python", "python3")
    for (s in Candidates) {
      FILE <- Sys.which(s)
      if (nzchar(FILE)) {
        Python <- unname(FILE)
        break
      }
    }
  }
  if (!nzchar(Python)) stop("Python not found in PATH")
  if (system2(Python, c("-c", shQuote("import openquake.hazardlib")),
              stdout = FALSE, stderr = FALSE) != 0L) {
    stop("hazardlib is unavailable in ", Python,
         "; set ESTEVA_PYTHON to an interpreter with OpenQuake hazardlib")
  }
  Python
}

# The interpreter of the remote client, which needs only the Python standard
# library: whatever `python3` (or `python`) the user has in PATH rather than
# the hazardlib venv; Windows tries `python` first because its `python3` may
# be the Store alias stub.
.resolvePython <- function() {
  Candidates <- c("python3", "python")
  if (.Platform$OS.type == "windows") Candidates <- rev(Candidates)
  for (s in Candidates) {
    FILE <- Sys.which(s)
    if (nzchar(FILE)) return(unname(FILE))
  }
  stop("Python not found in PATH", call. = FALSE)
}

# R's library path must not select a different libpython for the child: R sets
# LD_LIBRARY_PATH to its own library directories, and a venv built with
# --copies links libpython dynamically, so every extension module would fail
# to load. A child without NUMBA_CACHE_DIR gets a writable one under the
# session's temporary directory; the session's own environment is restored on
# exit. The result keeps system2()'s "status" attribute; the caller owns
# failure reporting.
.runPython <- function(python, script, args) {
  Ld <- Sys.getenv("LD_LIBRARY_PATH", unset = NA)
  if (!is.na(Ld)) {
    Sys.unsetenv("LD_LIBRARY_PATH")
    on.exit(Sys.setenv(LD_LIBRARY_PATH = Ld), add = TRUE)
  }
  if (!nzchar(Sys.getenv("NUMBA_CACHE_DIR"))) {
    DIR <- file.path(tempdir(), "esteva-numba-cache")
    dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
    Sys.setenv(NUMBA_CACHE_DIR = DIR)
    on.exit(Sys.unsetenv("NUMBA_CACHE_DIR"), add = TRUE)
  }
  suppressWarnings(system2(
    python,
    shQuote(c(script, args)),
    stdout = TRUE,
    stderr = TRUE
  ))
}
