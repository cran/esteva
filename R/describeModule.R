# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Describe the installed module
#'
#' Diagnoses the installation of the esteva command without repairs; the
#' installed command prints this report for `esteva doctor`. Every check runs
#' even when another one fails, so the report is always complete.
#' @param resources The resource directory of the installed command,
#'   `PREFIX/libexec/esteva`, or `NULL` outside an installed product, where the
#'   checks that read it fail.
#' @return A list with `schema` (1), `package`, `version` (the version that
#'   loads), `summary` and `checks`. Each check has `name`, `required`,
#'   `status` (`ok`, `warn` or `fail`) and `detail`, its result or the reason
#'   it failed. The required checks are `library` (the version that loads is
#'   the one of `lib/DESCRIPTION`), `exports` (the exports that
#'   `install/requirements.R` declares exist), `packages` (the packages it
#'   declares load), `tools` (the tools it declares are on `PATH`) and
#'   `receipt` (the files that the receipt `install.json` records keep their
#'   MD5). `hazardlib` (an interpreter imports OpenQuake hazardlib, which the
#'   `gmpe` and `ssm` steps and the scenario packages need) and `zip` (the zip
#'   program of [packOpenQuake()] is on `PATH`) are not required: they give
#'   `warn` where a required check gives `fail`. `summary` holds `status`,
#'   `fail` when a required check fails and `ok` otherwise. Reads `resources`
#'   and the files of its receipt and starts the Python interpreter of the
#'   `hazardlib` check; writes nothing.
#' @examples
#' # Outside an installed command the checks of the installation fail with
#' # their reason, and the report stays complete.
#' Report <- describeModule()
#' Report$summary$status
#' vapply(Report$checks, function(x) paste(x$name, x$status), "")
#' @export
describeModule <- function(resources = NULL) {
  Checks <- list()
  # A failing check reports its condition as the detail, so the report is
  # always complete; a check that is not required warns instead of failing.
  check <- function(name, required, expr) {
    Checks[[length(Checks) + 1L]] <<- tryCatch(
      list(name = name, required = required, status = "ok", detail = force(expr)),
      error = function(e) {
        list(name = name, required = required, status = if (required) "fail" else "warn", detail = conditionMessage(e))
      })
  }
  # The installed command supplies its resource directory; an R call outside
  # it has none.
  runtime <- function(path) {
    if (is.null(resources)) stop("no installed resources: run the installed command")
    FILE <- file.path(resources, path)
    if (!file.exists(FILE)) stop("missing installed resource ", FILE)
    FILE
  }
  listed <- function(x) if (length(x)) paste(x, collapse = ", ") else "(none declared)"
  declared <- function(field) {
    as.character(source(runtime("install/requirements.R"), local = new.env(parent = baseenv()))$value[[field]])
  }
  Version <- as.character(utils::packageVersion("esteva"))
  check("library", TRUE, {
    Declared <- unname(read.dcf(runtime("lib/DESCRIPTION"), fields = "Version")[1L, 1L])
    if (!identical(Version, Declared)) stop("esteva ", Version, " loads; lib/DESCRIPTION declares ", Declared)
    paste("esteva", Version, "loads")
  })
  check("exports", TRUE, {
    Exports <- declared("exports")
    Missing <- setdiff(Exports, getNamespaceExports("esteva"))
    if (length(Missing)) stop("missing: ", listed(Missing))
    paste(length(Exports), "declared exports present")
  })
  check("packages", TRUE, {
    Packages <- declared("packages")
    Missing <- Packages[!vapply(Packages, requireNamespace, logical(1L), quietly = TRUE)]
    if (length(Missing)) stop("do not load: ", listed(Missing))
    paste("load:", listed(Packages))
  })
  check("tools", TRUE, {
    Tools <- declared("tools")
    Missing <- Tools[!nzchar(Sys.which(Tools))]
    if (length(Missing)) stop("not on PATH: ", listed(Missing))
    paste("on PATH:", listed(Tools))
  })
  check("receipt", TRUE, {
    Record <- jsonlite::read_json(runtime("install.json"), simplifyVector = TRUE)
    if (!identical(Record$package$name, "esteva")) stop("the receipt names ", Record$package$name)
    # The receipt records each path relative to the prefix, two levels above
    # resources, with the MD5 of its bytes.
    Files <- file.path(dirname(dirname(resources)), Record$file)
    Sums <- vapply(Files, function(x) if (file.exists(x)) digest(file = x, algo = "md5") else NA_character_, "",
                   USE.NAMES = FALSE)
    Changed <- Record$file[is.na(Sums) | Sums != Record$md5]
    if (length(Changed)) stop("changed or missing: ", listed(Changed))
    paste(length(Record$file), "files keep their recorded MD5")
  })
  check("hazardlib", FALSE, paste("OpenQuake hazardlib imports in", .resolveHazardlibPython()))
  check("zip", FALSE, {
    # utils::zip() runs this program for packOpenQuake().
    Program <- Sys.getenv("R_ZIPCMD", "zip")
    Found <- Sys.which(Program)
    if (!nzchar(Found)) stop("the zip program ", Program, " (R_ZIPCMD, or zip) is not on PATH")
    paste("zip program:", unname(Found))
  })
  Failed <- vapply(Checks, function(x) x$required && x$status == "fail", logical(1L))
  list(schema = 1L, package = "esteva", version = Version,
       summary = list(status = if (any(Failed)) "fail" else "ok"), checks = Checks)
}
