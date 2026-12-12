# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The OpenQuake server operations. Each one hands lib/exec/remote.py explicit
# arguments, with the interpreter that .resolvePython finds, and reads its
# JSON lines: one record per row of its result, a {"warning": ...} record for
# a recoverable anomaly and an {"error": ...} record for a failure. The server
# decides every cell by the calculations that carry the package signature
# OQT_SIG and offer the export family the cell needs; no local record decides
# it.

RUNCOLUMNS <- c("mode", "modelID", "siteID", "Vs30", "path", "signature", "calcID", "status", "server", "serverSource")
EXTRACTCOLUMNS <- c("mode", "modelID", "siteID", "Vs30", "path", "action", "calcID", "server", "serverSource")

#' Submit the selected packages to an OpenQuake server
#'
#' Submits every selected package of the run directory whose signature has no
#' complete or unfinished calculation on the server, without waiting. A
#' complete calculation counts only when the server offers the export family
#' the cell needs: `hazard_curves` (classical), `disagg_mag_dist`
#' (disaggregation) or the scenario family. The parts of a disaggregation,
#' one package per probability, run one at a time: a part is not submitted
#' while a calculation of another part of the same model and site is
#' unfinished, and a later call submits it. A disaggregation package that
#' holds several probabilities is not submitted.
#' @param server HTTP(S) base URL of the server.
#' @param SSH Alias of the SSH configuration whose `openquake-webui.service`
#'   serves the engine; exactly one of `server` and `SSH` is given.
#' @param runDir Directory of the packages; `path.run` of the contract by
#'   default.
#' @param mode `"all"`, `"classical"`, `"disaggregation"` or `"scenario"`.
#' @param modelID,siteID,VS30 Cell selectors; `character()` selects every
#'   cell.
#' @param force Whether a completed calculation is repeated; an unfinished one
#'   is never duplicated.
#' @param root Project root holding `esteva.json`.
#' @return A new data.table, one row per selected package in the order of the
#'   run directory: `mode`, `modelID`, `siteID`, `Vs30` (directory token: the
#'   velocity of the cell, or the probability of a disaggregation part),
#'   `path` (the package, relative to `root`), `signature`, `calcID`,
#'   `status` (the state the server returns, `skipped` when a complete
#'   calculation existed, or `waiting`, without `calcID`, for a part held
#'   back), `server` (the effective server) and `serverSource` (how it was
#'   resolved). Sends HTTP requests and writes only the cell locks under
#'   `<runDir>/_remote/`.
#' @details A cell that fails does not stop the others; the operation then
#'   stops with the client's errors. When other cells returned rows, the
#'   condition `estevaPartialPublication` carries those rows in `effects`.
#' @examples
#' \dontrun{
#' # Requires an OpenQuake engine server and a project with its packages.
#' submitCalculations(server = "http://127.0.0.1:8800", mode = "classical", root = "project")
#' }
#' @export
submitCalculations <- function(server = NULL, SSH = NULL, runDir = NULL, mode = "all", modelID = character(),
                               siteID = character(), VS30 = character(), force = FALSE, root) {
  Target <- .buildServerArguments(server, SSH)
  Dirs <- .resolveRemoteDirectories(root, runDir)
  Records <- .runClient("run", c(Target, Dirs$args, .buildSelectionArguments(mode, modelID, siteID, VS30),
                                 if (isTRUE(force)) "--force"), partial = RUNCOLUMNS)
  .buildRecordTable(Records, RUNCOLUMNS)
}

#' Publish the complete calculations of the selected packages
#'
#' Downloads, for each selected cell, the complete calculation that carries
#' its package signature and publishes its export families under the output
#' directory: in `<mode>/<modelID>/<siteID>/<Vs30>` for a classical or
#' scenario cell, `disaggregation/<modelID>/<siteID>/<POE>` for a part of a
#' disaggregation, and `disaggregation/<modelID>/<siteID>` for a package or a
#' manual selection of a whole disaggregation.
#' @inheritParams submitCalculations
#' @param outputDir Destination of the exports; `path.output` of the contract
#'   by default.
#' @param calcID Calculation to publish. When it carries the signature of a
#'   selected package it must be exactly one; when it carries the signature
#'   of none, it is published as a manual selection in the cell that `mode`
#'   (`"classical"` or `"disaggregation"`), `modelID`, `siteID` and `Vs30`
#'   name with one value each, provided it is a complete calculation of that
#'   mode whose `VS30s` and `OQT_MODE` description marks, when present, name
#'   that cell, and its receipt records `selection` `"manual"` without a
#'   package SHA-256. `NULL` publishes the complete calculation with the highest
#'   identifier of each cell.
#' @param replace Whether the previous generation of a cell, with its
#'   receipt, moves to `<root>/legacy/` with its path relative to `root`
#'   before the new one is published; without it, a destination of another
#'   producer stops the extraction.
#' @return A new data.table, one row per file in publication order: `mode`,
#'   `modelID`, `siteID`, `Vs30`, `path` (relative to `root`), `action`
#'   (`writes`, `archives` for a file moved to `legacy/`, or `skipped` for a
#'   verified destination), `calcID`, `server` and `serverSource`. A cell
#'   without a complete calculation is a warning. Reads the server; writes the
#'   exports and `.oqt-remote.json` receipts, and moves files to `legacy/`.
#' @details A failure after something was published or moved stops with the
#'   condition `estevaPartialPublication`, whose `effects` holds those rows
#'   (`action` `writes` or `archives`); otherwise, verified destinations
#'   included, the client's error stops the operation.
#' @examples
#' \dontrun{
#' # Requires an OpenQuake engine server and a project with its packages.
#' extractCalculations(server = "http://127.0.0.1:8800", mode = "classical", root = "project")
#' }
#' @export
extractCalculations <- function(server = NULL, SSH = NULL, runDir = NULL, outputDir = NULL, mode = "all",
                                modelID = character(), siteID = character(), VS30 = character(), calcID = NULL,
                                replace = FALSE, root) {
  Target <- .buildServerArguments(server, SSH)
  Dirs <- .resolveRemoteDirectories(root, runDir)
  Output <- .resolvePath(outputDir %||% Dirs$dirs[["output"]], Dirs$root)
  Records <- .runClient("extract", c(Target, Dirs$args, "--output-dir", Output, .buildSelectionArguments(mode, modelID, siteID, VS30),
                                     if (!is.null(calcID)) c("--calc-id", as.character(calcID)),
                                     if (isTRUE(replace)) "--replace"),
                        partial = EXTRACTCOLUMNS)
  .buildRecordTable(Records, EXTRACTCOLUMNS)
}

#' List the server calculations of the selected packages
#'
#' @inheritParams submitCalculations
#' @return A new data.table, one row per selected package and server
#'   calculation that carries its signature (with `calcID` `NA` and `status`
#'   `none` for a package without one), in the order of the run directory and
#'   of the calculation identifiers, with the columns of
#'   `submitCalculations`. Reads the server; publishes nothing.
#' @examples
#' \dontrun{
#' # Requires an OpenQuake engine server and a project with its packages.
#' listCalculations(server = "http://127.0.0.1:8800", root = "project")
#' }
#' @export
listCalculations <- function(server = NULL, SSH = NULL, runDir = NULL, mode = "all", modelID = character(),
                             siteID = character(), VS30 = character(), root) {
  Target <- .buildServerArguments(server, SSH)
  Dirs <- .resolveRemoteDirectories(root, runDir)
  Records <- .runClient("extract", c("--list", Target, Dirs$args, .buildSelectionArguments(mode, modelID, siteID, VS30)))
  .buildRecordTable(Records, RUNCOLUMNS)
}

#' Describe one server calculation
#'
#' @inheritParams submitCalculations
#' @param calcID Identifier of the calculation.
#' @return A list with `server`, `serverSource`, `calculation` (the server's
#'   record), `oqparam` (its stored parameters when it is complete, else
#'   `NULL`) and `packages` (the cells and packages that carry its
#'   signature). Reads the server.
#' @examples
#' \dontrun{
#' # Requires an OpenQuake engine server and a project with its packages.
#' describeCalculation(42, server = "http://127.0.0.1:8800", root = "project")
#' }
#' @export
describeCalculation <- function(calcID, server = NULL, SSH = NULL, runDir = NULL, root) {
  Target <- .buildServerArguments(server, SSH)
  Dirs <- .resolveRemoteDirectories(root, runDir)
  .runClient("info", c(as.character(calcID), Target, Dirs$args))[[1L]]
}

#' Open the web interface of an OpenQuake server
#'
#' @inheritParams submitCalculations
#' @param browser Whether the browser is opened.
#' @return The checked URL. The client's diagnostics (the `Server:` line and,
#'   with `SSH`, the `SSH tunnel:` line) reach the console; the URL itself is
#'   only returned. With `SSH` the tunnel is kept open until the operation is
#'   interrupted, so the function does not return. Reads the server.
#' @examples
#' \dontrun{
#' # Requires an OpenQuake engine server.
#' openServer(server = "http://127.0.0.1:8800", browser = FALSE)
#' }
#' @export
openServer <- function(server = NULL, SSH = NULL, browser = TRUE) {
  Target <- .buildServerArguments(server, SSH)
  .runClient("webui", c(Target, if (!isTRUE(browser)) "--skip-browser"))[[1L]]$url
}

#' Describe an OpenQuake server
#'
#' @inheritParams submitCalculations
#' @return A list with `server` (the effective server), `serverSource` (how
#'   it was resolved), `engine` (the engine version), `api` (`"reachable"`),
#'   `submission` (`"not tested"`: nothing is submitted) and `client` (the
#'   paths of the Python interpreter and of `curl`, and whether NumPy, which
#'   `describeCalculation()` needs, is available). Reads the server; submits
#'   nothing.
#' @examples
#' \dontrun{
#' # Requires an OpenQuake engine server.
#' describeServer(server = "http://127.0.0.1:8800")
#' }
#' @export
describeServer <- function(server = NULL, SSH = NULL) {
  .runClient("check", .buildServerArguments(server, SSH))[[1L]]
}

.buildServerArguments <- function(server, SSH) {
  if (is.null(server) == is.null(SSH)) {
    stop("Name exactly one server: server = URL for an HTTP(S) endpoint, or SSH = HOST for an alias of the SSH ",
         "configuration whose openquake-webui.service serves the engine", call. = FALSE)
  }
  if (!is.null(server)) c("--server", server) else c("--ssh", SSH)
}

# The run directory and project root the client needs, as absolute paths,
# and the contract's directories for the caller.
.resolveRemoteDirectories <- function(root, runDir = NULL) {
  Root <- .resolveProjectRoot(root)
  Dirs <- .readProjectDirectories(Root)
  list(args = c("--run-dir", .resolvePath(runDir %||% Dirs[["run"]], Root), "--root", Root), root = Root, dirs = Dirs)
}

.buildSelectionArguments <- function(mode, modelID, siteID, VS30) {
  c("--mode", mode,
    if (length(modelID)) c("--model", paste(modelID, collapse = ",")),
    if (length(siteID)) c("--site", paste(siteID, collapse = ",")),
    if (length(VS30)) c("--vs30", paste(VS30, collapse = ",")))
}

# Runs one client operation and returns its records. Warning records become
# warnings; a failed run stops with its error records, as a partial
# publication when `partial` names the result columns and run returned rows
# or extract published or moved files; an interrupted client stops with
# status 130.
.runClient <- function(operation, args, partial = NULL) {
  Script <- system.file("exec", "remote.py", package = "esteva", mustWork = TRUE)
  # A nonzero exit is read from the status attribute and reported with the
  # client's own error records, not as system2's warning.
  OUT <- suppressWarnings(system2(.resolvePython(), shQuote(c(Script, operation, args, "--json")), stdout = TRUE,
                                  stderr = ""))
  Status <- attr(OUT, "status") %||% 0L
  Records <- lapply(OUT[nzchar(trimws(OUT))], jsonlite::fromJSON, simplifyVector = FALSE)
  for (Record in Records) if (!is.null(Record$warning)) warning(Record$warning, call. = FALSE)
  Errors <- unlist(lapply(Records, `[[`, "error"))
  Records <- Filter(function(x) is.null(x$warning) && is.null(x$error), Records)
  if (Status == 0L) return(Records)
  # The client exits 130 when it is interrupted; the command exits 130 too.
  if (Status == 130L) {
    stop(errorCondition(paste0("remote.py ", operation, " was interrupted"), class = "moduleFailure", status = 130L,
                        call = NULL))
  }
  Message <- if (length(Errors)) paste(Errors, collapse = "\n") else
    paste0("remote.py ", operation, " exited with status ", Status)
  Published <- if (operation == "run") Records else
    Filter(function(x) isTRUE(x$action %in% c("writes", "archives")), Records)
  if (!is.null(partial) && length(Published)) {
    stop(errorCondition(Message, class = PARTIALPUBLICATION, effects = .buildRecordTable(Published, partial),
                        call = NULL))
  }
  stop(Message, call. = FALSE)
}

# Records as a table with the declared columns: identifiers as text, calcID
# as an integer, a missing field as NA.
.buildRecordTable <- function(records, columns) {
  OUT <- lapply(setNames(columns, columns), function(Column) {
    Values <- lapply(records, function(x) x[[Column]] %||% NA)
    if (Column == "calcID") return(as.integer(unlist(Values)))
    as.character(unlist(Values))
  })
  as.data.table(OUT)
}
