# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Write a site or calculation template
#'
#' Writes a starter JSON for a site or an OpenQuake calculation from the
#' package templates into the spec directories of the project contract:
#' `path.sites` and `path.calcs` of `esteva.json` at `root`, or `sites` and
#' `calcs` there when the root has no contract. A site goes to
#' `<sites>/<ID>.json`, a classical or disaggregation calculation to
#' `<calcs>/<kind>/<ID>.json` and a scenario to
#' `<calcs>/scenario/<siteID>/<ID>.json`, unless `target` names another
#' path. A scenario belongs to one site: `siteID` names an existing
#' `<sites>/<siteID>.json` declaring the same `siteID`.
#' @param kind `"site"`, `"classical"`, `"scenario"` or `"disaggregation"`.
#' @param ID Identifier of the new spec: a letter followed by letters, digits,
#'   `_` or `-`.
#' @param siteID Owning site of a scenario; required for `kind = "scenario"`
#'   and rejected otherwise.
#' @param target Destination path instead of the one the contract gives.
#' @param force Whether an existing destination is replaced.
#' @param root Project root holding `esteva.json`.
#' @return Invisibly, the path written. The templates carry no
#'   `investigation_time`, `poes`, `poes_disagg`, `job.erf`,
#'   `truncation_level` or `random_seed`; they leave `null` the values only
#'   the project can decide (`lon` and `lat` of a site; the geometry and
#'   mechanism of `ruptureBase`, `random_seed`, `truncation_level` and
#'   `number_of_ground_motion_fields` of a scenario) and `REPLACE_WITH_*`
#'   placeholders. A note names the keys to complete and, for a classical
#'   or disaggregation recipe, the `IT_*.ini` of `ssmDir` that supplies its
#'   investigation time and probabilities and the values written when the
#'   recipe declares no `job.erf`, `truncation_level` or `random_seed`;
#'   `readSiteSpecification` and `readCalculationSpecification` reject the spec while any key stays
#'   `null`. Creates the spec directories and writes the file.
#' @examples
#' Root <- tempfile("project")
#' dir.create(Root)
#' writeSpecificationTemplate("site", "openpit", root = Root)
#' writeSpecificationTemplate("scenario", "S1", siteID = "openpit", root = Root)
#' list.files(Root, recursive = TRUE)
#' unlink(Root, recursive = TRUE)
#' @export
writeSpecificationTemplate <- function(kind, ID, siteID = NULL, target = NULL, force = FALSE, root) {
  if (!(length(kind) == 1L && kind %in% c("site", "classical", "scenario", "disaggregation"))) {
    stop("Invalid kind: ", paste(kind, collapse = ", "), call. = FALSE)
  }
  .checkID(ID, "ID")
  Dirs <- .readProjectDirectories(root)
  if (kind == "scenario") {
    if (is.null(siteID) || !nzchar(siteID)) stop("siteID is required for kind scenario", call. = FALSE)
    FILE <- file.path(Dirs[["sites"]], paste0(siteID, ".json"))
    if (!file.exists(FILE)) stop("Site file not found: ", FILE, call. = FALSE)
    if (!identical(trimws(jsonlite::fromJSON(FILE)$siteID), siteID)) {
      stop("Site file and siteID do not agree: ", FILE, call. = FALSE)
    }
  }
  if (kind != "scenario" && !is.null(siteID)) stop("siteID applies to kind scenario only", call. = FALSE)
  Target <- switch(kind,
                   site = file.path(Dirs[["sites"]], paste0(ID, ".json")),
                   scenario = file.path(Dirs[["calcs"]], kind, siteID, paste0(ID, ".json")),
                   file.path(Dirs[["calcs"]], kind, paste0(ID, ".json")))
  if (!is.null(target) && nzchar(target)) Target <- target
  if (file.exists(Target) && !isTRUE(force)) {
    stop("Target already exists: ", Target, "; use --force (force = TRUE) to replace it", call. = FALSE)
  }
  Action <- if (file.exists(Target)) "replaces" else "writes"
  Template <- system.file("templates", paste0("spec.", kind, ".json"), package = "esteva", mustWork = TRUE)
  Placeholder <- if (kind == "site") "REPLACE_WITH_siteID" else "REPLACE_WITH_modelID"
  Text <- gsub(Placeholder, ID, readLines(Template, warn = FALSE), fixed = TRUE)
  dir.create(dirname(Target), recursive = TRUE, showWarnings = FALSE)
  writeBin(charToRaw(paste0(Text, "\n", collapse = "")), Target)
  Nulls <- .listNullKeys(jsonlite::fromJSON(Template, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                                            simplifyMatrix = FALSE))
  POEs <- c(classical = "poes", disaggregation = "poes_disagg")[kind]
  Defaults <- paste0(names(ERF), " ", vapply(ERF, .formatScalar, ""), collapse = ", ")
  .inform("moduleNote", kind, ": ", Action, " ", Target,
          if (length(Nulls)) paste0("\nComplete before packing: ", paste(Nulls, collapse = ", ")),
          "\nEdit remaining REPLACE_WITH_* placeholders before packing.",
          if (!is.na(POEs)) paste0("\ninvestigation_time and ", POEs, " come from the IT_*.ini of ssmDir when packing; ",
                                   "poesExtra adds probabilities to them.\nWhen not declared: job.erf ", Defaults,
                                   "; truncation_level ", .formatScalar(TRUNCATION),
                                   "; job.general.random_seed is required when the logic tree is sampled."),
          operation = "init", path = Target)
  invisible(Target)
}
