# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Index a source model against a set of sites
#'
#' Reads the source model a classical recipe points at through OpenQuake
#' hazardlib and returns, per source, its identity, tectonic region type,
#' magnitude-frequency distribution, logic-tree uncertainties of maximum
#' magnitude and a/b values, depths and geometry, and, per source and site,
#' the Joyner-Boore and rupture distances.
#' @param sourceTree Path of the source-model logic tree (XML); its source
#'   files are resolved against the tree's directory.
#' @param sites Table with `siteID`, `lon` and `lat` (decimal degrees).
#' @return List of two data.tables. `sources`: one row per source of every
#'   model file of the tree, in file order, with `sourceID`, `sourceName`,
#'   `sourceType`, `trt`, `file`, the MFD summary (`mfdType`, `aValue`,
#'   `bValue`, `minMag`, `maxMag`, `nMagBins`, `totalRate`), the uncertainty
#'   columns `mmaxLT*` and `abLT*` (values and weights joined with `|`),
#'   depths in km, geometry and the bounding box in degrees. `distances`: one
#'   row per source and site, in the order of the sources and then of the
#'   sites, with `hostKind`, `Rjb` and `Rrup` in km, the method in
#'   `distMethod` and the mesh or node spacing used, in km. A source with
#'   branch sets of its own receives only those; one without receives the
#'   branch sets without `applyToSources`.
#' @details Runs `ssm_index.py` with the interpreter that carries hazardlib
#'   and removes its temporary files on exit. Stops when the tree, a source
#'   file or a column of `sites` is missing, when a source file cannot be
#'   parsed, when the script fails or when it indexes no source.
#' @examples
#' \dontrun{
#' # Requires a Python interpreter with OpenQuake hazardlib and a source model.
#' indexSourceModel("ssm/model/ssmLT.xml",
#'                  data.frame(siteID = "S", lon = -70.3, lat = -33.2))
#' }
#' @export
indexSourceModel <- function(sourceTree, sites) {
  Tree <- path.expand(sourceTree)
  if (!file.exists(Tree)) stop("Source model tree not found: ", sourceTree)
  Sites <- as.data.table(sites)
  COLS <- c("siteID", "lon", "lat")
  if (!all(COLS %in% names(Sites))) stop("sites needs columns siteID, lon and lat")
  Sites <- Sites[, ..COLS]
  Python <- .resolveHazardlibPython()
  DIR <- tempfile("ssm-index-")
  dir.create(DIR)
  on.exit(unlink(DIR, recursive = TRUE), add = TRUE)
  FILE.sites <- file.path(DIR, "sites.json")
  FILE.sources <- file.path(DIR, "sources.csv")
  FILE.distances <- file.path(DIR, "distances.csv")
  writeBin(charToRaw(paste0(jsonlite::toJSON(Sites, auto_unbox = TRUE, digits = NA), "\n")), FILE.sites)
  OUT <- .runPython(
    python = Python,
    script = system.file("exec", "ssm_index.py", package = "esteva", mustWork = TRUE),
    args = c("--ssm-dir", dirname(Tree), "--ssm-file", basename(Tree),
             "--sites-json", FILE.sites,
             "--output", FILE.sources, "--output-dist", FILE.distances)
  )
  Status <- attr(OUT, "status")
  if (!is.null(Status) && Status != 0L) {
    stop("ssm_index.py failed for ", sourceTree, if (length(OUT)) ":\n", paste(OUT, collapse = "\n"))
  }
  if (length(OUT)) .inform("moduleDetail", paste(OUT, collapse = "\n"), operation = "indexSourceModel", path = sourceTree)
  Sources <- fread(FILE.sources, colClasses = list(character = "sourceID"))
  if (!nrow(Sources)) stop("ssm_index.py indexed no sources from ", sourceTree)
  list(sources = Sources,
       distances = fread(FILE.distances, colClasses = list(character = "sourceID")))
}
