# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Evaluate the GMM tree of a gmpe recipe on its grid
#'
#' Evaluates every branch of the ground-motion logic tree of the recipe's
#' tectonic region type with OpenQuake hazardlib on the recipe's grid of
#' magnitude, epicentral distance and hypocentral depth, for the recipe's
#' rupture mechanism and site velocity.
#' @param calc Path of a gmpe recipe (`calcs/gmpe/<modelID>.json`). It
#'   declares `vs30` (m/s) and, in `rupture`, `rake`, `strike`, `dip` and
#'   `msr`; `intensity_measure_types`, when declared, admits PGA and SA(T)
#'   only, and without it the grid uses the IMT list of the classical
#'   calculation.
#' @return data.table with one row per grid point, branch and IMT, in the
#'   order of depth, magnitude, branch, IMT and distance: `Mw`, `Repi` (km),
#'   `dep` (km), `gsim` (branch), `w` (branch weight), `IMT`, `muLn` (natural
#'   log of the median acceleration in g) and `sigmaLn`, `tau` and `phi`
#'   (total, between-event and within-event standard deviations of the
#'   natural log). (Mw, dep) cells whose rupture plane hazardlib cannot build
#'   are absent and reported in a message.
#' @details Reads the recipe and computes the site depths `z1pt0` (m) and
#'   `z2pt5` (km) of the hybrid site model from its `vs30`; runs
#'   `gmpe_grid.py` with the interpreter that carries hazardlib and removes
#'   its temporary file on exit. Stops before running Python when the recipe
#'   is missing, lacks a required key or declares another IMT.
#' @examples
#' \dontrun{
#' # Requires a Python interpreter with OpenQuake hazardlib and the GMM seeds of
#' # the recipe's gmmDir.
#' evaluateGMMGrid("calcs/gmpe/GMPEASC.json")
#' }
#' @export
evaluateGMMGrid <- function(calc) {
  if (!file.exists(calc)) stop("GMPE recipe not found: ", calc)
  Recipe <- jsonlite::fromJSON(calc, simplifyVector = TRUE)
  Rupture <- Recipe[["rupture"]]
  Missing <- c("vs30", "rupture.rake", "rupture.strike", "rupture.dip", "rupture.msr")[c(
    is.null(Recipe[["vs30"]]), is.null(Rupture[["rake"]]), is.null(Rupture[["strike"]]),
    is.null(Rupture[["dip"]]), is.null(Rupture[["msr"]]))]
  if (length(Missing)) stop("GMPE recipe ", calc, " does not declare ", paste(Missing, collapse = ", "))
  IMTs <- Recipe[["intensity_measure_types"]]
  if (is.null(IMTs)) IMTs <- IMTS
  IMTs <- trimws(unlist(strsplit(as.character(IMTs), ",", fixed = TRUE)))
  IMTs <- IMTs[nzchar(IMTs)]
  # Any IMT other than PGA and SA(T) stops here, before hazardlib evaluates it.
  .resolveIMTPeriod(IMTs)
  Depths <- .computeSiteDepths(site = list(), VS30 = Recipe[["vs30"]])
  Python <- .resolveHazardlibPython()
  FILE <- tempfile("gmpe-grid-", fileext = ".csv")
  on.exit(unlink(FILE), add = TRUE)
  OUT <- .runPython(
    python = Python,
    script = system.file("exec", "gmpe_grid.py", package = "esteva", mustWork = TRUE),
    args = c("--calc-json", calc, "--output", FILE, "--imts", paste(IMTs, collapse = ","),
             "--z1pt0", sprintf("%.17g", Depths$z1pt0), "--z2pt5", sprintf("%.17g", Depths$z2pt5))
  )
  Status <- attr(OUT, "status")
  if (!is.null(Status) && Status != 0L) stop("gmpe_grid.py failed for ", calc, if (length(OUT)) ":\n", paste(OUT, collapse = "\n"))
  if (length(OUT)) .inform("moduleDetail", paste(OUT, collapse = "\n"), operation = "evaluateGMMGrid", path = calc)
  fread(FILE)
}
