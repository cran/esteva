# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Build the magnitude-distance table of one disaggregation cell
#'
#' Reproduces, with the name of the product, the leaf
#' `disagg/<modelID>/<siteID>/RMwTable.Rds` that the `rmw` step of esteva
#' publishes: the contributions of the mean member (or of each site
#' that exports a single realization), remeshed on the return periods `TR`
#' with [remeshDisaggregation()] and normalized within each period and
#' return period (chapter "Source-resolved products").
#' @param disaggregation The magnitude-distance disaggregation of the cell,
#'   as [readDisaggregation()] returns it.
#' @param IT Investigation time of the calculation in years, as read from
#'   the cell's hazard curves: the single `IT` of `disaggregation`.
#' @param modelID,siteID Model and site identifiers of the cell.
#' @param VS30 Velocity of the cell in m/s, stored as given; `SID` is
#'   `newmark::classifySite(VS30)`. The `rmw` step of esteva passes the
#'   integer 760.
#' @param TR Return periods in years; sorted and made unique.
#' @return A new data.table without key with `imt` (the exported IMT, PGA
#'   written `Sa(0.0)`), `Mw`, `R` (km), `Tn` (s), `IT`, `SID`, `Vs30`, `SM`
#'   (`"openquake"`), `TR` (years), `p`, the contribution normalized to sum
#'   one within each `(Tn, TR)` (a group of zeros stays zero), `ID` and
#'   `siteID`; rows in the order of the remeshed cells and of `TR`.
#' @details Stops when `IT` is not one finite positive value or differs from
#'   the investigation time of `disaggregation`, when no row remains, on the
#'   errors of [remeshDisaggregation()], and when the sum of a `(Tn, TR)`
#'   group is not finite or is negative. Reads and writes nothing;
#'   `disaggregation` is not modified.
#' @examples
#' \dontrun{
#' # Requires the exports of an OpenQuake disaggregation calculation.
#' Disagg <- readDisaggregation("data/esteva/output/disaggregation/M/S", IT = 50)
#' buildRMwTable(Disagg, IT = 50, "M", "S", VS30 = 760L, TR = c(475, 2475))
#' }
#' @export
buildRMwTable <- function(disaggregation, IT, modelID, siteID, VS30, TR) {
  if (!is.numeric(TR) || !length(TR) || any(!is.finite(TR) | TR <= 0)) {
    stop("TR must contain finite positive return periods")
  }
  if (!is.numeric(IT) || length(IT) != 1L || !is.finite(IT) || IT <= 0) {
    stop("IT must be one finite positive investigation time")
  }
  # The table already carries the investigation time its AEP and TR were
  # computed with; the argument may only restate it.
  if (!all(disaggregation[["IT"]] %in% IT)) {
    stop("IT = ", IT, " differs from the investigation time of disaggregation: ",
         paste(unique(disaggregation[["IT"]]), collapse = ", "))
  }
  SiteID <- siteID
  DT <- .prepareRMwRows(as.data.table(disaggregation), IT = IT, VS30 = VS30)
  if (!nrow(DT)) {
    stop("No magnitude-distance contributions for modelID=", modelID, " siteID=", siteID)
  }
  DT <- remeshDisaggregation(DT, TR = sort(unique(as.numeric(TR))))
  .normalizeContribution(DT)
  DT[, `:=`(ID = modelID, siteID = SiteID)]
  DT[]
}

# The rows of RMwTable before the remeshing, on a copy the caller owns: the
# mean member when exported, otherwise the sites that export a single
# member; PGA labelled Sa(0.0) in imt; and the cell columns SID, Vs30, SM and
# IT.
.prepareRMwRows <- function(DT, IT, VS30) {
  Velocity <- VS30
  Time <- IT
  DT <- if (any(DT$member == "mean")) DT[member == "mean"] else
    DT[, if (uniqueN(member) == 1L) .SD, by = c("lon", "lat")]
  if (!nrow(DT)) return(DT)
  DT[IMT == "PGA", IMT := "Sa(0.0)"]
  DT <- setnames(unique(DT[, c("IMT", "POE", "Mw", "R", "p", "Tn", "IT", "AEP", "TR")]), "IMT", "imt")
  DT[, `:=`(SID = newmark::classifySite(Velocity), Vs30 = Velocity, SM = "openquake", IT = Time)]
  DT[]
}

# Contributions normalized within each (Tn, TR) group, by reference on a
# table the caller owns; a group of zeros stays zero and a sum that is not
# finite or is negative stops.
.normalizeContribution <- function(DT) {
  Sums <- DT[, .(s = sum(p)), by = .(Tn, TR)]
  if (Sums[, any(!is.finite(s) | s < 0)]) {
    stop("RMw contribution sum is not finite or is negative in ", Sums[!is.finite(s) | s < 0, .N],
         " (Tn, TR) groups")
  }
  DT[, p := if (sum(p) > 0) p / sum(p) else p, by = .(Tn, TR)]
  invisible(DT)
}
