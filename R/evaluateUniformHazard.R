# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Evaluate the uniform hazard ordinates of hazard curves
#'
#' Inverts each hazard curve at the requested return periods: the ordinate
#' is interpolated linearly between the logarithms of return period and
#' intensity of the curve's tabulated points (chapter "AEP and UHS
#' composition").
#' @param curves Table with `TR` (years), `Sa` (g) and the columns named by
#'   `by`, one row per point of each curve; for instance the result of
#'   [readHazardCurves()]. Other columns are ignored.
#' @param TR Requested return periods in years, finite and positive.
#' @param by Columns that identify a curve, such as `Tn` and `p`; distinct and
#'   other than `TR` and `Sa`.
#' @return A new data.table without key: the `by` columns, `TR` and `Sa` (g),
#'   one row per curve and requested return period, in the order in which
#'   the curves first appear and, within a curve, in the order of `TR`. Only
#'   the points with finite positive `TR` and `Sa` enter a curve; points that
#'   share a return period keep the greatest `Sa`, with a message when they
#'   differ. A requested `TR` within `max(0.5, 1e-4 max|TR|)` of the curve's
#'   range takes the end ordinate.
#' @details Stops when `by` or the columns are invalid, when `TR` is not
#'   finite and positive, when a curve has fewer than two usable points or
#'   return periods, or when a requested `TR` lies outside a curve's range
#'   beyond that margin. Reads and writes nothing; `curves` is not modified.
#' @examples
#' Curve <- data.frame(Tn = 0, p = "mean", TR = c(100, 1000), Sa = c(0.1, 0.4))
#' evaluateUniformHazard(Curve, TR = c(100, 316.2278, 1000), by = c("Tn", "p"))
#' @export
evaluateUniformHazard <- function(curves, TR, by) {
  if (!is.character(by) || anyDuplicated(by) || any(by %in% c("TR", "Sa"))) {
    stop("by must name distinct columns other than TR and Sa")
  }
  if (!is.data.frame(curves) || !all(c("TR", "Sa", by) %in% names(curves))) {
    stop("curves must be a table with columns TR, Sa and ", paste(by, collapse = ", "))
  }
  if (!is.numeric(TR) || !length(TR) || any(!is.finite(TR) | TR <= 0)) {
    stop("TR must contain finite positive return periods")
  }
  # A column of curves may carry any name, so the requested return periods
  # are bound in this function and never looked up among the columns.
  Target <- TR
  evaluate <- function(TR, Sa, curve) .evaluateCurve(TR, Sa, Target, curve)
  as.data.table(curves)[, evaluate(TR, Sa, .BY), by = by]
}

.evaluateCurve <- function(TR, Sa, Target, curve) {
  Label <- paste(vapply(names(curve), function(x) paste0(x, "=", as.character(curve[[x]])), character(1)),
                 collapse = ", ")
  DT <- data.table(TR = as.numeric(TR), Sa = as.numeric(Sa))[is.finite(TR) & TR > 0 & is.finite(Sa) & Sa > 0]
  if (nrow(DT) < 2L) {
    stop("Need at least two positive (TR, Sa) points for ", Label, ".")
  }
  setorder(DT, TR)
  if (anyDuplicated(DT$TR)) {
    DT <- DT[, .(Sa = max(Sa), nSa = uniqueN(signif(Sa, 12))), by = TR]
    if (any(DT$nSa > 1L)) {
      .inform("moduleDetail", "Collapsing duplicate TR nodes by keeping max Sa in ", Label, ".",
              operation = "evaluateUniformHazard")
    }
    DT <- DT[, .(TR, Sa)]
    setorder(DT, TR)
  }
  if (nrow(DT) < 2L) {
    stop("Need at least two unique TR nodes for ", Label, ".")
  }
  Lower <- min(DT$TR)
  Upper <- max(DT$TR)
  Margin <- max(0.5, 1e-4 * max(c(abs(DT$TR), abs(Target))))
  if (min(Target) < Lower - Margin || max(Target) > Upper + Margin) {
    stop("Requested TR grid [", signif(min(Target), 8), ", ", signif(max(Target), 8),
         "] exceeds imported curve range [", signif(Lower, 8), ", ", signif(Upper, 8),
         "] for ", Label, ". Expand the imported POE grid or narrow the requested TR instead of extrapolating.")
  }
  LogSa <- stats::approx(x = log(DT$TR), y = log(DT$Sa), xout = log(pmin(pmax(Target, Lower), Upper)),
                         method = "linear", ties = "ordered")$y
  if (any(!is.finite(LogSa))) {
    stop("Interpolation failed for ", Label, ".")
  }
  data.table(TR = Target, Sa = exp(LogSa))
}
