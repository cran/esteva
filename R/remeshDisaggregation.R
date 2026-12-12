# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Remesh a magnitude-distance disaggregation on a return-period grid
#'
#' Places the contributions of a disaggregation, exported at the engine's
#' probability levels, on the requested return periods (chapter
#' "Source-resolved products", the proposed formulation): a requested
#' `TR` is an exported level when `1 - exp(-IT / TR)`,
#' rounded to six significant digits as OpenQuake writes it, equals the
#' exported `POE`; native contributions, zeros included, are kept; the
#' others are interpolated linearly between the logarithms of the positive
#' contributions and of their return periods, and are zero outside that span.
#' @param table Table with `TR` (years), `POE`, `IT` (years) and `p`, the
#'   contribution of a cell; every other column but `AEP` identifies the
#'   cell (for instance `imt`, `Mw`, `R`, `Tn`).
#' @param TR Requested return periods in years, finite and positive.
#' @return A new data.table without key: the cell columns, `TR` and `p`, one
#'   row per cell and requested return period, in the order in which the
#'   cells first appear and, within a cell, in the order of `TR`. A cell with
#'   a single positive contribution places it at the requested `TR` nearest
#'   in logarithm.
#' @details Stops when a column is missing, when `TR` is not finite and
#'   positive, on invalid native levels (`TR`, `IT` not finite and positive,
#'   `POE` outside (0, 1), `p` not finite or negative), with several
#'   investigation times or repeated `POE`, when two requested `TR` share
#'   one exported `POE`, with repeated native levels in a cell, and when a
#'   requested `TR` lies outside a cell's native range. Reads and writes
#'   nothing; `table` is not modified.
#' @examples
#' Native <- data.frame(Tn = 0, Mw = c(6, 7), R = 10, IT = 50,
#'                      TR = 100, POE = signif(-expm1(-50 / 100), 6), p = c(.2, .3))
#' remeshDisaggregation(Native, TR = 100)
#' @export
remeshDisaggregation <- function(table, TR) {
  Required <- c("TR", "POE", "IT", "p")
  if (!is.data.frame(table) || !all(Required %in% names(table))) {
    stop("table is missing columns: ", paste(setdiff(Required, names(table)), collapse = ", "))
  }
  if (!is.numeric(TR) || !length(TR) || any(!is.finite(TR) | TR <= 0)) {
    stop("TR must contain finite positive return periods")
  }
  DT <- as.data.table(table)
  if (DT[, any(!is.finite(TR) | TR <= 0 | !is.finite(POE) |
                 POE <= 0 | POE >= 1 | !is.finite(IT) | IT <= 0 |
                 !is.finite(p) | p < 0)]) {
    stop("Invalid native disaggregation return periods, probabilities or investigation time")
  }
  Target <- TR
  NativeCount <- uniqueN(DT$TR)
  Levels <- unique(DT[, .(TR, POE, IT)])
  if (uniqueN(Levels$IT) != 1L || anyDuplicated(Levels$POE)) {
    stop("Native disaggregation levels must have one investigation time and unique PoEs")
  }
  # OpenQuake export_disagg_csv uses %.5E: compare in the exported PoE
  # representation, not with an arbitrary tolerance in return-period years.
  PoE <- signif(-expm1(-Levels$IT[1L] / Target), digits = 6L)
  if (anyDuplicated(PoE)) {
    stop("Requested TR levels are indistinguishable at exported PoE precision")
  }
  IDX <- match(Levels$POE, PoE)
  Levels[!is.na(IDX), TR := Target[IDX[!is.na(IDX)]]]
  DT[Levels, on = .(POE, IT), TR := i.TR]

  COLS <- setdiff(names(DT), c("TR", "p", "POE", "AEP"))
  # The cell columns may carry any name, so each cell is remeshed by a
  # function that binds the requested grid here, never among the columns.
  remeshCell <- function(TR, p, cell) {
    IDX <- order(TR)
    NativeTR <- TR[IDX]
    NativeP <- p[IDX]
    if (anyDuplicated(NativeTR)) stop("Duplicate native disaggregation levels in a magnitude-distance cell")
    if (any(Target < min(NativeTR) | Target > max(NativeTR))) {
      stop("disaggregation coverage does not include all requested TR levels; missing: ",
           paste(Target[Target < min(NativeTR) | Target > max(NativeTR)], collapse = ", "),
           " (Tn=", cell$Tn, ")")
    }
    Positive <- NativeP > 0
    if (sum(Positive) >= 2L) {
      Remeshed <- exp(approx(
        x = log(NativeTR[Positive]), y = log(NativeP[Positive]),
        xout = log(Target), method = "linear", rule = 1
      )$y)
      # Outside the cell's positive span the native table carries zero.
      Remeshed[is.na(Remeshed)] <- 0
    }
    if (sum(Positive) == 1L) {
      Remeshed <- rep(0, length(Target))
      Remeshed[which.min(abs(log(Target) - log(NativeTR[Positive])))] <- NativeP[Positive]
    }
    if (sum(Positive) == 0L) Remeshed <- rep(0, length(Target))
    # Native levels are observations, including interior zeros; interpolation
    # applies only to target levels that were not exported directly.
    IDX <- match(Target, NativeTR)
    OK <- !is.na(IDX)
    Remeshed[OK] <- NativeP[IDX[OK]]
    list(TR = Target, p = Remeshed)
  }
  DT <- DT[, remeshCell(TR, p, .BY), by = COLS]

  .inform("moduleDetail", "Remeshed disaggregation: ", NativeCount, " native TR -> ", length(Target), " target TR",
          operation = "remeshDisaggregation", count = length(Target))
  DT
}
