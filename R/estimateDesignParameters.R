# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Estimate the design parameters of Section 21.4 from an MCER spectrum
#'
#' Derives `SMS`, `SM1`, `SDS` and `SD1` of ASCE/SEI 7-22 Section 21.4 from a
#' site-specific MCER spectrum (chapter "Design acceleration parameters"):
#' `SMS` is 0.9 times the maximum ordinate between 0.2 and 5 s, `SM1` the
#' larger of 0.9 times the maximum of `Tn * Sa` between 1 s and `T*` and the
#' ordinate at 1 s, and the design parameters are two thirds of them. `T*` is
#' 2 s above the lower bound of design site class C (442 m/s) and 5 s
#' otherwise or when `VS30` is unknown. The spectrum is interpolated linearly
#' and held constant beyond its end periods; each window is cut at the
#' largest period and searched at its ends, at the periods inside it and at
#' 256 logarithmically spaced periods.
#' @param Tn Periods in s, finite, non-negative and distinct, at least two.
#' @param Sa MCER ordinates in g at `Tn`, finite.
#' @param VS30 Site velocity in m/s, one positive value, or `NA`.
#' @return A new one-row data.table without key: `SDS`, `SD1`, `SMS` and
#'   `SM1` in g.
#' @details Stops on vectors of different or insufficient length, non-finite
#'   values, negative or repeated periods, an invalid `VS30` and non-finite
#'   parameters. A design spectrum supplied in place of the MCER spectrum is
#'   reduced twice. Reads and writes nothing.
#' @examples
#' estimateDesignParameters(Tn = c(0, 0.2, 0.5, 1, 2, 5),
#'                          Sa = c(0.4, 1.0, 0.9, 0.6, 0.3, 0.1), VS30 = 760)
#' @export
estimateDesignParameters <- function(Tn, Sa, VS30) {
  if (!is.numeric(Tn) || !is.numeric(Sa) || length(Tn) != length(Sa) || length(Tn) < 2L ||
      any(!is.finite(c(Tn, Sa))) || any(Tn < 0) || anyDuplicated(Tn)) {
    stop("Tn and Sa must be finite, of equal length >= 2, with distinct non-negative periods")
  }
  if (length(VS30) != 1L || !(is.na(VS30) || (is.numeric(VS30) && is.finite(VS30) && VS30 > 0))) {
    stop("VS30 must be one positive velocity or NA")
  }
  IDX <- order(Tn)
  x <- as.numeric(Tn)[IDX]
  y <- as.numeric(Sa)[IDX]
  fSa <- stats::approxfun(x, y, rule = 2)
  windowMax <- function(lo, hi, f) {
    hi <- min(hi, max(x))
    if (hi <= lo) return(f(lo))
    G <- sort(unique(c(lo, hi, x[x >= lo & x <= hi], exp(seq(log(lo), log(hi), length.out = 256L)))))
    max(f(G))
  }
  SMS <- 0.9 * windowMax(0.2, 5, fSa)
  TSTAR <- if (!is.na(VS30) && VS30 > DESIGNCLASSES[["C"]]) 2 else 5
  SM1 <- max(0.9 * windowMax(1, TSTAR, function(t) t * fSa(t)), fSa(1.0))
  if (!is.finite(SMS) || !is.finite(SM1)) {
    stop("invalid SMS or SM1 from the Sec. 21.4 derivation")
  }
  data.table(SDS = ASCE$designFraction * SMS, SD1 = ASCE$designFraction * SM1, SMS = SMS, SM1 = SM1)
}

# The MCER spectrum a design parameter derivation reads: pairs ordered by
# period, non-finite pairs dropped and a repeated period kept at its largest
# ordinate (the pair cleaning of the reference products).
.cleanDesignSpectrum <- function(Tn, Sa) {
  IDX <- order(Tn)
  x <- as.numeric(Tn)[IDX]
  y <- as.numeric(Sa)[IDX]
  MASK <- is.finite(x) & is.finite(y)
  x <- x[MASK]
  y <- y[MASK]
  if (length(x) < 1L) {
    stop("no valid (Tn, Sa) pair after cleaning")
  }
  OUT <- data.table(Tn = x, Sa = y)
  if (anyDuplicated(x)) {
    OUT <- OUT[, .(Sa = max(Sa)), by = Tn]
  }
  if (nrow(OUT) < 2L) {
    stop("need >= 2 (Tn, Sa) pairs after cleaning")
  }
  OUT
}
