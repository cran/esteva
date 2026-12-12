# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Search convention of the risk-targeted ordinate, the values the producer of the reference products
# fixed in .solveRTGM (those of the USGS calculator) and no caller varies:
# the resampling grid spans scaleMin to scaleMax times the uniform-hazard
# ordinate with a constant step in ln(a), and at most maxIterations trials
# stop at the relative tolerance of the target rate.
RTGMSEARCH <- list(scaleMin = 0.10, scaleMax = 10, step = log(1.05), tolerance = 0.01, maxIterations = 20L)

#' Solve the risk-targeted ordinate of a hazard curve
#'
#' Finds the ordinate whose generic lognormal collapse fragility, integrated
#' with the hazard curve, gives the target collapse probability within the
#' time horizon (chapter "Risk-targeted ground motion"). The first trial is
#' the uniform-hazard ordinate of `TR`, the second scales it by the ratio of
#' its collapse rate to the target rate, and the next ones interpolate at the
#' target rate in log-log scale over the trials already computed; the collapse
#' rate of each trial is [estimateCollapseRate()] over the curve resampled on
#' a grid with a constant step in ln(a), extended linearly in log-log scale
#' beyond the supplied amplitudes. The grid bounds, step, tolerance and number
#' of trials are an internal convention, the values of the USGS calculator.
#' @param Sa Amplitudes of the hazard curve in g, finite, positive and unique,
#'   at least two, in any order.
#' @param AEP Annual exceedance rates of `Sa` in 1/year, finite, positive and
#'   not increasing with `Sa`.
#' @param TR Return period in years of the uniform-hazard ordinate.
#' @param collapseProbability Probability of collapse at the ordinate, in
#'   (0, 1).
#' @param beta Logarithmic standard deviation of the capacity, positive.
#' @param targetProbability Target probability of collapse within
#'   `timeHorizon`, positive and below 1.
#' @param timeHorizon Time horizon of the target in years, positive.
#' @return A new one-row data.table without key: `RTGM`, the risk-targeted
#'   ordinate (g); `UHGM`, the uniform-hazard ordinate of `TR` (g);
#'   `riskCoefficient`, their quotient; `collapseRate`, the annual collapse
#'   rate of the last trial (1/year); `iterations`, the number of trials;
#'   `converged`, whether that rate is within the relative tolerance 0.01 of
#'   the target rate.
#' @details Stops on vectors of different or insufficient length, non-finite
#'   or non-positive values, repeated amplitudes, increasing rates, invalid
#'   `TR`, `targetProbability` or `timeHorizon`, an unresolved uniform-hazard
#'   ordinate, an invalid resampling or trial, and on the errors of
#'   [estimateCollapseRate()]. Reads and writes nothing.
#' @examples
#' Sa <- exp(seq(log(0.005), log(3), length.out = 20))
#' solveRiskTargetedOrdinate(Sa, AEP = 0.002 * (Sa / 0.1)^-2.5, TR = 2474.915822,
#'                           collapseProbability = 0.10, beta = 0.60,
#'                           targetProbability = 0.01, timeHorizon = 50)
#' @export
solveRiskTargetedOrdinate <- function(Sa, AEP, TR, collapseProbability, beta, targetProbability, timeHorizon) {
  if (!is.numeric(Sa) || !is.numeric(AEP) || length(Sa) != length(AEP) || length(Sa) < 2L) {
    stop("Sa and AEP must be numeric vectors of equal length >= 2")
  }
  if (any(!is.finite(Sa) | Sa <= 0) || any(!is.finite(AEP) | AEP <= 0)) {
    stop("Sa and AEP must be finite and strictly positive")
  }
  IDX <- order(Sa)
  Sa <- Sa[IDX]
  AEP <- AEP[IDX]
  if (anyDuplicated(Sa)) {
    stop("Sa values must be unique within one hazard curve")
  }
  if (any(diff(AEP) > 0)) {
    stop("AEP must not increase with Sa")
  }
  Settings <- c(TR, targetProbability, timeHorizon)
  if (!is.numeric(Settings) || length(Settings) != 3L || any(!is.finite(Settings) | Settings <= 0) ||
      targetProbability >= 1) {
    stop("TR, targetProbability (below 1) and timeHorizon must be single finite positive numbers")
  }

  Target <- -log1p(-targetProbability) / timeHorizon
  Anchor <- exp(.extrapolateCurve(log(AEP), log(Sa), log(1 / TR)))
  if (!is.finite(Anchor) || Anchor <= 0) {
    stop("uniform-hazard ordinate could not be resolved")
  }
  Bounds <- c(min(Anchor * RTGMSEARCH$scaleMin, min(Sa)), max(Anchor * RTGMSEARCH$scaleMax, max(Sa)))
  n <- ceiling(diff(log(Bounds)) / RTGMSEARCH$step)
  Grid <- c(exp(log(Bounds[[1L]]) + RTGMSEARCH$step * (seq_len(n) - 1L)), Bounds[[2L]])
  GridAEP <- exp(.extrapolateCurve(log(Sa), log(AEP), log(Grid)))
  if (any(!is.finite(Grid) | Grid <= 0) || any(!is.finite(GridAEP) | GridAEP <= 0)) {
    stop("hazard resampling produced invalid values")
  }

  # Order-dependent recurrence over at most maxIterations trials.
  Guess <- numeric(0)
  Risk <- numeric(0)
  v <- Anchor
  for (i in seq_len(RTGMSEARCH$maxIterations)) {
    if (i > 1L) {
      x <- Risk[[length(Risk)]] / Target
      if (abs(x - 1) <= RTGMSEARCH$tolerance) break
      v <- if (i == 2L) x * v else exp(.extrapolateCurve(log(Risk), log(Guess), log(Target)))
      if (!is.finite(v) || v <= 0) {
        stop("iteration produced an invalid ordinate")
      }
    }
    Guess <- c(Guess, v)
    Risk <- c(Risk, estimateCollapseRate(Sa = Grid, AEP = GridAEP, ordinate = v,
                                         collapseProbability = collapseProbability, beta = beta))
  }
  n <- length(Guess)
  data.table(RTGM = Guess[[n]], UHGM = Anchor, riskCoefficient = Guess[[n]] / Anchor, collapseRate = Risk[[n]],
             iterations = n, converged = abs(Risk[[n]] / Target - 1) <= RTGMSEARCH$tolerance)
}

# Piecewise-linear interpolation extended linearly beyond both ends, as
# scipy.interpolate.interp1d(kind = "linear", fill_value = "extrapolate")
# in the USGS reference; stats::approx() alone would hold the end values.
.extrapolateCurve <- function(x, y, xout) {
  IDX <- order(x)
  x <- x[IDX]
  y <- y[IDX]
  n <- length(x)
  OUT <- stats::approx(x, y, xout = xout, rule = 1, ties = "ordered")$y
  MASK <- xout < x[[1L]]
  if (any(MASK)) {
    OUT[MASK] <- y[[1L]] + (y[[2L]] - y[[1L]]) / (x[[2L]] - x[[1L]]) * (xout[MASK] - x[[1L]])
  }
  MASK <- xout > x[[n]]
  if (any(MASK)) {
    OUT[MASK] <- y[[n]] + (y[[n]] - y[[n - 1L]]) / (x[[n]] - x[[n - 1L]]) * (xout[MASK] - x[[n]])
  }
  OUT
}
