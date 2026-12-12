# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Estimate the annual collapse rate of a fragility over a hazard curve
#'
#' Integrates a hazard curve with the density of a generic lognormal collapse
#' fragility anchored at an ordinate (chapter "Risk-targeted ground motion",
#' risk integral): the capacity has probability `collapseProbability` of
#' falling at or below `ordinate` and logarithmic deviation `beta`. The
#' integral is the trapezoidal sum over the supplied amplitudes, truncated to
#' their range.
#' @param Sa Amplitudes in g, finite, positive and strictly increasing, at
#'   least two.
#' @param AEP Annual exceedance rates of `Sa` in 1/year, finite and positive.
#' @param ordinate Amplitude in g at which the fragility has the probability
#'   `collapseProbability`, one finite positive value.
#' @param collapseProbability Probability of collapse at `ordinate`, one value
#'   in (0, 1).
#' @param beta Logarithmic standard deviation of the capacity, one finite
#'   positive value.
#' @return The annual collapse rate in 1/year, one finite positive number.
#' @details Stops on vectors of different or insufficient length, non-finite
#'   or non-positive values, a non-increasing `Sa`, an invalid ordinate,
#'   probability or deviation, and a non-finite or non-positive integral.
#'   Reads and writes nothing.
#' @examples
#' Sa <- exp(seq(log(0.005), log(3), length.out = 20))
#' estimateCollapseRate(Sa, AEP = 0.002 * (Sa / 0.1)^-2.5, ordinate = 0.2,
#'                      collapseProbability = 0.10, beta = 0.60)
#' @export
estimateCollapseRate <- function(Sa, AEP, ordinate, collapseProbability, beta) {
  if (!is.numeric(Sa) || !is.numeric(AEP) || length(Sa) != length(AEP) || length(Sa) < 2L ||
      any(!is.finite(c(Sa, AEP))) || any(Sa <= 0 | AEP <= 0) || is.unsorted(Sa, strictly = TRUE)) {
    stop("Sa and AEP must be finite positive vectors of equal length >= 2, Sa increasing")
  }
  if (!is.numeric(ordinate) || length(ordinate) != 1L || !is.finite(ordinate) || ordinate <= 0) {
    stop("ordinate must be one finite positive amplitude")
  }
  if (!is.numeric(collapseProbability) || length(collapseProbability) != 1L || !is.finite(collapseProbability) ||
      collapseProbability <= 0 || collapseProbability >= 1 ||
      !is.numeric(beta) || length(beta) != 1L || !is.finite(beta) || beta <= 0) {
    stop("collapseProbability must lie strictly between 0 and 1 and beta must be finite and positive")
  }
  n <- length(Sa)
  OUT <- stats::dlnorm(Sa, meanlog = log(ordinate) - stats::qnorm(collapseProbability) * beta, sdlog = beta) * AEP
  OUT <- sum(0.5 * (OUT[-1L] + OUT[-n]) * diff(Sa))
  if (!is.finite(OUT) || OUT <= 0) {
    stop("collapse integration produced an invalid rate")
  }
  OUT
}
