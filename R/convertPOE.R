# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Convert a probability of exceedance to an annual rate and a return period
#'
#' Under Poisson occurrences, a probability of exceedance `POE` over the
#' investigation time `IT` corresponds to the annual exceedance rate
#' \eqn{AEP = -\ln(1 - POE) / IT} and the return period
#' \eqn{TR = IT / (-\ln(1 - POE))}.
#' @param POE Probabilities of exceedance in the investigation time.
#' @param IT Investigation time in years: one value, or one per `POE`.
#' @return A new data.table with one row per `POE`, in the order of `POE`:
#'   `AEP` in 1/year and `TR` in years. `POE` 0 gives `AEP = 0` and
#'   `TR = -Inf`, and `POE` 1 gives `AEP = Inf` and `TR = 0`. Reads and writes
#'   nothing.
#' @examples
#' convertPOE(c(0.1, 0.02), IT = 50)
#' @export
convertPOE <- function(POE, IT) {
  POE <- as.numeric(POE)
  IT <- .recycleIT(IT, length(POE))
  data.table(AEP = -log1p(-POE) / IT, TR = IT / -log1p(-POE))
}

# One finite positive investigation time per value.
.recycleIT <- function(IT, n) {
  IT <- as.numeric(IT)
  if (!(length(IT) %in% c(1L, n))) {
    stop("Investigation time must be scalar or match the data length.")
  }
  if (any(!is.finite(IT) | IT <= 0)) {
    stop("Investigation time must be finite and > 0.")
  }
  rep_len(IT, n)
}
