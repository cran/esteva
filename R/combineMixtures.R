# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Combine the direct and site-response mixtures into the design mixture
#'
#' The design mixture of the chapter "AEP and UHS composition":
#' `G = OQWeight G_direct + (1 - OQWeight) G_site`, written as the union of
#' the components of both mixtures with weights `OQWeight w` and
#' `(1 - OQWeight) w`.
#' @param direct Mixture of the direct OpenQuake branch, as in
#'   [summarizeMixtureSpectrum()].
#' @param site Site-response mixture with the same periods.
#' @param OQWeight Weight of the direct branch, one finite value in \[0, 1\]; the
#'   `uhsOQWeight` of the project contract.
#' @return A new data.table with `Tn`, `k`, `muLn`, `sigmaLn` and `w`,
#'   ordered by `Tn` and `k`: the components of `direct` labelled `"oq:"`
#'   and of `site` labelled `"site:"` before their own label. With `OQWeight`
#'   1 or 0 it is the checked `direct` or `site` mixture alone.
#' @details Stops when `OQWeight` is invalid, on the errors of the mixture
#'   check and when the two mixtures have different periods. Reads and writes
#'   nothing; the inputs are not modified.
#' @examples
#' Direct <- data.frame(Tn = c(0, 1), k = "oq", muLn = log(c(0.3, 0.1)), sigmaLn = 0.5, w = 1)
#' Site <- data.frame(Tn = c(0, 1), k = "a", muLn = log(c(0.4, 0.2)), sigmaLn = 0.6, w = 1)
#' combineMixtures(Direct, Site, OQWeight = 0.5)
#' @export
combineMixtures <- function(direct, site, OQWeight) {
  if (!is.numeric(OQWeight) || length(OQWeight) != 1L ||
      !is.finite(OQWeight) || OQWeight < 0 || OQWeight > 1) {
    stop("OQWeight must be one finite value between 0 and 1")
  }
  OQ <- .checkMixture(direct)
  Site <- .checkMixture(site)
  if (!identical(sort(unique(OQ$Tn)), sort(unique(Site$Tn)))) {
    stop("OpenQuake and ST20 mixtures have different periods")
  }
  if (OQWeight == 1) return(OQ)
  if (OQWeight == 0) return(Site)
  OQ[, `:=`(k = paste0("oq:", k), w = OQWeight * w)]
  Site[, `:=`(k = paste0("site:", k), w = (1 - OQWeight) * w)]
  .checkMixture(rbindlist(list(OQ, Site), use.names = TRUE))
}
