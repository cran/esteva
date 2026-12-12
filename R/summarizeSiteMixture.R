# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Gauss-Hermite orders tried by the site refinement and the relative change
# that accepts one (the production sequence of the reference products).
SITEORDERS <- c(16L, 32L, 64L, 128L, 256L)
SITETOL <- 2e-3

#' Summarize the site-response mixture of a reference mixture
#'
#' Transforms a reference (rock) mixture to the site condition `VS30` with
#' the ST20 site-amplification model through the public API of `newmark`
#' (`newmark::refineSiteMixture()`, which integrates with
#' `integrateSiteMixture()` and compares orders with `summarizeMixture()`),
#' and summarizes the site mixture against the reference (chapter "AEP and
#' UHS composition").
#' @param mixture Reference mixture, as in [summarizeMixtureSpectrum()].
#' @param VS30 Target velocity of the site condition, one finite positive
#'   value in m/s.
#' @param Vref Reference velocity of `mixture`, one finite positive value in
#'   m/s.
#' @param nodes Whether to return the probability nodes of the site mixture.
#' @return A list. `report`: a new data.table ordered by `Tn` and `p` with
#'   `Tn`, `p`, `Sa` (the reference quantile or mean, g), `SaF` (the site
#'   quantile or mean, g), `AF` ([fitAmplificationFactor()] between the two)
#'   and `muLn` and `sigmaLn` of the logarithm of the site mixture.
#'   `mixture`: the site mixture of the accepted order. `order`: the accepted
#'   Gauss-Hermite order, one of 16, 32, 64, 128 and 256. `change`: the
#'   relative changes `all` and `mean` of the accepted order against the
#'   previous one, numerical evidence. With `nodes`, `nodes`: `Tn`, `u`, `w`
#'   and `SaF`, the site quantile at each Gauss-Legendre node, ordered by `Tn`
#'   and `u`. When `|VS30 - Vref| <= 1e-12` the reference is returned
#'   exactly: `SaF = Sa`, `AF = 1`, `mixture` the checked reference, `order`
#'   and `change` missing.
#' @details Stops when `VS30` or `Vref` is invalid, on the errors of the
#'   mixture check, and when no order is accepted (the error of
#'   `newmark::refineSiteMixture()`). Reads and writes nothing; `mixture` is
#'   not modified.
#' @examples
#' Mixture <- data.frame(Tn = c(0, 1), k = "A", muLn = log(c(0.3, 0.1)),
#'                       sigmaLn = 0.5, w = 1)
#' summarizeSiteMixture(Mixture, VS30 = 760, Vref = 760, nodes = FALSE)$report
#' @export
summarizeSiteMixture <- function(mixture, VS30, Vref, nodes = TRUE) {
  Rock <- .checkMixture(mixture)
  for (Velocity in list(VS30 = VS30, Vref = Vref)) {
    if (!is.numeric(Velocity) || length(Velocity) != 1L || !is.finite(Velocity) || Velocity <= 0) {
      stop("VS30 and Vref must be single finite positive velocities")
    }
  }
  if (.isReferenceVs30(VS30, Vref)) {
    Site <- summarizeMixtureSpectrum(Rock, nodes = nodes)
    OUT <- list(report = Site$report[, .(Tn, p, Sa, SaF = Sa, AF = 1, muLn, sigmaLn)], mixture = Rock,
                order = NA_integer_, change = c(all = NA_real_, mean = NA_real_))
    if (nodes) OUT$nodes <- Site$nodes[, .(Tn, u, w, SaF = Sa)]
    return(OUT)
  }
  Refined <- newmark::refineSiteMixture(Rock, VS30 = VS30, Vref = Vref, model = "ST20", levels = PTARGET,
                                        orders = SITEORDERS, tolerance = SITETOL)
  Reference <- summarizeMixtureSpectrum(Rock, nodes = FALSE)$report
  Site <- summarizeMixtureSpectrum(Refined$mixture, nodes = nodes)
  Report <- merge(Reference[, .(Tn, p, Sa)], Site$report[, .(Tn, p, SaF = Sa, muLn, sigmaLn)],
                  by = c("Tn", "p"), sort = FALSE)
  setorder(Report, Tn, p)
  Report[fitAmplificationFactor(Report[, .(Tn, p, Sa, SaF)]), on = c("Tn", "p"), AF := i.AF]
  setcolorder(Report, c("Tn", "p", "Sa", "SaF", "AF", "muLn", "sigmaLn"))
  OUT <- list(report = Report[], mixture = Refined$mixture, order = Refined$order, change = Refined$change)
  if (nodes) OUT$nodes <- Site$nodes[, .(Tn, u, w, SaF = Sa)]
  OUT
}
