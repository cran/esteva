# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Quantile p of a lognormal mixture in natural-log parameterization, with
# positive weights w of any sum: the algorithm of newmark::summarizeMixture,
# whose contract (weights summing to one, PGA present, one mixture per
# period) excludes the per-model medians of the scenario spectra and the
# GMPE grid that read it here.
.solveMixtureQuantile <- function(muLn, sigmaLn, w, p) {
  Weights <- w / sum(w)
  CDF <- function(x) {
    Terms <- ifelse(
      sigmaLn > 0,
      pnorm((x - muLn) / sigmaLn),
      as.numeric(x >= muLn)
    )
    sum(Weights * Terms)
  }
  Scale <- pmax(sigmaLn, 1)
  Lower <- min(muLn - 12 * Scale)
  Upper <- max(muLn + 12 * Scale)
  if (all(sigmaLn > 0)) {
    Root <- uniroot(
      function(x) CDF(x) - p,
      lower = Lower,
      upper = Upper,
      tol = 1e-12
    )$root
    return(exp(Root))
  }
  for (i in seq_len(100L)) {
    Middle <- (Lower + Upper) / 2
    if (CDF(Middle) >= p) Upper <- Middle else Lower <- Middle
  }
  exp(Upper)
}

#' Summarize the GMM spectra of a scenario mixture
#'
#' Reduces the GMM mixture of a scenario cell, whose components are the pairs
#' of a rupture variant and a GMM branch, to one spectrum per GMM, the median
#' of the mixture of its rupture variants with their weights normalized at
#' each period, and to the spectrum of the ensemble, the seven quantiles and
#' the mean of the whole mixture (chapter "Scenario mixtures and the MCE
#' envelope").
#' @param mixture A mixture as in [summarizeMixtureSpectrum()] whose component
#'   labels `k` have the form `rupture:gsim`, as the `GmmMixture` leaf of
#'   [buildScenarioTables()].
#' @return A new data.table without key ordered by `model`, `Tn` and `p`:
#'   `model`, the GMM label (the gsim text without square brackets and one
#'   pair of enclosing parentheses) or `"ensemble"`; `Tn` (s); `p`, `"0.50"`
#'   in the GMM rows and the seven labels and `"mean"` in the ensemble rows;
#'   `Sa` (g), the median of the GMM or the quantile or mean of the ensemble.
#'   Marginal statistics at each period.
#' @details Stops on the errors of the mixture check, when a label `k` does not
#'   have the form `rupture:gsim` and when a GMM label is empty or
#'   `"ensemble"`. Reads and writes nothing; `mixture` is not modified.
#' @examples
#' Mixture <- data.frame(Tn = c(0, 1), k = "0:[A]", muLn = log(c(0.3, 0.1)),
#'                       sigmaLn = 0.5, w = 1)
#' summarizeGMMSpectra(Mixture)
#' @export
summarizeGMMSpectra <- function(mixture) {
  Mixture <- .checkMixture(mixture)
  if (Mixture[, any(!grepl("^[^:]+:.+", k))]) {
    stop("Scenario GMM components require rupture:GMM identities")
  }
  Mixture[, model := .extractGMMLabel(sub("^[^:]+:", "", k))]
  if (Mixture[, any(!nzchar(model) | model == "ensemble")]) {
    stop("Invalid scenario GMM model identity")
  }
  OUT <- Mixture[, .(p = .formatP(0.50), Sa = .solveMixtureQuantile(muLn, sigmaLn, w / sum(w), 0.50)), by = .(model, Tn)]
  Ensemble <- summarizeMixtureSpectrum(Mixture, nodes = FALSE)$report[, .(model = "ensemble", Tn, p, Sa)]
  OUT <- rbindlist(list(OUT, Ensemble), use.names = TRUE)
  setorder(OUT, model, Tn, p)
  OUT[]
}
