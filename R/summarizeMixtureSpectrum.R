# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Gauss-Legendre probability nodes of the mixture summaries: GLORDER nodes u
# on (0, 1) with weights w, from the symmetric tridiagonal Jacobi matrix
# (Golub-Welsch).
GLORDER <- 1024L

GLNODES <- local({
  i <- seq_len(GLORDER - 1L)
  J <- matrix(0, GLORDER, GLORDER)
  J[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
  J[cbind(i + 1L, i)] <- J[cbind(i, i + 1L)]
  E <- eigen(J, symmetric = TRUE)
  IDX <- order(E$values)
  OUT <- data.table(u = (E$values[IDX] + 1) / 2, w = E$vectors[1L, IDX]^2)
  if (OUT[, any(!is.finite(u) | u <= 0 | u >= 1)] || OUT[, uniqueN(u)] != GLORDER) {
    stop("Invalid probability quadrature at n=", GLORDER)
  }
  OUT[]
})

# The mixture columns, copied and checked: finite parameters, positive
# weights summing to one at every period, PGA present and one row per
# (Tn, k); ordered by Tn and k.
.checkMixture <- function(mixture) {
  COLS <- c("Tn", "k", "muLn", "sigmaLn", "w")
  mixture <- as.data.table(mixture)
  if (!all(COLS %in% names(mixture))) {
    stop("GmmMixture is missing columns: ", paste(setdiff(COLS, names(mixture)), collapse = ", "))
  }
  mixture <- mixture[, ..COLS]
  mixture[, k := as.character(k)]
  if (mixture[, any(!is.finite(Tn) | Tn < 0 | !is.finite(muLn) |
                      !is.finite(sigmaLn) | sigmaLn < 0 |
                      !is.finite(w) | w <= 0)] ||
      mixture[, any(is.na(k) | !nzchar(as.character(k)))]) {
    stop("GmmMixture contains invalid analytic parameters")
  }
  if (!any(mixture$Tn == 0)) {
    stop("GmmMixture has no PGA rows (Tn == 0)")
  }
  if (anyDuplicated(mixture[, .(Tn, k)])) {
    stop("GmmMixture contains duplicate (Tn, k) rows")
  }
  WeightSums <- mixture[, .(weightSum = sum(w)), by = Tn]
  if (WeightSums[, any(abs(weightSum - 1) > 1e-12)]) {
    stop("GmmMixture weights must sum to one at every Tn")
  }
  setorder(mixture, Tn, k)
  mixture[]
}

#' Summarize a lognormal mixture spectrum
#'
#' Reduces a spectrum represented, period by period, as a finite mixture of
#' lognormal components to its seven quantiles and analytic mean (chapter
#' "AEP and UHS composition"). Quantiles and mean come from
#' `newmark::summarizeMixture()`: each quantile is the generalized inverse of
#' the mixture distribution function and the mean is
#' `sum(w * exp(muLn + sigmaLn^2 / 2))`.
#' @param mixture Table with `Tn` (s), `k` (component label), `muLn` and
#'   `sigmaLn` (natural-log location and scale, `sigmaLn >= 0`) and `w`
#'   (positive weights summing to one at every period), one row per
#'   `(Tn, k)`, PGA included. Any mixture qualifies: rock, site or design.
#' @param nodes Whether to return the Gauss-Legendre probability nodes.
#' @return A list. `report`: a new data.table ordered by `Tn` and `p` with
#'   `Tn`; `p`, the labels `"0.05"` to `"0.95"` and `"mean"`; `Sa` (in the
#'   units of the mixture, normally g), the quantile or the mean; and `muLn`
#'   and `sigmaLn`, the mean and standard deviation of the logarithm of the
#'   mixture, the component's own parameters when it has one. With `nodes`,
#'   also `nodes`: `Tn`, `u` (the 1024 Gauss-Legendre nodes on (0, 1)), `w`
#'   (their weights) and `Sa` (the quantile at `u`), ordered by `Tn` and `u`.
#'   Marginal statistics at each period; they describe no joint spectrum.
#' @details Stops when a column is missing, a parameter is invalid, the
#'   weights do not sum to one, PGA is absent or `(Tn, k)` repeats. Reads and
#'   writes nothing; `mixture` is not modified.
#' @examples
#' Mixture <- data.frame(Tn = c(0, 1), k = "A", muLn = log(c(0.3, 0.1)),
#'                       sigmaLn = 0.5, w = 1)
#' summarizeMixtureSpectrum(Mixture, nodes = FALSE)$report
#' @export
summarizeMixtureSpectrum <- function(mixture, nodes = TRUE) {
  Mixture <- .checkMixture(mixture)
  if (!is.logical(nodes) || length(nodes) != 1L || is.na(nodes)) {
    stop("nodes must be one non-missing logical value")
  }
  Levels <- if (nodes) sort(unique(c(PTARGET, GLNODES$u))) else PTARGET
  Labels <- as.character(Levels)
  if (anyDuplicated(Labels)) {
    stop("probability levels are not distinct as text")
  }
  DT <- newmark::summarizeMixture(Mixture, levels = Levels)
  DT[, u := Levels[match(level, Labels)]]
  OUT <- DT[u %in% PTARGET, .(Tn, p = .formatP(u), Sa)]
  OUT <- rbindlist(list(OUT, DT[level == "mean", .(Tn, p = "mean", Sa)]), use.names = TRUE)
  Moments <- Mixture[, {
    if (.N == 1L) {
      list(muLn = muLn[[1L]], sigmaLn = sigmaLn[[1L]])
    } else {
      Weights <- w / sum(w)
      MeanLn <- sum(Weights * muLn)
      VarianceLn <- sum(Weights * (sigmaLn^2 + muLn^2)) - MeanLn^2
      list(muLn = MeanLn, sigmaLn = sqrt(max(VarianceLn, 0)))
    }
  }, by = Tn]
  OUT <- Moments[OUT, on = "Tn"][, .(Tn, p, Sa, muLn, sigmaLn)]
  setorder(OUT, Tn, p)
  if (!nodes) {
    return(list(report = OUT[]))
  }
  Nodes <- merge(GLNODES, DT[!is.na(u), .(Tn, u, Sa)], by = "u", allow.cartesian = TRUE, sort = FALSE)
  setorder(Nodes, Tn, u)
  list(report = OUT[], nodes = Nodes[, .(Tn, u, w, Sa)])
}
