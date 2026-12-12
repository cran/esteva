# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Fit the mean-anchored lognormal surrogate of a spectrum
#'
#' Fits, period by period, the lognormal surrogate anchored on the mean of
#' the chapter "Lognormal surrogate of the spectral ordinate anchored on the
#' mean": the mean is preserved and the logarithmic dispersion is estimated
#' by the robust Huber fit to the seven fractiles.
#' @param spectrum Table with `Tn` (s), `p` and `Sa` (g): at every period,
#'   PGA (`Tn = 0`) included, one `"mean"` row and one row for each fractile
#'   0.05, 0.10, 0.16, 0.50, 0.84, 0.90 and 0.95, non-decreasing in `p`.
#'   Labels such as `"0.1"` and `"MEAN"` are read as `"0.10"` and `"mean"`;
#'   other columns are ignored.
#' @return A new data.table without key, one row per period ordered by `Tn`:
#'   `Tn`; `Sa`, the supplied mean (g), which is the representative value;
#'   `muLn` and `sigmaLn`, location and scale of the natural logarithm of the
#'   surrogate, with `exp(muLn + sigmaLn^2 / 2) = Sa`; and `fitResidual`, the
#'   largest `|q_fit / q - 1|` over the seven fractiles, numerical evidence of
#'   the fit and not a physical dispersion. esteva publishes this value
#'   as `fitErr` of `UHSRock`.
#' @details Stops when a column is missing, when `Tn` is not finite or is
#'   negative, without PGA rows, when `Sa` is not finite and positive, with an
#'   invalid or unsupported label, repeated `(Tn, p)` rows, a period without
#'   the eight labels or decreasing fractiles, when the fitted dispersion
#'   reaches `5 - 1e-6`, and when the fit does not preserve the mean within a
#'   relative error of 1e-12. Reads and writes nothing; `spectrum` is not
#'   modified.
#' @examples
#' P <- c(0.05, 0.10, 0.16, 0.50, 0.84, 0.90, 0.95)
#' Spectrum <- data.frame(Tn = 0, p = c(sprintf("%.2f", P), "mean"),
#'                        Sa = c(0.3 * exp(0.4 * qnorm(P) - 0.08), 0.3))
#' fitLognormalSpectrum(Spectrum)
#' @export
fitLognormalSpectrum <- function(spectrum) {
  Required <- c("Tn", "p", "Sa")
  if (!is.data.frame(spectrum) || !all(Required %in% names(spectrum))) {
    stop("spectrum is missing columns: ", paste(setdiff(Required, names(spectrum)), collapse = ", "))
  }
  DT <- as.data.table(spectrum)[, Required, with = FALSE]
  if (DT[, any(!is.finite(Tn) | Tn < 0)]) {
    stop("spectrum Tn must be finite and non-negative")
  }
  if (!any(DT$Tn == 0)) {
    stop("spectrum must include PGA rows with Tn == 0")
  }
  if (DT[, any(!is.finite(Sa) | Sa <= 0)]) {
    stop("spectrum Sa must be finite and strictly positive")
  }
  DT[, p := .normalizeProbability(p, "spectrum p")]
  if (anyDuplicated(DT[, .(Tn, p)])) {
    stop("spectrum has duplicate (Tn, p) rows")
  }
  if (DT[, .(valid = .N == length(PLABELS) && setequal(p, PLABELS)), by = Tn][, any(!valid)]) {
    stop("every Tn must contain mean plus ", paste(PLABELS[PLABELS != "mean"], collapse = ", "))
  }
  setorder(DT, Tn, p)
  Invalid <- DT[p != "mean", .(monotone = !is.unsorted(Sa)), by = Tn][monotone == FALSE]
  if (nrow(Invalid)) {
    stop("spectrum quantiles decrease with probability at Tn=", paste(Invalid$Tn, collapse = ", "))
  }
  OUT <- DT[, {
    Quantile <- Sa[p != "mean"]
    Probability <- as.numeric(p[p != "mean"])
    Mean <- Sa[p == "mean"]
    Sigma <- .fitLogScale(probability = Probability, quantile = Quantile, meanSa = Mean)
    Mu <- log(Mean) - Sigma^2 / 2
    .(Sa = Mean, muLn = Mu, sigmaLn = Sigma,
      fitResidual = max(abs(exp(Mu + Sigma * stats::qnorm(Probability)) / Quantile - 1)))
  }, by = Tn]
  Error <- OUT[, abs(exp(muLn + sigmaLn^2 / 2) / Sa - 1)]
  if (any(!is.finite(Error)) || max(Error) > 1e-12) {
    stop("fitted parameters do not preserve Sa")
  }
  OUT[]
}

# Mean-anchored Huber fit of the log scale at one period, probabilities in
# increasing order. The numerical contract is the one of the reference products.
.fitLogScale <- function(probability, quantile, meanSa) {
  # Each fractile below the median with its symmetric one above it.
  Pairs <- cbind(PTARGET, rev(PTARGET))[PTARGET < 0.5, , drop = FALSE]
  PairSigma <- apply(Pairs, MARGIN = 1L, FUN = function(levels) {
    log(quantile[[match(levels[[2L]], probability)]] / quantile[[match(levels[[1L]], probability)]]) /
      (2 * stats::qnorm(levels[[2L]]))
  })
  residual <- function(sigmaLn) {
    log(quantile / meanSa) - (sigmaLn * stats::qnorm(probability) - sigmaLn^2 / 2)
  }
  AUX <- residual(stats::median(PairSigma))
  Scale <- max(1.4826 * stats::median(abs(AUX - stats::median(AUX))), 0.02)
  objective <- function(sigmaLn) {
    Standardized <- residual(sigmaLn) / Scale
    Magnitude <- abs(Standardized)
    sum(ifelse(Magnitude <= 1.345, Standardized^2 / 2, 1.345 * Magnitude - 1.345^2 / 2))
  }
  Fit <- stats::optimize(f = objective, interval = c(0, 5), tol = 1e-12)
  Sigma <- Fit$minimum
  if (objective(0) <= Fit$objective + 1e-12) {
    Sigma <- 0
  }
  if (!is.finite(Sigma) || Sigma < 0 || Sigma >= 5 - 1e-6) {
    stop("period fit reached an invalid sigmaLn boundary")
  }
  Sigma
}
