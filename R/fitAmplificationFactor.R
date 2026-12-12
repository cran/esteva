# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Fit the amplification factor between a rock and a site spectrum
#'
#' The published factor AF is the distribution of the ratio `F = SaF / Sa`
#' under the proposed formulation of the chapter "AEP and UHS
#' composition": rock and site spectra are reduced to their
#' mean-anchored lognormal surrogates ([fitLognormalSpectrum()]) and coupled
#' comonotonically, so that `ln F` has location `muLn(SaF) - muLn(Sa)` and
#' dispersion `|sigmaLn(SaF) - sigmaLn(Sa)|`.
#' @param spectrum Table with `Tn` (s), `p`, `Sa` (rock, g) and `SaF` (site,
#'   g), with the eight labels of [fitLognormalSpectrum()] at every period for
#'   both spectra. The labels are normalized once, with the grammar of that
#'   fit: `"0.1"` and `"MEAN"` are `"0.10"` and `"mean"`.
#' @return A new data.table without key, one row per `(Tn, p)` of `spectrum`,
#'   ordered by `Tn` and `p`: `Tn`, `p` (the canonical label), `AF` (the mean
#'   of the factor in the `"mean"` rows and its quantile in the fractile rows)
#'   and `muLn` and `sigmaLn` of `ln F`, propagation information. Equal
#'   spectra give `AF = 1` exactly.
#' @details Stops on the errors of [fitLognormalSpectrum()], when the
#'   dispersion `sigmaLn` reaches `2 qnorm(0.84)`, beyond which the 0.84
#'   quantile falls below the mean, and when a factor is not finite and
#'   positive. Reads and writes nothing; `spectrum` is not modified.
#' @examples
#' P <- c(0.05, 0.10, 0.16, 0.50, 0.84, 0.90, 0.95)
#' Spectrum <- data.frame(Tn = 0, p = c(sprintf("%.2f", P), "mean"),
#'                        Sa = c(0.3 * exp(0.4 * qnorm(P) - 0.08), 0.3),
#'                        SaF = c(0.45 * exp(0.5 * qnorm(P) - 0.125), 0.45))
#' fitAmplificationFactor(Spectrum)
#' @export
fitAmplificationFactor <- function(spectrum) {
  Required <- c("Tn", "p", "Sa", "SaF")
  if (!is.data.frame(spectrum) || !all(Required %in% names(spectrum))) {
    stop("spectrum is missing columns: ", paste(setdiff(Required, names(spectrum)), collapse = ", "))
  }
  DT <- as.data.table(spectrum)[, Required, with = FALSE]
  DT[, p := .normalizeProbability(p, "spectrum p")]
  Surface <- fitLognormalSpectrum(DT[, .(Tn, p, Sa = SaF)])
  Rock <- fitLognormalSpectrum(DT[, .(Tn, p, Sa)])
  Fit <- merge(
    x = Surface[, .(Tn, muLn, sigmaLn)],
    y = Rock[, .(Tn, muLn, sigmaLn)],
    by = "Tn",
    suffixes = c(".surface", ".rock"),
    sort = FALSE
  )
  Fit[, `:=`(
    muLn = muLn.surface - muLn.rock,
    sigmaLn = abs(sigmaLn.surface - sigmaLn.rock)
  )]
  if (Fit[, any(sigmaLn >= 2 * stats::qnorm(0.84))]) {
    stop("AF surrogate dispersion gap exceeds the coherent-family bound")
  }
  OUT <- Fit[, .(Tn, muLn, sigmaLn)][DT[, .(Tn, p)], on = "Tn"]
  OUT[, AF := exp(muLn + sigmaLn^2 / 2)]
  OUT[p != "mean", AF := exp(muLn + sigmaLn * stats::qnorm(as.numeric(p)))]
  if (OUT[, any(!is.finite(AF) | AF <= 0)]) {
    stop("AF lognormal-ratio fit produced invalid factors")
  }
  OUT <- OUT[, .(Tn, p, AF, muLn, sigmaLn)]
  setorder(OUT, Tn, p)
  OUT[]
}
