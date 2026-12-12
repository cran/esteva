# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The probability grammar of spectra and mixtures, one owner each: the seven
# fractile levels, their two-decimal labels, the labels of a spectrum (the
# seven fractiles and "mean") and the normalization of a label.
PTARGET <- c(0.05, 0.10, 0.16, 0.50, 0.84, 0.90, 0.95)

.formatP <- function(x) sprintf("%.2f", x)

PLABELS <- c(.formatP(PTARGET), "mean")

# Labels as two-decimal text, "mean" in any case; an invalid or unsupported
# label stops with the name of the data. Text that is not a number becomes NA
# and is rejected on the next line, so the coercion warning carries no
# information.
.normalizeProbability <- function(x, name = "p") {
  OUT <- trimws(as.character(x))
  Mean <- !is.na(OUT) & tolower(OUT) == "mean"
  Quantile <- suppressWarnings(as.numeric(OUT[!Mean]))
  if (any(!is.finite(Quantile) | Quantile <= 0 | Quantile >= 1)) {
    stop(name, " contains an invalid probability label")
  }
  IDX <- match(Quantile, PTARGET)
  if (anyNA(IDX)) {
    stop(name, " contains an unsupported probability level")
  }
  OUT[Mean] <- "mean"
  OUT[!Mean] <- .formatP(PTARGET[IDX])
  OUT
}
