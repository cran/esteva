# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Build the direct leaves of one classical cell
#'
#' Reproduces, with the name of each product, the leaves that the `aep` step
#' of esteva publishes for one classical cell: the direct uniform
#' hazard spectra `uhs/<modelID>/<siteID>/<Vs30>/UHSTable.Rds`, the mean
#' hazard curves `AEPTable.Rds` beside them and, at the 760 m/s reference,
#' the rock mixture `uhs/<modelID>/<siteID>/UHSRock.Rds` (chapter "AEP and
#' UHS composition").
#' @param curves Hazard curves of the cell, as [readHazardCurves()] returns
#'   them: `lon`, `lat`, `depth`, `Tn`, `p`, `IT`, `Sa`, `POE`, `AEP`, `TR`.
#' @param modelID,siteID Model and site identifiers of the cell.
#' @param VS30 Velocity of the cell in m/s.
#' @param TR Return periods of the spectra in years; sorted and made unique.
#' @return A list. `UHSTable`: the direct spectra, with the columns `TR`,
#'   `Tn`, `p`, `Sa`, `SaF`, `AF`, `Vs30`, `Vref`, `ID`, `siteID`, `k`,
#'   `muLn`, `sigmaLn` and `w`, one row per `TR`, `Tn` and `p` (seven quantiles and the mean of the
#'   lognormal surrogate, `Sa = SaF` in g, `AF` missing). `AEPTable`: the mean
#'   curves with `lon`, `lat`, `depth`, `Sa`, `POE`, `AEP` (1/year), `TR`
#'   (years), `Tn`, `p = "mean"`, `ITo`, `Vref`, `Vs30`, `ID` and `siteID`.
#'   `UHSRock`: at the reference velocity, the one-component rock mixture by
#'   `TR` and `Tn` with its `fitErr`; `NULL` elsewhere. `calibration`: `TR`,
#'   `Tn`, `Sa`, `k`, `muLn`, `sigmaLn`, `w` and `fitErr`, the residual
#'   `fitResidual` of [fitLognormalSpectrum()].
#' @details Only curves with at least two finite positive return periods
#'   enter the spectra and only the mean curves enter `AEPTable`; the `std`
#'   rows of [readHazardCurves()] enter neither. Stops when `VS30` or `TR` is
#'   invalid, without PGA, when a curve does not cover a requested `TR`, on
#'   the errors of the lognormal fit (reported with the cell and `TR`),
#'   without a mean curve and when a leaf fails its validation. Reads and
#'   writes nothing; `curves` is not modified.
#' @examples
#' \dontrun{
#' # Requires the hazard-curve exports of an OpenQuake classical calculation.
#' Curves <- readHazardCurves("data/esteva/output/classical/M/S/760")
#' Cell <- buildAEPTables(Curves, "M", "S", VS30 = 760, TR = c(475, 2475))
#' }
#' @export
buildAEPTables <- function(curves, modelID, siteID, VS30, TR) {
  if (!is.numeric(VS30) || length(VS30) != 1L || !is.finite(VS30) || VS30 <= 0) {
    stop("VS30 must be one finite positive value")
  }
  if (!is.numeric(TR) || !length(TR) || any(!is.finite(TR) | TR <= 0)) {
    stop("TR must contain finite positive return periods")
  }
  ReturnPeriods <- sort(unique(as.numeric(TR)))
  Velocity <- VS30
  ModelID <- modelID
  AEP <- as.data.table(curves)
  Required <- c("lon", "lat", "depth", "Sa", "POE", "AEP", "TR", "Tn", "p", "IT")
  if (!all(Required %in% names(AEP))) {
    stop("curves is missing columns: ", paste(setdiff(Required, names(AEP)), collapse = ", "))
  }
  setnames(AEP, "IT", "ITo")
  AEP <- AEP[, c("lon", "lat", "depth", "Sa", "POE", "AEP", "TR", "Tn", "p", "ITo")]
  AEP[, `:=`(Vref = Velocity, Vs30 = Velocity)]
  Groups <- setdiff(names(AEP), c("Sa", "POE", "AEP", "TR"))
  # Curves with fewer than two finite positive return periods do not enter.
  Curves <- AEP[, if (sum(is.finite(TR) & TR > 0) >= 2L) .SD, by = Groups]
  UHS <- if (nrow(Curves)) evaluateUniformHazard(Curves, TR = ReturnPeriods, by = Groups) else data.table()
  if (!any(UHS$Tn == 0)) {
    stop("Missing PGA (Tn==0). Check openQuake job.ini file.")
  }
  UHS[, ID := ModelID]
  # The p of the curves is the kind of curve, not a spectrum label: AEPTable
  # keeps the mean curves before the spectrum grammar reads it.
  AEP <- AEP[p == "mean"]
  AEP[, ID := ModelID]
  Cell <- .buildDirectTables(UHS, AEP, modelID = modelID, siteID = siteID, VS30 = VS30, TR = ReturnPeriods)
  list(UHSTable = Cell$UHSTable, AEPTable = Cell$AEPTable, UHSRock = Cell$UHSRock, calibration = Cell$calibration)
}

# The direct leaves from a uniform hazard table already evaluated at TR (TR,
# Tn, p, Sa, Vs30, Vref, ID) and the curves of the cell (AEP): the per-TR
# lognormal calibration, the direct report, the mean curves and, at the
# reference, the rock mixture. Both tables are copies the caller owns; TR is
# sorted and unique.
.buildDirectTables <- function(UHS, AEP, modelID, siteID, VS30, TR) {
  # Column names shadow the arguments inside data.table expressions.
  ModelID <- modelID
  SiteID <- siteID
  Velocity <- VS30
  if (!"p" %in% names(UHS) || !"p" %in% names(AEP)) {
    stop("UHSTable and AEPTable must contain p")
  }
  UHS[, p := .normalizeProbability(p, "UHSTable$p")]
  AEP[, p := .normalizeProbability(p, "AEPTable$p")]
  COLS <- intersect(c("lat", "lon", "depth", "ITo"), names(UHS))
  if (length(COLS)) UHS[, (COLS) := NULL]
  Required <- c("TR", "Tn", "p", "Sa", "Vs30", "Vref", "ID")
  Missing <- setdiff(Required, names(UHS))
  if (length(Missing)) {
    stop("UHSTable is missing columns: ", paste(Missing, collapse = ", "))
  }
  if (!setequal(unique(UHS$TR), TR)) {
    stop("UHSTable return periods differ from TR")
  }
  if (UHS[, any(ID != ModelID | Vs30 != Velocity | Vref != Velocity | !is.finite(Sa) | Sa <= 0)]) {
    stop("UHSTable has invalid direct OpenQuake lineage")
  }

  Calibration <- rbindlist(lapply(TR, function(returnPeriod) {
    Fit <- tryCatch(
      fitLognormalSpectrum(UHS[TR == returnPeriod, .(Tn, p, Sa)]),
      error = function(e) {
        stop("OpenQuake lognormal fit failed for modelID=", ModelID, " siteID=", SiteID, " Vs30=", Velocity,
             " TR=", returnPeriod, ": ", conditionMessage(e), call. = FALSE)
      }
    )
    Fit[, .(TR = returnPeriod, Tn, Sa, k = "oq", muLn, sigmaLn, w = 1, fitErr = fitResidual)]
  }), use.names = TRUE)

  UHSTable <- rbindlist(lapply(TR, function(returnPeriod) {
    OUT <- summarizeMixtureSpectrum(Calibration[TR == returnPeriod, .(Tn, k, muLn, sigmaLn, w)], nodes = FALSE)$report
    OUT[, `:=`(TR = returnPeriod, SaF = Sa, AF = NA_real_, Vs30 = Velocity, Vref = Velocity, ID = ModelID,
               siteID = SiteID, k = "oq", w = 1)]
    OUT[, ..COLS.UHS.direct]
  }), use.names = TRUE)
  .checkUHSDirect(UHSTable, name = paste0("Direct UHSTable for modelID=", ModelID, " siteID=", SiteID,
                                          " Vs30=", Velocity))
  # Selecting Calibration by TR above indexed it; the result carries no index.
  setindex(Calibration, NULL)

  AEP[, siteID := SiteID]
  AEP <- AEP[p == "mean"]
  if (!nrow(AEP)) {
    stop("AEPTable contains no mean curve")
  }

  UHSRock <- NULL
  if (.isReferenceVs30(Velocity, VREF)) {
    UHSRock <- copy(Calibration)
    # The rock mixture is the reference condition itself.
    UHSRock[, `:=`(ID = ModelID, siteID = SiteID, Vs30 = VREF, Vref = VREF, SaF = Sa, AF = NA_real_)]
    UHSRock <- UHSRock[, ..COLS.UHS.rock]
    .checkUHSRock(UHSRock, name = paste0("UHSRock for modelID=", ModelID, " siteID=", SiteID))
  }
  list(UHSTable = UHSTable, AEPTable = AEP, UHSRock = UHSRock, calibration = Calibration)
}
