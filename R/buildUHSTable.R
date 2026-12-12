# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Build the composed three-branch leaf of one cell
#'
#' Reproduces, with the name of the product, the leaf
#' `uhs/<modelID>/<siteID>.site/<Vs30>/UHSTable.Rds` that the `uhs` step of
#' esteva publishes: for every return period, the direct OpenQuake
#' branch (`oq-direct`), the ST20 site response of the 760 m/s rock mixture
#' (`st20`) and the design mixture of both with weight `OQWeight`
#' (`design-mixture`), as in the chapter "AEP and UHS composition".
#' @param rock The 760 m/s rock mixture of the model and site (`UHSRock`
#'   leaf, as [buildAEPTables()] returns it at the reference).
#' @param direct The direct `UHSTable` leaf of the cell at `VS30`.
#' @param modelID,siteID Model and site identifiers.
#' @param VS30 Velocity of the cell in m/s; the leaf carries it as a double.
#' @param OQWeight Weight of the direct branch in the design mixture, one
#'   value in \[0, 1\]: the `uhsOQWeight` of the project contract.
#' @return A list. `UHSTable`: the leaf, with the columns `TR`, `Tn`, `p`,
#'   `Sa`, `SaF`, `AF`, `Vs30`, `Vref`, `ID`, `siteID`, `modelID`, `branch`,
#'   `oqWeight`, `muLn` and `sigmaLn`, ordered by
#'   `modelID`, `branch`, `TR`, `Tn` and `p`; `Sa` is the rock ordinate in the
#'   `st20` and `design-mixture` branches and the direct ordinate in
#'   `oq-direct`, `SaF` the ordinate of the branch, `AF` the factor of
#'   [fitAmplificationFactor()] (missing in `oq-direct`), `muLn` and
#'   `sigmaLn` the log moments of the branch mixture. `siteDelta`: the
#'   largest relative change of the accepted site-response order over the
#'   return periods of the cell, numerical evidence (0 at the reference).
#'   At `|VS30 - 760| <= 1e-12` the three branches are the direct reference.
#' @details Stops when the inputs fail their validation or do not match the
#'   cell, when `OQWeight` is invalid, when rock and direct tables have
#'   different return periods or periods, when the 760 m/s direct and rock
#'   parameters differ, and on the errors of the composition, reported with
#'   the cell and `TR`. Reads and writes nothing; the inputs are not
#'   modified.
#' @examples
#' Fixture <- readRDS(system.file("extdata", "products.rds", package = "esteva"))$uhs
#' Product <- buildUHSTable(Fixture$rock, Fixture$direct270, modelID = "M", siteID = "S",
#'                          VS30 = 270, OQWeight = 0.35)
#' head(Product$UHSTable)
#' @export
buildUHSTable <- function(rock, direct, modelID, siteID, VS30, OQWeight) {
  SiteID <- siteID
  ModelID <- modelID
  UHSRock <- as.data.table(rock)
  OQ <- copy(as.data.table(direct))
  if (setequal(names(UHSRock), COLS.UHS.rock)) setcolorder(UHSRock, COLS.UHS.rock)
  if (setequal(names(OQ), COLS.UHS.direct)) setcolorder(OQ, COLS.UHS.direct)
  .checkUHSRock(UHSRock)
  .checkUHSDirect(OQ)
  OQ[, p := .normalizeProbability(p, "direct$p")]
  if (!is.numeric(VS30) || length(VS30) != 1L || !is.finite(VS30) || VS30 <= 0) {
    stop("VS30 must be one finite positive value")
  }
  Velocity <- as.numeric(VS30)
  if (!is.numeric(OQWeight) || length(OQWeight) != 1L || !is.finite(OQWeight) || OQWeight < 0 || OQWeight > 1) {
    stop("OQWeight must be one value in [0,1]")
  }
  if (UHSRock[, any(ID != ModelID | siteID != SiteID | !.isReferenceVs30(Vref, VREF))]) {
    stop("Reference mixture does not match the requested model/site at 760 m/s")
  }
  if (OQ[, any(ID != ModelID | siteID != SiteID | Vs30 != Velocity)]) {
    stop("Direct UHS does not match the requested cell")
  }
  if (!setequal(unique(OQ$TR), unique(UHSRock$TR))) {
    stop("Direct UHS and reference mixture have different return periods")
  }
  Results <- lapply(sort(unique(UHSRock$TR)), function(returnPeriod) {
    tryCatch({
      RockMixture <- .checkMixture(UHSRock[TR == returnPeriod, .(Tn, k, muLn, sigmaLn, w)])
      OQMixture <- .checkMixture(unique(OQ[TR == returnPeriod, .(Tn, k, muLn, sigmaLn, w)]))
      if (!identical(OQMixture$Tn, RockMixture$Tn)) {
        stop("OpenQuake and rock mixtures have different periods")
      }
      RockReport <- summarizeMixtureSpectrum(RockMixture, nodes = FALSE)$report
      OQReport <- OQ[TR == returnPeriod]
      SiteDelta <- 0
      if (.isReferenceVs30(Velocity, VREF)) {
        Parameters <- merge(OQMixture, RockMixture, by = c("Tn", "k"), suffixes = c(".oq", ".rock"), sort = FALSE)
        if (nrow(Parameters) != nrow(OQMixture) ||
            Parameters[, any(abs(muLn.oq - muLn.rock) > 1e-12 * pmax(1, abs(muLn.rock)) |
                               abs(sigmaLn.oq - sigmaLn.rock) > 1e-12 * pmax(1, abs(sigmaLn.rock)) |
                               abs(w.oq - w.rock) > 1e-12)]) {
          stop("Vs30=760 direct and rock analytic parameters differ")
        }
        Reference <- merge(OQReport[, .(Tn, p, SaF.oq = SaF)], RockReport[, .(Tn, p, SaF.rock = Sa)],
                           by = c("Tn", "p"), sort = FALSE)
        if (nrow(Reference) != nrow(OQReport) ||
            Reference[, any(abs(SaF.oq - SaF.rock) > 1e-12 * pmax(1, abs(SaF.rock)))]) {
          stop("Vs30=760 direct and rock report values differ")
        }
        SiteReport <- OQReport[, .(Tn, p, Sa, SaF, AF = 1, muLn, sigmaLn)]
        DesignReport <- copy(SiteReport)
      } else {
        Site <- summarizeSiteMixture(RockMixture, VS30 = Velocity, Vref = VREF, nodes = FALSE)
        SiteReport <- Site$report
        SiteDelta <- max(Site$change)
        Design <- summarizeMixtureSpectrum(combineMixtures(OQMixture, Site$mixture, OQWeight = OQWeight),
                                           nodes = FALSE)$report
        DesignReport <- merge(RockReport[, .(Tn, p, Sa)], Design[, .(Tn, p, SaF = Sa, muLn, sigmaLn)],
                              by = c("Tn", "p"), sort = FALSE)
        DesignReport[fitAmplificationFactor(DesignReport[, .(Tn, p, Sa, SaF)]), on = c("Tn", "p"), AF := i.AF]
      }
      OQReport[, `:=`(ID = paste0(ModelID, ".oq"), modelID = ModelID, branch = "oq-direct", oqWeight = OQWeight)]
      SiteReport[, `:=`(TR = returnPeriod, Vs30 = Velocity, Vref = VREF, ID = paste0(ModelID, ".site"),
                        siteID = SiteID, modelID = ModelID, branch = "st20", oqWeight = OQWeight)]
      DesignReport[, `:=`(TR = returnPeriod, Vs30 = Velocity, Vref = VREF, ID = ModelID, siteID = SiteID,
                          modelID = ModelID, branch = "design-mixture", oqWeight = OQWeight)]
      list(UHSTable = rbindlist(list(OQReport[, ..COLS.UHS], SiteReport[, ..COLS.UHS], DesignReport[, ..COLS.UHS]),
                                use.names = TRUE),
           siteDelta = SiteDelta)
    }, error = function(e) {
      stop("Analytic UHS composition failed for modelID=", ModelID, " siteID=", SiteID, " Vs30=", Velocity,
           " TR=", returnPeriod, ": ", conditionMessage(e), call. = FALSE)
    })
  })
  UHSTable <- rbindlist(lapply(Results, function(x) x$UHSTable), use.names = TRUE)
  .checkUHSProduct(UHSTable, name = paste0("Composed UHSTable for modelID=", ModelID, " siteID=", SiteID,
                                           " Vs30=", Velocity))
  setorder(UHSTable, modelID, branch, TR, Tn, p)
  list(UHSTable = UHSTable[], siteDelta = max(vapply(Results, function(x) x$siteDelta, numeric(1L))))
}
