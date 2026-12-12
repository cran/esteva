# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Product schemas of the scenario family: MCETable and the scenario UHSTable
# leaves, and ScenarioQuantileTable (also read by buildASCETable.R and the mce
# step).
COLS.MCE <- c("Tn", "p", "Sa", "SaF", "AF", "Vs30", "Vref", "ID", "siteID")
COLS_SCENARIO_QUANTILE <- c("Tn", "u", "w", "SaF", "Vs30", "Vref", "ID", "siteID")

# The model label of a GMM logic-tree branch: the branch text without its
# square brackets and without one pair of enclosing parentheses. The branch
# table (from the realizations) and the GMM spectra (from gmm_stats) read it,
# so a model carries one label in both.
.extractGMMLabel <- function(gsim) sub("^[(](.*)[)]$", "\\1", gsub("\\[|\\]", "", gsim))

# The analytic GMM mixture of a scenario cell from its gmm_stats sidecar.
.buildGMMMixture <- function(stats) {
  COLS <- c("rup.id", "gsim", "weight", "IMT", "mea", "sig")
  if (!all(COLS %in% names(stats))) {
    stop("gmm_stats.csv is missing columns: ", paste(setdiff(COLS, names(stats)), collapse = ", "))
  }
  Mixture <- stats[, .(
    Tn = .resolveIMTPeriod(IMT),
    rup.id = as.character(rup.id),
    gsim = as.character(gsim),
    muLn = as.numeric(mea),
    sigmaLn = as.numeric(sig),
    branchWeight = as.numeric(weight)
  )]
  if (Mixture[, any(
    !is.finite(Tn) | Tn < 0 |
      is.na(rup.id) | !nzchar(rup.id) |
      is.na(gsim) | !nzchar(gsim) |
      !is.finite(muLn) |
      !is.finite(sigmaLn) | sigmaLn < 0 |
      !is.finite(branchWeight) | branchWeight <= 0
  )]) {
    stop("gmm_stats.csv contains invalid analytic parameters")
  }
  if (anyDuplicated(Mixture[, .(Tn, rup.id, gsim)])) {
    stop("gmm_stats.csv contains duplicate (Tn, rup.id, gsim) rows")
  }
  # The sidecar repeats the GMM tree for every rupture variant. A GMM may be
  # absent beyond its supported period range, but that absence and the raw
  # branch weights must be identical for every variant at a given period.
  VariantCoverage <- Mixture[, .(variantKey = paste(sort(unique(rup.id)), collapse = "\r")), by = Tn]
  if (uniqueN(VariantCoverage$variantKey) != 1L) {
    stop("gmm_stats.csv must contain the same rupture variants at every Tn")
  }
  BranchCoverage <- Mixture[, .(nVariants = uniqueN(rup.id), nWeights = uniqueN(branchWeight)), by = .(Tn, gsim)]
  ExpectedCoverage <- Mixture[, .(expectedVariants = uniqueN(rup.id)), by = Tn]
  BranchCoverage[ExpectedCoverage, on = "Tn", expectedVariants := i.expectedVariants]
  if (BranchCoverage[, any(nVariants != expectedVariants | nWeights != 1L)]) {
    stop("gmm_stats.csv must contain the same GMM branches and weights for every rupture variant at each Tn")
  }
  # First condition the GMM logic tree on the branches available at each
  # period, then give every rupture variant equal probability mass.
  Mixture[, w := branchWeight / sum(branchWeight), by = .(Tn, rup.id)]
  Mixture[, w := w / uniqueN(rup.id), by = Tn]
  Mixture[, k := paste(rup.id, gsim, sep = ":")]
  .checkMixture(Mixture[, .(Tn, k, muLn, sigmaLn, w)])
}

# The per-event branch table of a scenario cell: the engine ground motions
# joined to their events, realizations, rupture variants, engine site,
# rupture distances and inter-event terms, identified by the cell.
.buildMCEBranchTable <- function(exports, modelID, siteID, VS30) {
  ModelID <- modelID
  SiteID <- siteID
  Velocity <- VS30
  Gmf <- exports[["gmf-data"]]
  COLS <- grep("^gmv_", names(Gmf), value = TRUE)
  DT <- melt(Gmf, id.vars = c("event_id", "custom_site_id"), measure.vars = COLS,
             variable.name = "IMT", value.name = "Sa", variable.factor = FALSE)
  DT[, `:=`(IMT = sub("^gmv_", "", IMT), Sa = as.numeric(Sa))]
  DT[, Tn := .resolveIMTPeriod(IMT)]
  DT[exports[["events"]], on = "event_id", `:=`(rup.id = i.rup_id, rlz.id = i.rlz_id)]
  Realizations <- exports[["realizations"]][, .(rlz_id, model = .extractGMMLabel(branch_path), weight = as.numeric(weight))]
  DT[Realizations, on = .(rlz.id = rlz_id), `:=`(model = i.model, weight = i.weight)]
  DT[exports[["rupture_variants"]], on = "rup.id", `:=`(
    variant.id = i.variant.id,
    TRT = i.TRT,
    rup.lon = i.rup.lon,
    rup.lat = i.rup.lat,
    rup.dep = i.rup.dep,
    rup.mag = i.rup.mag,
    rup.rake = i.rup.rake,
    rup.strike = i.rup.strike,
    rup.dip = i.rup.dip,
    rup.msr = i.rup.msr,
    rup.occurrenceRate = i.rup.occurrenceRate,
    rup.multiplicity = i.rup.multiplicity
  )]
  DT[exports[["site_model"]], on = "custom_site_id", `:=`(
    site.id = i.custom_site_id,
    lon = i.lon,
    lat = i.lat,
    Vs30 = as.numeric(i.vs30),
    site.vs30measured = i.vs30measured,
    site.z1pt0 = i.z1pt0,
    site.z2pt5 = i.z2pt5,
    site.backarc = i.backarc
  )]
  Distances <- exports[["rupture_distances"]]
  COLS <- c("rup.id", "site.id", "rup.repi", "rup.rhypo", "rup.rrup", "rup.rjb")
  OK <- COLS %in% names(Distances)
  if (any(!OK)) stop("Missing distance columns: ", paste(COLS[!OK], collapse = ", "))
  DT[Distances, on = .(rup.id, site.id), `:=`(
    rup.repi = i.rup.repi,
    rup.rhypo = i.rup.rhypo,
    rup.rrup = i.rup.rrup,
    rup.rjb = i.rup.rjb
  )]
  if (any(!is.finite(DT$rup.repi)) || any(!is.finite(DT$rup.rhypo)) ||
      any(!is.finite(DT$rup.rrup)) || any(!is.finite(DT$rup.rjb))) {
    stop("Distance hydration left non-finite values")
  }
  DT[exports[["sigma_epsilon"]], on = .(event_id, rlz.id = rlz_id, IMT),
     `:=`(sig.inter = i.sig.inter, eps.inter = i.eps.inter)]
  DT[, `:=`(
    event.id = event_id,
    modelID = ModelID,
    scenarioID = ModelID,
    siteID = SiteID,
    Vref = Velocity,
    Sa.units = "g"
  )]
  COLS <- c("TRT", "model", "weight", "variant.id", "rup.id", "rup.lon",
            "rup.lat", "rup.dep", "rup.mag", "rup.rake", "rup.strike",
            "rup.dip", "rup.msr", "rup.occurrenceRate", "rup.multiplicity",
            "rup.repi", "rup.rhypo", "rup.rrup", "rup.rjb",
            "rlz.id", "event.id", "site.id", "siteID", "lon", "lat", "Vs30",
            "site.vs30measured", "site.z1pt0", "site.z2pt5", "site.backarc",
            "IMT", "Tn", "Sa", "Sa.units", "sig.inter", "eps.inter",
            "modelID", "scenarioID", "Vref")
  DT[, ..COLS][]
}

# One metadata row per (scenario ID, siteID): the scenario is a (Mw, Repi)
# postulate and the TRT is a plain attribute of it (like Vs30), never part
# of the identity. Consumers join on ID. The rake lives in the scenario
# spec (owner ruling 2026-08-07: mechanism labels derived from it do not
# belong in the product); zhyp is the hypocentral depth the specs declare.
.buildScenarioTable <- function(DT) {
  if (uniqueN(DT$rup.mag) != 1L) {
    stop("scenario carries multiple magnitudes; Mw is fixed per scenario")
  }
  OUT <- DT[, .(
    TRT = TRT[[1L]],
    Mw = rup.mag[[1L]],
    Repi = round(median(rup.repi), 2),
    Rrup.min = round(min(rup.rrup), 2),
    Rrup.max = round(max(rup.rrup), 2),
    zhyp.min = min(rup.dep),
    zhyp.max = max(rup.dep),
    dip.min = min(rup.dip),
    dip.max = max(rup.dip),
    variants.n = uniqueN(variant.id),
    models.n = uniqueN(model)
  ), by = .(ID = modelID, siteID)]
  setorder(OUT, ID, siteID)
  OUT[]
}

#' Build the leaves of one scenario cell
#'
#' Reproduces, with the names of the products, the leaves that the `mce` step
#' of esteva publishes for one extracted scenario cell under
#' `mce/<modelID>/<siteID>/<Vs30>/`: the per-event branch table, the direct
#' scenario spectrum of the cell's GMM mixture and its probability nodes, the
#' scenario row and the mixture itself (chapter "Scenario mixtures and the MCE
#' envelope").
#' @param exports The tables of the cell, as [readScenarioExports()] returns
#'   them.
#' @param modelID Model identifier; it is also the scenario identifier.
#' @param siteID Site identifier.
#' @param VS30 Velocity of the cell in m/s, one finite positive value; it must
#'   be the velocity of the engine site (`vs30` of `site_model`). The leaves
#'   carry it as a double.
#' @return A list of six new data.tables without key. `MCEBranchTable`: one
#'   row per event and IMT, in the order of the `gmv_` columns of the exports
#'   and, within each, that of the events, with the rupture variant, GMM
#'   branch (`model`, `weight`), engine site, distances (km), `IMT`, `Tn` (s),
#'   `Sa` (g), `sig.inter` and `eps.inter`, `modelID`, `scenarioID` (=
#'   `modelID`), `siteID`, `Vs30` (engine site, m/s) and `Vref` (= `Vs30` of
#'   the cell).
#'   `UHSRock` and `UHSTable`: the seven quantiles and the mean of the cell's
#'   mixture (`Sa` = `SaF`, `AF` missing, `Vs30` = `Vref` = the cell
#'   velocity), ordered by `ID`, `siteID`, `Tn` and `p`, with the columns of
#'   `MCETable` (`Tn`, `p`, `Sa`, `SaF`, `AF`, `Vs30`, `Vref`, `ID`, `siteID`)
#'   in `UHSTable`. `ScenarioTable`: one row per
#'   scenario and site (`TRT`, `Mw`, `Repi`, `Rrup.min`, `Rrup.max` in km,
#'   `zhyp.min`, `zhyp.max`, `dip.min`, `dip.max`, `variants.n`, `models.n`).
#'   `GmmMixture`: `Tn`, `k` (`rupture:gsim`), `muLn`, `sigmaLn` and `w`, the
#'   GMM branch weights normalized over the branches present at each period
#'   and shared equally by the rupture variants, ordered by `Tn` and `k`.
#'   `ScenarioQuantileTable`: the quantile `SaF` of the mixture at the 1024
#'   Gauss-Legendre nodes `u` with weights `w`, ordered by `ID`, `siteID`,
#'   `Vs30`, `Tn` and `u`.
#' @details Stops when a table of `exports` is missing, when `VS30` is not one
#'   finite positive value, when `site_model` lacks `vs30` or its velocity
#'   differs from `VS30`,
#'   on an IMT other than PGA and SA(T), on invalid or incomplete GMM
#'   statistics, on missing or non-finite distances and on several
#'   magnitudes. Reads and writes nothing; `exports` is not modified.
#' @examples
#' \dontrun{
#' # Requires the exports of an OpenQuake scenario calculation.
#' Cell <- buildScenarioTables(readScenarioExports("output/scenario/S1/S/760"),
#'                           modelID = "S1", siteID = "S", VS30 = 760)
#' Cell$ScenarioTable
#' }
#' @export
buildScenarioTables <- function(exports, modelID, siteID, VS30) {
  Tables <- c("gmf-data", "events", "realizations", "site_model", "sigma_epsilon",
              "rupture_variants", "rupture_distances", "gmm_stats")
  Missing <- setdiff(Tables, names(exports))
  if (length(Missing)) stop("exports is missing tables: ", paste(Missing, collapse = ", "))
  if (!is.numeric(VS30) || length(VS30) != 1L || !is.finite(VS30) || VS30 <= 0) {
    stop("VS30 must be one finite positive velocity")
  }
  Exports <- lapply(exports[Tables], as.data.table)
  if (!"vs30" %in% names(Exports[["site_model"]])) stop("site_model is missing columns: vs30")
  Engine <- as.numeric(Exports[["site_model"]][["vs30"]])
  if (any(!.isReferenceVs30(Engine, VS30))) {
    stop("site_model vs30 ", paste(unique(Engine), collapse = ", "),
         " differs from the cell velocity VS30 = ", VS30)
  }
  ModelID <- modelID
  SiteID <- siteID
  Velocity <- as.numeric(VS30)
  GmmMixture <- .buildGMMMixture(Exports[["gmm_stats"]])
  MCEBranchTable <- .buildMCEBranchTable(Exports, modelID = ModelID, siteID = SiteID, VS30 = Velocity)
  Summary <- summarizeMixtureSpectrum(GmmMixture, nodes = TRUE)
  UHSRock <- Summary$report[, .(ID = ModelID, siteID = SiteID, Tn, Sa, p, Vs30 = Velocity, Vref = Velocity,
                                SaF = Sa, AF = NA_real_)]
  setorder(UHSRock, ID, siteID, Tn, p)
  ScenarioQuantileTable <- Summary$nodes[, .(Tn, u, w, SaF = Sa, Vs30 = Velocity, Vref = Velocity,
                                             ID = ModelID, siteID = SiteID)]
  setorder(ScenarioQuantileTable, ID, siteID, Vs30, Tn, u)
  list(MCEBranchTable = MCEBranchTable, UHSRock = UHSRock, UHSTable = UHSRock[, ..COLS.MCE],
       ScenarioTable = .buildScenarioTable(MCEBranchTable), GmmMixture = GmmMixture,
       ScenarioQuantileTable = ScenarioQuantileTable)
}
