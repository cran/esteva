# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The lineage of an MCETable row, one owner for the path check and the table
# check. A direct OpenQuake row: Sa = SaF > 0 within 1e-12 max(1, |SaF|), no
# amplification factor and the velocity of its cell as reference. An
# amplified row: positive rock and site ordinates and factor, anchored on the
# 760 m/s reference.
.isDirectRow <- function(Sa, SaF, AF, VS30, Vref) {
  is.finite(Sa) & Sa > 0 & is.finite(SaF) & SaF > 0 & is.na(AF) &
    is.finite(VS30) & is.finite(Vref) & .isReferenceVs30(VS30, Vref) &
    abs(SaF - Sa) <= 1e-12 * pmax(1, abs(SaF))
}

.isAmplifiedRow <- function(Sa, SaF, AF, Vref) {
  is.finite(Sa) & Sa > 0 & is.finite(SaF) & SaF > 0 & is.finite(AF) & AF > 0 &
    is.finite(Vref) & .isReferenceVs30(Vref, VREF)
}

# The lineage of the per-path branch rows, one owner for
# combineScenarioBranches and buildMCETable: a direct row (ID = scenario) is
# a surface result of its cell; a site row (ID = <scenario>.site) is anchored
# on the 760 m/s reference and its rock ordinate Sa is the Sa of the direct
# 760 m/s report of its scenario, site, Tn and p within IDENTITYTOL; no ID is
# an envelope ID or carries a reserved suffix other than .site. The labels p
# are already normalized.
.checkBranchLineage <- function(spectra, quantiles) {
  Direct <- !grepl("[.]site$", spectra$ID)
  if (spectra[Direct, any(!.isDirectRow(Sa, SaF, AF, Vs30, Vref))]) {
    stop("Direct MCE paths do not describe an OpenQuake surface result: Sa = SaF > 0, AF missing and Vref = Vs30")
  }
  if (spectra[!Direct, any(!.isAmplifiedRow(Sa, SaF, AF, Vref))]) {
    stop("MCE site-response paths have invalid Sa/SaF/AF/Vref lineage")
  }
  IDs <- unique(c(spectra$ID, quantiles$ID))
  if (any(IDs %in% c("MCE", "max", "min")) || any(grepl("[.]max$", IDs))) {
    stop("Per-path MCE inputs contain envelope IDs")
  }
  if (any(grepl("[.]", IDs) & !grepl("[.]site$", IDs))) {
    stop("Per-path MCE inputs contain an invalid diagnostic ID")
  }
  Rock <- spectra[Direct & .isReferenceVs30(Vs30, VREF), .(scenarioID = ID, siteID, Tn, p, Sa.rock = Sa)]
  Site <- Rock[
    spectra[!Direct, .(ID, scenarioID = sub("[.]site$", "", ID), siteID, Vs30, Tn, p, Sa.site = Sa)],
    on = c("scenarioID", "siteID", "Tn", "p")
  ]
  Stale <- Site[is.na(Sa.rock) | abs(Sa.site - Sa.rock) > IDENTITYTOL * pmax(1, abs(Sa.rock))]
  if (nrow(Stale)) {
    First <- Stale[1L]
    stop(
      "MCE site-response path rock Sa does not match the 760 m/s direct report: ",
      "ID=", First$ID,
      ", siteID=", First$siteID,
      ", Vs30=", First$Vs30,
      ", Tn=", First$Tn,
      ", p=", First$p
    )
  }
  invisible(TRUE)
}

# One text key per path coordinate: ID, siteID, Vs30 and Tn.
.listPathKeys <- function(x) {
  x[, paste(ID, siteID, format(Vs30, digits = 17), format(Tn, digits = 17), sep = "\r")]
}

# The per-path inputs of the MCE table: lineage of each branch and
# identifiers (.checkBranchLineage), keys, analytic demand, the label
# vocabulary, one complete canonical quadrature per path and the same paths
# in spectra and quantiles.
.checkPaths <- function(spectra, quantiles) {
  .checkBranchLineage(spectra = spectra, quantiles = quantiles)
  if (spectra[, anyDuplicated(.SD), .SDcols = c("ID", "siteID", "Vs30", "Tn", "p")] ||
      quantiles[, anyDuplicated(.SD), .SDcols = c("ID", "siteID", "Vs30", "Tn", "u")]) {
    stop("Duplicate scenario spectrum or quantile keys")
  }
  if (spectra[, any(!is.finite(SaF) | SaF <= 0)] ||
      quantiles[, any(!is.finite(SaF) | SaF <= 0 | !is.finite(u) | u <= 0 | u >= 1 | !is.finite(w) | w <= 0)]) {
    stop("Scenario paths contain invalid analytic demand")
  }
  if (spectra[, !identical(sort(p), sort(PLABELS)), by = .(ID, siteID, Vs30, Tn)][, any(V1)]) {
    stop("Scenario spectrum paths do not carry the report p vocabulary")
  }
  if (quantiles[, .(bad = .N != GLORDER || abs(sum(w) - 1) > 1e-12), by = .(ID, siteID, Vs30, Tn)][, any(bad)]) {
    stop("Scenario quantile paths do not carry one complete quadrature")
  }
  Grid <- unique(quantiles[, .(u, w)])[order(u)]
  if (!identical(Grid$u, GLNODES$u) || !identical(Grid$w, GLNODES$w)) {
    stop("Scenario quantile paths do not use the canonical quadrature")
  }
  if (!setequal(unique(.listPathKeys(spectra)), unique(.listPathKeys(quantiles)))) {
    stop("Scenario spectrum and analytic quantile path coverage differ")
  }
  invisible(TRUE)
}

# The mixed scenario rows of the MCETable ID axis (<SCN>): neither the
# envelope "MCE" nor a diagnostic <SCN>.oq or <SCN>.site row. One owner for
# the envelope and the deterministic MCER of buildASCETable.
.isMixedScenarioID <- function(ID) ID != "MCE" & !grepl("[.](oq|site)$", ID)

# The MCE envelope rows: at every site, velocity, period and label, the mixed
# scenario row of largest SaF (the first scenario ID on ties) with ID "MCE".
.buildMCEEnvelope <- function(spectra) {
  Groups <- c("siteID", "Vs30", "Tn")
  OUT <- spectra[.isMixedScenarioID(ID)]
  if (!nrow(OUT)) {
    stop("No mixed scenario spectra are available for the MCE envelope")
  }
  setorderv(OUT, c(Groups, "p", "SaF", "ID"), c(rep(1L, length(Groups) + 1L), -1L, 1L))
  OUT <- OUT[, .SD[1L], by = c(Groups, "p")]
  OUT[, ID := "MCE"]
  setcolorder(OUT, COLS.MCE)
  OUT[, IDX := match(p, PLABELS)]
  setorder(OUT, siteID, Vs30, Tn, IDX)
  OUT[, IDX := NULL]
  if (OUT[, anyDuplicated(.SD), .SDcols = c("siteID", "Vs30", "Tn", "p")]) {
    stop("Canonical MCETable key is not unique")
  }
  if (OUT[p != "mean", any(diff(SaF) < 0), by = .(siteID, Vs30, Tn)][, any(V1)]) {
    stop("Canonical MCE report quantiles are not monotone")
  }
  OUT[]
}

# MCETable publishes one ID axis: <SCN> for the OQ/ST20 design mixture,
# <SCN>.oq and <SCN>.site for its diagnostic components, and "MCE" for the
# envelope over the mixed scenarios. Every mixed/MCE row is anchored to rock
# at 760 m/s; an amplified AF is a statistic of the ratio distribution
# F = SaF/Sa (comonotone lognormal surrogates), so SaF == Sa * AF does not
# hold row by row.
.checkMCE <- function(x) {
  IDs <- unique(x$ID)
  OK <- IDs == "MCE" | grepl("^[A-Za-z][A-Za-z0-9_-]*([.](oq|site))?$", IDs)
  if (!identical(names(x), COLS.MCE) || any(!OK) || any(IDs == "min") ||
      any(grepl("[.]max$", IDs)) ||
      x[, anyDuplicated(.SD), .SDcols = c("ID", "siteID", "Vs30", "Tn", "p")] ||
      x[, !identical(sort(p), sort(PLABELS)), by = .(ID, siteID, Vs30, Tn)][, any(V1)] ||
      x[, any(!is.finite(SaF) | SaF <= 0)]) {
    stop("Invalid MCETable")
  }
  Direct <- x[, .isDirectRow(Sa, SaF, AF, Vs30, Vref)]
  Amplified <- x[, .isAmplifiedRow(Sa, SaF, AF, Vref)]
  OQ <- grepl("[.]oq$", x$ID)
  Site <- grepl("[.]site$", x$ID)
  Design <- !(OQ | Site)
  if (any(!(Direct | Amplified)) || any(!Direct[OQ]) ||
      any(!Amplified[Site]) || any(!Amplified[Design])) {
    stop("Invalid MCETable Sa/SaF/AF/Vs30/Vref lineage")
  }
  Coverage <- x[
    ID != "MCE",
    .(N = .N, IDs = paste(sort(ID), collapse = "\r")),
    by = .(scenarioID = sub("[.](oq|site)$", "", ID), siteID, Vs30, Tn, p)
  ]
  Coverage[, Expected := paste(sort(c(scenarioID, paste0(scenarioID, c(".oq", ".site")))), collapse = "\r"),
           by = .(scenarioID, siteID, Vs30, Tn, p)]
  InvalidCoverage <- Coverage[N != 3L | IDs != Expected]
  if (nrow(InvalidCoverage)) {
    First <- InvalidCoverage[1L]
    stop(
      "MCETable does not contain complete mixed/OQ/ST20 scenario triads: ",
      "scenarioID=", First$scenarioID,
      ", siteID=", First$siteID,
      ", Vs30=", First$Vs30,
      ", Tn=", First$Tn,
      ", p=", First$p,
      ", IDs=", gsub("\r", ",", First$IDs, fixed = TRUE)
    )
  }
  # Amplified per-scenario AF families must behave as statistics of one
  # ratio distribution. The envelope inherits each (Tn,p) winner's AF and
  # is exempt: winners may change across p.
  AUX <- x[!grepl("[.]oq$", ID) & ID != "MCE"]
  Invalid <- AUX[p != "mean"][
    order(as.numeric(p)),
    .(Monotone = !is.unsorted(AF)),
    by = .(ID, siteID, Vs30, Tn)
  ][Monotone == FALSE]
  if (nrow(Invalid)) {
    stop("MCETable contains non-monotone AF quantiles. A global table ",
         "written before the AF ratio-distribution contract must be ",
         "rebuilt with a full mce step (no --site filter).")
  }
  Upper <- .formatP(PTARGET[PTARGET > 0.5])
  Invalid <- AUX[, .(
    Coherent = all(AF[p %in% Upper] >= AF[p == "mean"] - 1e-12)
  ), by = .(ID, siteID, Vs30, Tn)][Coherent == FALSE]
  if (nrow(Invalid)) {
    stop("MCETable AF upper quantiles fall below the AF mean. A global ",
         "table written before the AF ratio-distribution contract must be ",
         "rebuilt with a full mce step (no --site filter).")
  }
  ExpectedMCE <- .buildMCEEnvelope(x)
  ActualMCE <- x[ID == "MCE"]
  CompareOrder <- c("siteID", "Vs30", "Tn", "p")
  setorderv(ExpectedMCE, CompareOrder)
  setorderv(ActualMCE, CompareOrder)
  SameEnvelope <- nrow(ActualMCE) == nrow(ExpectedMCE) &&
    all(vapply(COLS.MCE, function(Column) identical(ActualMCE[[Column]], ExpectedMCE[[Column]]), logical(1L)))
  if (!SameEnvelope) {
    stop("MCETable MCE rows do not match the mixed-scenario envelope")
  }
  invisible(TRUE)
}

#' Build the MCE table of a site's scenarios
#'
#' Reproduces, with the name of the product, the global `MCETable` that the
#' `mce` step of esteva publishes: for every scenario, the design
#' mixture of its direct and site-response branches with
#' [combineScenarioBranches()], the two branches as diagnostics, and the MCE
#' envelope, the ordinate-wise maximum over the mixed scenarios at every site,
#' velocity, period and label (chapter "Scenario mixtures and the MCE
#' envelope").
#' @param spectra Per-path report rows with the columns of `MCETable` (`Tn`,
#'   `p`, `Sa`, `SaF`, `AF`, `Vs30`, `Vref`, `ID`, `siteID`): the direct branch of every scenario cell
#'   (`ID` = scenario, `Sa` = `SaF`, `AF` missing, `Vref` = `Vs30`) and its
#'   site-response branch (`ID` = `<scenario>.site`, `Vref` = 760, `Sa` the
#'   `Sa` of the direct 760 m/s report of the scenario, site, `Tn` and `p`);
#'   `p` is normalized once and other columns are not read.
#' @param quantiles Per-path probability nodes with the columns of
#'   `ScenarioQuantileTable` (`Tn`, `u`, `w`, `SaF`, `Vs30`, `Vref`, `ID`,
#'   `siteID`), the 1024 canonical
#'   Gauss-Legendre nodes for every path of `spectra`.
#' @param scenario Table declaring the scenario `ID` and `siteID` pairs, as
#'   `ScenarioTable`.
#' @param OQWeight Weight of the direct branch, one finite value in \[0, 1\]:
#'   the `uhsOQWeight` of the project contract.
#' @return `MCETable`, a new data.table without key or secondary index with
#'   the columns of `spectra`, ordered by `ID`, `siteID`,
#'   `Vs30`, `Tn` and `p`: the mixed rows `<scenario>`, the diagnostic rows
#'   `<scenario>.oq` and `<scenario>.site`, and the envelope rows `MCE`, which
#'   carry the rock ordinate, `AF` and `Vref` of the scenario that gives the
#'   maximum. Acceleration in g, period in s, velocity in m/s.
#' @details Stops when a column is missing, on an invalid probability label,
#'   when a direct path carries an amplification factor or is not a surface
#'   result of its cell, when a site path lacks its lineage, when the rock
#'   ordinate of a site path differs from the direct 760 m/s report (or that
#'   report is missing) beyond `1e-6 max(1, |x|)`, on envelope or invalid
#'   identifiers, repeated keys, invalid demand, incomplete labels or
#'   quadrature, when spectra and quantiles cover different paths, when the
#'   scenario grid is incomplete, on the errors of
#'   [combineScenarioBranches()] and when the table fails its own check.
#'   Reads and writes nothing; the inputs are not modified.
#' @examples
#' \dontrun{
#' # Requires the spectra and quantiles of OpenQuake scenario calculations:
#' # Spectra and Quantiles hold the UHSTable and ScenarioQuantileTable rows of
#' # the direct and site-response branches, ScenarioTable the scenarios.
#' buildMCETable(Spectra, Quantiles, ScenarioTable, OQWeight = 0.5)
#' }
#' @export
buildMCETable <- function(spectra, quantiles, scenario, OQWeight) {
  Missing <- setdiff(COLS.MCE, names(spectra))
  if (length(Missing)) stop("spectra is missing columns: ", paste(Missing, collapse = ", "))
  Missing <- setdiff(COLS_SCENARIO_QUANTILE, names(quantiles))
  if (length(Missing)) stop("quantiles is missing columns: ", paste(Missing, collapse = ", "))
  Spectra <- as.data.table(spectra)[, COLS.MCE, with = FALSE]
  Spectra[, p := .normalizeProbability(p, "spectra p")]
  Quantiles <- as.data.table(quantiles)[, COLS_SCENARIO_QUANTILE, with = FALSE]
  .checkPaths(spectra = Spectra, quantiles = Quantiles)
  .checkScenarioGrid(scenario = scenario, spectra = Spectra)
  Spectra <- combineScenarioBranches(spectra = Spectra, quantiles = Quantiles, OQWeight = OQWeight)
  OUT <- rbindlist(list(Spectra, .buildMCEEnvelope(spectra = Spectra)), use.names = TRUE)
  setorder(OUT, ID, siteID, Vs30, Tn, p)
  .checkMCE(OUT)
  setindex(OUT, NULL)
  OUT[]
}
