# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Tolerance of the reference identity of the two scenario branches: at
# 760 m/s, report ordinates and probability nodes of the direct and the site
# branch agree within IDENTITYTOL * max(1, |x|).
IDENTITYTOL <- 1e-6

# Quantiles at the probabilities p of a population of positive atoms x with
# non-negative weights w: equal atoms add their weights, the atoms are sorted
# and log x is interpolated linearly in the normalized cumulative weight, the
# first atom also at probability zero.
.interpolateNodeQuantile <- function(x, w, p) {
  DT <- data.table::data.table(SaF = x, w = w)
  if (DT[, any(!is.finite(SaF) | SaF <= 0 |
               !is.finite(w) | w < 0)] ||
      DT[, sum(w)] <= 0 ||
      !is.numeric(p) || !length(p) ||
      any(!is.finite(p) | p <= 0 | p >= 1)) {
    stop("Invalid weighted spectral population")
  }
  DT <- DT[w > 0, .(w = sum(w)), by = SaF]
  data.table::setorder(DT, SaF)
  DT[, probability := cumsum(w) / sum(w)]
  exp(stats::approx(
    x = c(0, DT$probability),
    y = c(log(DT$SaF[[1L]]), log(DT$SaF)),
    xout = p,
    method = "linear",
    ties = "ordered",
    rule = 2
  )$y)
}

#' Combine the direct and the site-response branch of scenario spectra
#'
#' Forms, for every scenario, site, velocity and period, the design mixture
#' of the direct OpenQuake branch and the ST20 site-response branch with the
#' weight `OQWeight` of the direct branch: its seven quantiles from the
#' probability nodes of both branches, each rescaled to the mean of its
#' branch, its mean as the weighted mean of the branch means, and its
#' amplification factor against the 760 m/s rock with
#' [fitAmplificationFactor()] (chapter "Scenario mixtures and the MCE
#' envelope"). At the 760 m/s
#' reference both branches are one population: the mixture is the direct
#' report with `AF = 1`.
#' @param spectra Report rows of both branches with the columns of
#'   `MCETable`: `Tn` (s), `p` (the seven labels and `"mean"`,
#'   normalized once), `Sa` (rock, g), `SaF` (branch, g), `AF`, `Vs30` and
#'   `Vref` (m/s), `ID` and `siteID`; other columns are not read. A direct
#'   row has `ID` = `<scenario>`, `Sa` = `SaF`, `AF` missing and `Vref` =
#'   `Vs30`; a site row has `ID` = `<scenario>.site`, `Vref` = 760 and as
#'   `Sa` the `Sa` of the direct 760 m/s report of its scenario, site, `Tn`
#'   and `p`.
#' @param quantiles Probability nodes of both branches with the columns of
#'   `ScenarioQuantileTable`: `Tn`, `u`, `w`, `SaF`, `Vs30`,
#'   `Vref`, `ID` and `siteID`.
#' @param OQWeight Weight of the direct branch in the mixture, one finite
#'   value in \[0, 1\]: the `uhsOQWeight` of the project contract.
#' @return A new data.table without key with the columns of
#'   `MCETable`, ordered by `ID`, `siteID`, `Vs30`, `Tn` and `p`:
#'   the mixture rows (`ID` = scenario, `Sa` the 760 m/s rock ordinate, `SaF`
#'   the mixture, `AF` its factor, `Vref` = 760) and the branch rows as
#'   diagnostics (`<scenario>.oq` for the direct branch, with `AF` missing and
#'   `Vref` = `Vs30`; `<scenario>.site` for the site branch).
#' @details Stops when `OQWeight` is invalid, when a column is missing, on an
#'   invalid probability label, when a row breaks the lineage of its branch,
#'   when the rock ordinate of a site row differs from the direct 760 m/s
#'   report (or that report is missing) beyond `1e-6 max(1, |x|)`, on an
#'   envelope identifier (`MCE`, `max`, `min`, `<x>.max`) or a dotted
#'   identifier other than `<scenario>.site`, when a scenario, site, velocity
#'   and period lacks exactly one report or node of each branch, when the
#'   branches differ at the reference beyond `1e-6 max(1, |x|)`, when a branch
#'   mean or weight is missing, when the nodes or the mixture are not finite
#'   and positive, on the errors of [fitAmplificationFactor()] and when the
#'   result key repeats.
#'   Reads and writes nothing; the inputs are not modified.
#' @examples
#' \dontrun{
#' # Requires the spectra and quantiles of OpenQuake scenario calculations:
#' # Spectra and Quantiles hold the UHSTable and ScenarioQuantileTable rows of
#' # the direct and site-response branches.
#' combineScenarioBranches(Spectra, Quantiles, OQWeight = 0.5)
#' }
#' @export
combineScenarioBranches <- function(spectra, quantiles, OQWeight) {
  if (!is.numeric(OQWeight) || length(OQWeight) != 1L ||
      !is.finite(OQWeight) || OQWeight < 0 || OQWeight > 1) {
    stop("OQWeight must be one finite value between 0 and 1")
  }
  Missing <- setdiff(COLS.MCE, names(spectra))
  if (length(Missing)) stop("spectra is missing columns: ", paste(Missing, collapse = ", "))
  Missing <- setdiff(COLS_SCENARIO_QUANTILE, names(quantiles))
  if (length(Missing)) stop("quantiles is missing columns: ", paste(Missing, collapse = ", "))
  Report <- as.data.table(spectra)[, COLS.MCE, with = FALSE]
  Report[, p := .normalizeProbability(p, "spectra p")]
  Nodes <- as.data.table(quantiles)[, COLS_SCENARIO_QUANTILE, with = FALSE]
  .checkBranchLineage(spectra = Report, quantiles = Nodes)
  Report[, `:=`(
    scenarioID = sub("[.]site$", "", ID),
    branch = data.table::fifelse(grepl("[.]site$", ID), "st20", "oq-direct")
  )]
  Nodes[, `:=`(
    scenarioID = sub("[.]site$", "", ID),
    branch = data.table::fifelse(grepl("[.]site$", ID), "st20", "oq-direct")
  )]
  Groups <- c("scenarioID", "siteID", "Vs30", "Tn")
  Coverage <- Report[, .(
    Branches = paste(sort(branch), collapse = "\r"),
    N = .N
  ), by = c(Groups, "p")]
  ExpectedBranches <- paste(c("oq-direct", "st20"), collapse = "\r")
  if (Coverage[, any(N != 2L | Branches != ExpectedBranches)]) {
    stop("Scenario mixture requires one OQ-direct and one ST20 report")
  }
  NodeCoverage <- Nodes[, .(
    Branches = paste(sort(branch), collapse = "\r"),
    N = .N
  ), by = c(Groups, "u")]
  if (NodeCoverage[, any(N != 2L | Branches != ExpectedBranches)]) {
    stop("Scenario mixture requires one OQ-direct and one ST20 node")
  }

  # The ST20 path at its 760-m/s reference is an identity transform of the
  # OpenQuake population. Validate both the report and the quadrature before
  # using the bypass; otherwise a damaged or stale ST20 path would be hidden.
  Report760 <- Report[
    .isReferenceVs30(Vs30, VREF),
    .(
      Sa.oq = Sa[branch == "oq-direct"],
      SaF.oq = SaF[branch == "oq-direct"],
      SaF.site = SaF[branch == "st20"]
    ),
    by = c(Groups, "p")
  ]
  Nodes760 <- Nodes[
    .isReferenceVs30(Vs30, VREF),
    .(
      w.oq = w[branch == "oq-direct"],
      w.site = w[branch == "st20"],
      SaF.oq = SaF[branch == "oq-direct"],
      SaF.site = SaF[branch == "st20"]
    ),
    by = c(Groups, "u")
  ]
  if (Report760[, any(
    abs(SaF.oq - Sa.oq) > IDENTITYTOL * pmax(1, abs(SaF.oq)) |
      abs(SaF.site - SaF.oq) > IDENTITYTOL * pmax(1, abs(SaF.oq))
  )] ||
      Nodes760[, any(
        abs(w.site - w.oq) > IDENTITYTOL * pmax(1, abs(w.oq)) |
          abs(SaF.site - SaF.oq) > IDENTITYTOL * pmax(1, abs(SaF.oq))
      )]) {
    stop("Scenario mixture violates the Vs30=760 identity tolerance")
  }
  IdentityReport <- Report[
    branch == "oq-direct" & .isReferenceVs30(Vs30, VREF),
    c(Groups, "p", "Sa", "SaF"),
    with = FALSE
  ]
  IdentityReport[, branch := "st20"]
  data.table::setnames(IdentityReport, c("Sa", "SaF"), c("Sa.identity", "SaF.identity"))
  Report[IdentityReport, on = c(Groups, "p", "branch"), `:=`(
    Sa = i.Sa.identity,
    SaF = i.SaF.identity,
    AF = 1
  )]
  IdentityNodes <- Nodes[
    branch == "oq-direct" & .isReferenceVs30(Vs30, VREF),
    c(Groups, "u", "w", "SaF"),
    with = FALSE
  ]
  IdentityNodes[, branch := "st20"]
  data.table::setnames(IdentityNodes, c("w", "SaF"), c("w.identity", "SaF.identity"))
  Nodes[IdentityNodes, on = c(Groups, "u", "branch"), `:=`(
    w = i.w.identity,
    SaF = i.SaF.identity
  )]

  Means <- Report[p == "mean", c(Groups, "branch", "SaF"), with = FALSE]
  data.table::setnames(Means, "SaF", "componentMean")
  Means[, componentWeight := data.table::fifelse(branch == "oq-direct", OQWeight, 1 - OQWeight)]
  if (Means[, anyDuplicated(.SD), .SDcols = c(Groups, "branch")] ||
      nrow(Means) != 2L * data.table::uniqueN(Means[, ..Groups])) {
    stop("Scenario mixture component means are incomplete")
  }
  Nodes[Means, on = c(Groups, "branch"), `:=`(
    componentMean = i.componentMean,
    componentWeight = i.componentWeight
  )]
  if (Nodes[, any(!is.finite(componentMean) | componentMean <= 0 |
                  !is.finite(componentWeight) | componentWeight < 0)]) {
    stop("Scenario mixture nodes lack component means or weights")
  }
  Nodes[, nodeMean := sum(w * SaF), by = c(Groups, "branch")]
  if (Nodes[, any(!is.finite(nodeMean) | nodeMean <= 0)]) {
    stop("Scenario mixture nodes have an invalid implied mean")
  }
  Nodes[, SaF := SaF * componentMean / nodeMean]

  Quantiles <- Nodes[, .(
    p = .formatP(PTARGET),
    SaF = .interpolateNodeQuantile(SaF, componentWeight * w, PTARGET)
  ), by = Groups]
  Mean <- Means[, .(p = "mean", SaF = sum(componentWeight * componentMean)), by = Groups]
  Mixed <- data.table::rbindlist(l = list(Quantiles, Mean), use.names = TRUE)
  if (OQWeight == 0 || OQWeight == 1) {
    EndpointBranch <- if (OQWeight == 1) "oq-direct" else "st20"
    Endpoint <- Report[branch == EndpointBranch, c(Groups, "p", "SaF"), with = FALSE]
    data.table::setnames(Endpoint, "SaF", "SaF.endpoint")
    Mixed[Endpoint, on = c(Groups, "p"), SaF := i.SaF.endpoint]
  }

  Rock <- Report[branch == "st20", c(Groups, "p", "Sa"), with = FALSE]
  Mixed <- Rock[Mixed, on = c(Groups, "p")]
  if (Mixed[, any(!is.finite(Sa) | Sa <= 0 | !is.finite(SaF) | SaF <= 0)]) {
    stop("Scenario mixture has invalid rock or surface ordinates")
  }
  AUX <- Mixed[
    ,
    fitAmplificationFactor(.SD[, .(Tn, p, Sa, SaF)])[, .(Tn, p, AF)],
    by = .(scenarioID, siteID, Vs30)
  ]
  Mixed[AUX, on = c("scenarioID", "siteID", "Vs30", "Tn", "p"), AF := i.AF]
  Mixed[, `:=`(Vref = VREF, ID = scenarioID)]

  # At the reference condition both paths are the same physical population.
  # Copy the complete direct report instead of reinverting duplicated atoms.
  Bypass <- Report[
    branch == "oq-direct" & .isReferenceVs30(Vs30, VREF),
    c(Groups, "p", "Sa", "SaF"),
    with = FALSE
  ]
  if (nrow(Bypass)) {
    data.table::setnames(Bypass, c("Sa", "SaF"), c("Sa.bypass", "SaF.bypass"))
    Mixed[Bypass, on = c(Groups, "p"), `:=`(
      Sa = i.Sa.bypass,
      SaF = i.SaF.bypass,
      AF = 1
    )]
    if (Mixed[.isReferenceVs30(Vs30, VREF), any(
      abs(SaF - Sa) > IDENTITYTOL * pmax(1, abs(Sa)) | AF != 1
    )]) {
      stop("Scenario mixture violates the Vs30=760 identity tolerance")
    }
  }

  Diagnostic <- data.table::copy(Report)
  Diagnostic[branch == "oq-direct", ID := paste0(scenarioID, ".oq")]
  Diagnostic[, c("scenarioID", "branch") := NULL]
  Mixed[, scenarioID := NULL]
  OUT <- data.table::rbindlist(
    l = list(Mixed[, ..COLS.MCE], Diagnostic[, ..COLS.MCE]),
    use.names = TRUE
  )
  data.table::setorder(OUT, ID, siteID, Vs30, Tn, p)
  if (OUT[, anyDuplicated(.SD), .SDcols = c("ID", "siteID", "Vs30", "Tn", "p")]) {
    stop("Scenario mixture product key is not unique")
  }
  OUT[]
}
