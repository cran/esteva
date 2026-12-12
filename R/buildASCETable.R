# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Schema of ASCETable (COLS.ASCE) and key of one ordinate
# (KEY.PROBABILISTIC).
COLS.ASCE <- c(
  "Spectrum", "siteID", "Vs30", "ID", "p", "Tn", "SaF",
  "SDS", "SD1", "SMS", "SM1"
)
KEY.PROBABILISTIC <- c("ID", "siteID", "Vs30", "Tn")

# Values of ASCE/SEI 7-22 Chapter 21 that the composition reads. For the
# risk-targeted ordinate (Section 21.2.1): the return period of the
# uniform-hazard ordinate (years), the collapse probability at the ordinate
# and the logarithmic deviation of the generic fragility, the target collapse
# probability within the time horizon (years), and the fewest return periods
# a mean hazard curve must carry. The fraction of the MCER that the design
# spectrum (Section 21.3) and the design parameters (Section 21.4) take.
ASCE <- list(
  TR = 2474.915822,
  collapseProbability = 0.10,
  beta = 0.60,
  targetProbability = 0.01,
  timeHorizon = 50,
  minPoints = 8L,
  designFraction = 2 / 3
)

.checkProbabilisticInput <- function(UHS) {
  Required <- c(
    "TR", "Tn", "p", "SaF", "Vs30", "ID", "siteID",
    "modelID", "branch"
  )
  UHS <- as.data.table(UHS)
  if (!all(Required %in% names(UHS))) {
    stop(
      "UHSTable is missing columns: ",
      paste(setdiff(Required, names(UHS)), collapse = ", ")
    )
  }
  OUT <- UHS[, ..Required]
  OUT[, p := .normalizeProbability(p, "UHSTable$p")]
  OUT <- OUT[branch == "design-mixture" & p == "mean"]
  if (!nrow(OUT)) {
    stop("UHSTable has no design-mixture mean hazard spectra")
  }
  if (OUT[, any(
    is.na(modelID) | !nzchar(modelID) |
      is.na(ID) | ID != modelID |
      is.na(siteID) | !nzchar(siteID) |
      !is.finite(Vs30) | Vs30 <= 0 |
      !is.finite(Tn) | Tn < 0 |
      !is.finite(TR) | TR <= 0 |
      !is.finite(SaF) | SaF <= 0
  )]) {
    stop("UHSTable design-mixture mean rows are invalid")
  }
  Key <- c("modelID", "siteID", "Vs30", "Tn", "TR")
  if (anyDuplicated(OUT[, ..Key])) {
    stop("UHSTable design-mixture mean key is not unique")
  }
  Invalid <- OUT[
    order(TR),
    .(
      N = .N,
      MinTR = min(TR),
      MaxTR = max(TR),
      UniqueSa = uniqueN(SaF),
      Monotone = !is.unsorted(SaF)
    ),
    by = .(modelID, siteID, Vs30, Tn)
  ][
    N < ASCE$minPoints |
      MinTR > ASCE$TR |
      MaxTR < ASCE$TR |
      UniqueSa != N |
      !Monotone
  ]
  if (nrow(Invalid)) {
    stop(
      "UHSTable does not provide complete monotone mean curves around ",
      "the ASCE risk-targeting range"
    )
  }
  OUT[]
}

.buildProbabilisticSpectra <- function(UHS) {
  OUT <- UHS[
    order(TR),
    {
      Result <- solveRiskTargetedOrdinate(
        Sa = as.double(SaF),
        AEP = 1 / as.double(TR),
        TR = ASCE$TR,
        collapseProbability = ASCE$collapseProbability,
        beta = ASCE$beta,
        targetProbability = ASCE$targetProbability,
        timeHorizon = ASCE$timeHorizon
      )
      if (!isTRUE(Result$converged) ||
          !is.finite(Result$RTGM) || Result$RTGM <= 0) {
        stop(
          "solveRiskTargetedOrdinate did not converge for modelID=", modelID[[1L]],
          ", siteID=", siteID[[1L]],
          ", Vs30=", Vs30[[1L]],
          ", Tn=", Tn[[1L]]
        )
      }
      .(SaP = Result$RTGM)
    },
    by = .(ID = modelID, siteID, Vs30, Tn)
  ]
  setorder(OUT, ID, siteID, Vs30, Tn)
  OUT[]
}

# Deterministic lower limit of the MCER response spectra, ASCE/SEI 7-22
# Table 21.2-1 (g), by period (s) and design site class, interpolated
# linearly between its periods.
.interpolateDeterministicLimit <- local({
  Period <- c(
    0, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25,
    0.30, 0.40, 0.50, 0.75, 1, 1.5, 2, 3, 4, 5, 7.5, 10
  )
  Values <- rbind(
    A = c(
      0.50, 0.50, 0.52, 0.60, 0.81, 1.04, 1.12, 1.12, 1.01, 0.90,
      0.81, 0.69, 0.60, 0.46, 0.37, 0.26, 0.21, 0.15, 0.12, 0.10,
      0.063, 0.042
    ),
    B = c(
      0.57, 0.57, 0.58, 0.66, 0.89, 1.14, 1.25, 1.29, 1.19, 1.07,
      0.98, 0.83, 0.72, 0.54, 0.42, 0.29, 0.23, 0.17, 0.13, 0.11,
      0.068, 0.045
    ),
    BC = c(
      0.66, 0.66, 0.68, 0.75, 0.95, 1.21, 1.37, 1.53, 1.50, 1.40,
      1.30, 1.14, 1.01, 0.76, 0.60, 0.41, 0.31, 0.21, 0.16, 0.13,
      0.080, 0.052
    ),
    C = c(
      0.73, 0.73, 0.74, 0.79, 0.96, 1.19, 1.37, 1.61, 1.71, 1.71,
      1.66, 1.53, 1.38, 1.07, 0.86, 0.60, 0.45, 0.31, 0.24, 0.19,
      0.11, 0.069
    ),
    CD = c(
      0.74, 0.75, 0.75, 0.78, 0.89, 1.08, 1.24, 1.50, 1.66, 1.77,
      1.83, 1.82, 1.73, 1.41, 1.17, 0.84, 0.64, 0.45, 0.34, 0.26,
      0.15, 0.089
    ),
    D = c(
      0.69, 0.70, 0.70, 0.70, 0.76, 0.90, 1.04, 1.27, 1.44, 1.58,
      1.71, 1.80, 1.80, 1.57, 1.39, 1.09, 0.88, 0.63, 0.47, 0.36,
      0.19, 0.11
    ),
    DE = c(
      0.61, 0.62, 0.62, 0.62, 0.62, 0.71, 0.82, 1.00, 1.15, 1.30,
      1.44, 1.61, 1.68, 1.60, 1.51, 1.35, 1.19, 0.89, 0.66, 0.49,
      0.26, 0.14
    ),
    E = c(
      0.55, 0.55, 0.55, 0.55, 0.55, 0.62, 0.72, 0.87, 1.01, 1.15,
      1.30, 1.48, 1.60, 1.59, 1.58, 1.54, 1.46, 1.11, 0.81, 0.61,
      0.31, 0.17
    )
  )
  function(Tn, siteClass) {
    if (any(!is.finite(Tn) | Tn < 0 | Tn > 10) ||
        any(is.na(siteClass) | !siteClass %in% rownames(Values))) {
      stop("ASCE Table 21.2-1 requires Tn in [0,10] and Site Class A-E")
    }
    vapply(seq_along(Tn), function(i) {
      approx(
        x = Period,
        y = Values[siteClass[[i]], ],
        xout = Tn[[i]],
        method = "linear",
        rule = 1
      )$y
    }, numeric(1L))
  }
})

# Factor of ASCE/SEI 7-22 Section 21.2 that scales an ordinate of the
# geometric mean, or of a similar metric of the two horizontal components, to
# the response in the maximum horizontal direction: 1.2 for periods up to
# 0.2 s, 1.25 at 1.0 s and 1.3 from 10 s, interpolated linearly in between.
.interpolateMaximumDirectionFactor <- function(Tn) {
  approx(x = c(0.2, 1, 10), y = c(1.2, 1.25, 1.3), xout = Tn, method = "linear", rule = 2)$y
}

.checkDeterministicInput <- function(MCE, scenario) {
  MCE <- as.data.table(MCE)
  if (!identical(names(MCE), COLS.MCE)) {
    stop("MCETable has an invalid schema")
  }
  Required <- c("ID", "siteID")
  scenario <- as.data.table(scenario)
  if (!all(Required %in% names(scenario))) {
    stop(
      "ScenarioTable is missing columns: ",
      paste(setdiff(Required, names(scenario)), collapse = ", ")
    )
  }
  Scenario <- scenario[, ..Required]
  if (!nrow(Scenario) || anyDuplicated(Scenario) ||
      Scenario[, any(is.na(ID) | !nzchar(ID) |
                     is.na(siteID) | !nzchar(siteID))]) {
    stop("ScenarioTable has an invalid scenario identity")
  }
  Scenario <- unique(Scenario)
  OUT <- MCE[, ..COLS.MCE]
  OUT[, p := .normalizeProbability(p, "MCETable$p")]
  # The deterministic MCER reads the 84th percentile (ASCE/SEI 7-22 21.2.2).
  OUT <- OUT[p == .formatP(0.84) & .isMixedScenarioID(ID)]
  ActualScenarios <- unique(OUT[, .(ID, siteID)])
  if (!nrow(OUT) ||
      nrow(fsetdiff(Scenario, ActualScenarios)) ||
      nrow(fsetdiff(ActualScenarios, Scenario))) {
    stop("MCETable has no mixed p84 rows for the declared scenarios")
  }
  Cells <- unique(OUT[, .(siteID, Vs30, Tn)])
  Expected <- merge(
    Scenario,
    Cells,
    by = "siteID",
    allow.cartesian = TRUE,
    sort = FALSE
  )
  Actual <- unique(OUT[, .(ID, siteID, Vs30, Tn)])
  setcolorder(Expected, names(Actual))
  if (nrow(fsetdiff(Expected, Actual)) ||
      nrow(fsetdiff(Actual, Expected))) {
    stop("MCETable mixed p84 scenario coverage is incomplete")
  }
  if (OUT[, any(
    !is.finite(Vs30) | Vs30 <= 0 |
      !is.finite(Tn) | Tn < 0 |
      !is.finite(Sa) | Sa <= 0 |
      !is.finite(SaF) | SaF <= 0 |
      !is.finite(AF) | AF <= 0 |
      !is.finite(Vref) | !.isReferenceVs30(Vref, VREF)
  )]) {
    stop("MCETable mixed p84 rows have invalid lineage")
  }
  if (OUT[, anyDuplicated(.SD),
          .SDcols = c("ID", "siteID", "Vs30", "Tn")]) {
    stop("MCETable mixed p84 scenario key is not unique")
  }
  OUT[]
}

.buildDeterministicSpectra <- function(MCE) {
  OUT <- MCE[
    order(-SaF, ID),
    .SD[1L],
    by = .(siteID, Vs30, Tn)
  ]
  OUT[, .(siteID, Vs30, Tn, SaScenario = SaF)]
}

.combineASCESpectra <- function(probabilistic, deterministic) {
  probabilistic[, siteClass := .classifyDesignSite(Vs30)]
  probabilistic[, SaLower := .interpolateDeterministicLimit(Tn, siteClass)]
  OUT <- deterministic[
    probabilistic,
    on = .(siteID, Vs30, Tn)
  ]
  if (nrow(OUT) != nrow(probabilistic) ||
      OUT[, any(!is.finite(SaScenario) | SaScenario <= 0)]) {
    stop("DSHA scenarios do not cover every probabilistic MCER cell")
  }
  # The probabilistic (Section 21.2.1) and the deterministic (Section 21.2.2)
  # ordinates in the maximum horizontal direction; the Table 21.2-1 limit is
  # not scaled.
  OUT[, c("SaP", "SaScenario") := {
    AUX <- .interpolateMaximumDirectionFactor(Tn)
    list(AUX * SaP, AUX * SaScenario)
  }]
  OUT[, SaD := pmax(SaScenario, SaLower)]
  OUT[, SaM := pmin(SaP, SaD)]
  if (OUT[, any(!is.finite(SaM) | SaM <= 0)]) {
    stop("ASCE MCER combination produced invalid ordinates")
  }

  Parameters <- OUT[, {
    AUX <- .cleanDesignSpectrum(Tn = Tn, Sa = SaM)
    estimateDesignParameters(Tn = AUX$Tn, Sa = AUX$Sa, VS30 = Vs30[[1L]])
  }, by = .(ID, siteID, Vs30)]

  MCER <- OUT[, .(
    Spectrum = "mcer",
    siteID,
    Vs30,
    ID,
    p = "mean",
    Tn,
    SaF = SaM
  )]
  Design <- copy(MCER)[, `:=`(
    Spectrum = "design",
    SaF = ASCE$designFraction * SaF
  )]
  Product <- rbindlist(list(MCER, Design), use.names = TRUE)
  Product <- Parameters[
    Product,
    on = .(ID, siteID, Vs30)
  ]
  # ASCE 7-22 Sec. 11.4.5 code-form spectrum on the same mesh. No
  # jurisdictional TL map applies outside the US, so the SD1/Tn branch
  # runs to the end of the mesh — a documented deviation; the mesh ends
  # at periods where TL rarely governs.
  Code <- Product[Spectrum == "mcer"]
  Code[, Spectrum := "code"]
  Code[, SaF := {
    AUX <- 0.2 * SD1 / SDS
    fcase(
      Tn < AUX, SDS * (0.4 + 0.6 * Tn / AUX),
      Tn <= SD1 / SDS, SDS,
      Tn > SD1 / SDS, SD1 / Tn
    )
  }]
  Product <- rbindlist(list(Product, Code), use.names = TRUE)
  setcolorder(Product, COLS.ASCE)
  setorder(Product, Spectrum, siteID, Vs30, ID, Tn)
  if (!identical(names(Product), COLS.ASCE) ||
      Product[, any(
        is.na(Spectrum) | !Spectrum %in% c("mcer", "design", "code") |
          is.na(siteID) | !nzchar(siteID) |
          !is.finite(Vs30) | Vs30 <= 0 |
          is.na(ID) | !nzchar(ID) |
          p != "mean" |
          !is.finite(Tn) | Tn < 0 |
          !is.finite(SaF) | SaF <= 0 |
          !is.finite(SDS) | SDS <= 0 |
          !is.finite(SD1) | SD1 <= 0 |
          !is.finite(SMS) | SMS <= 0 |
          !is.finite(SM1) | SM1 <= 0
      )] ||
      Product[, anyDuplicated(.SD),
              .SDcols = c("Spectrum", KEY.PROBABILISTIC)]) {
    stop("ASCETable is invalid")
  }
  Pair <- dcast(
    Product,
    ID + siteID + Vs30 + Tn ~ Spectrum,
    value.var = "SaF"
  )
  if (nrow(Pair) * 3L != nrow(Product) ||
      any(abs(Pair$design - ASCE$designFraction * Pair$mcer) >
          1e-12 * pmax(1, abs(Pair$mcer)))) {
    stop("ASCETable design spectrum is not two thirds of MCER")
  }
  Product[]
}

#' Build the ASCE table of MCER and design spectra
#'
#' Builds, with the name of the product, the global `ASCETable` that the
#' `mcer` step publishes: the ASCE/SEI 7-22 Chapter 21 composition of the
#' site-specific MCER spectrum (chapter "MCER spectrum composition"). The
#' probabilistic ordinate is [solveRiskTargetedOrdinate()] of every
#' design-mixture mean hazard curve with the values of `ASCE`; the
#' deterministic ordinate is the largest mixed 84th-percentile scenario
#' ordinate. Both are scaled to the maximum horizontal direction with the
#' factors of Section 21.2, 1.2 up to 0.2 s, 1.25 at 1 s and 1.3 from 10 s,
#' interpolated linearly in the period; the deterministic ordinate is then not
#' taken below the Table 21.2-1 lower limit of the design site class, which is
#' not scaled. The MCER ordinate is the lesser of the two, the design spectrum
#' two thirds of it, and the code-form spectrum of Section 11.4.5 runs its
#' SD1/T branch to the end of the period mesh without a TL. The input spectra
#' are assumed to be in the geometric mean of the two horizontal components or
#' in another component that is not the maximum direction; spectra already in
#' the maximum direction are outside this contract. Source eligibility belongs
#' to the caller; these tables alone do not establish code conformance.
#' @param UHS Composed probabilistic UHS (`UHSTable`) with the design-mixture
#'   mean curves: at least `ASCE$minPoints` return periods around `ASCE$TR`
#'   for every model, site, velocity and period; other columns are not read.
#' @param MCE Scenario spectra (`MCETable`) with the mixed p84 rows of every
#'   declared scenario at every site, velocity and period of `UHS`.
#' @param scenario Table declaring the scenario `ID` and `siteID` pairs, as
#'   `ScenarioTable`; other columns are not read.
#' @return `ASCETable`, a new data.table without key or secondary index with
#'   the columns `Spectrum` (`"mcer"`, `"design"` or `"code"`), `siteID`,
#'   `Vs30`, `ID`, `p` (`"mean"`), `Tn`, `SaF`, `SDS`, `SD1`, `SMS` and
#'   `SM1`, ordered by `Spectrum`, `siteID`, `Vs30`, `ID` and `Tn`, with
#'   three rows per model, site, velocity and period and the Section 21.4
#'   parameters of the MCER spectrum of the model, site and velocity.
#'   Accelerations in g, periods in s, Vs30 in m/s.
#' @details Stops when a column is missing, without design-mixture mean
#'   curves, on incomplete or non-monotone curves, on an invalid `MCETable`
#'   schema or scenario identity, on incomplete scenario coverage, invalid
#'   lineage (a p84 `Vref` other than 760 m/s within `1e-12`), an ordinate
#'   that does not converge, and when the table fails its own check. Reads and
#'   writes nothing; the inputs are not modified.
#' @examples
#' Fixture <- readRDS(system.file("extdata", "products.rds", package = "esteva"))$mcer
#' head(buildASCETable(Fixture$uhs, Fixture$mce, Fixture$scenario))
#' @export
buildASCETable <- function(UHS, MCE, scenario) {
  Probabilistic <- .buildProbabilisticSpectra(UHS = .checkProbabilisticInput(UHS))
  Deterministic <- .buildDeterministicSpectra(MCE = .checkDeterministicInput(MCE = MCE, scenario = scenario))
  .combineASCESpectra(probabilistic = Probabilistic, deterministic = Deterministic)
}
