# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Build the DEQ table of design-criterion spectra
#'
#' Reproduces, with the name of the product, the global `DEQTable` that the
#' `deq` step of esteva publishes: the design-mixture branch of a
#' composed UHS read at the return periods of a fixed table of ANCOLD, CDA
#' and GISTM design criteria by consequence class and stage (chapter
#' "Design-criterion spectra for dams"). A criterion with a range keeps the
#' spectra of its two endpoints and their pointwise arithmetic mean; a
#' single-period criterion repeats its endpoint. The fractile each criterion
#' is defined on travels as `p.required`, and `MCE` marks the criteria the
#' table names as MCE (metadata, not a substituted curve). The 500- and
#' 2500-year spectra stand for the 1/475 and 1/2475 criteria, and 0.84 for
#' the ANCOLD 85th fractile; this function does not certify compliance.
#' @param UHS Composed probabilistic UHS (`UHSTable`, as [buildUHSTable()]
#'   writes it): the three branches, the mean and the seven quantiles, and
#'   every return period the criteria read.
#' @return `DEQTable`, a new data.table without key: for every spectral family
#'   of the design-mixture branch with `p` in `"mean"`, `"0.50"` and
#'   `"0.84"` and every criterion, the rows `Bound` = `"lower"` and `"upper"`
#'   with the columns `TR`, `Tn`, `p`, `Sa`, `SaF`, `AF`, `Vs30`, `Vref`,
#'   `ID`, `siteID`, `modelID`, `branch`, `oqWeight`, `Standard`, `Class`,
#'   `Stage`, `TR.lower`, `TR.upper`, `MCE`, `p.required`, `Source`,
#'   `Sa.design`, `SaF.design` and `Bound`. `p` carries the canonical labels.
#'   Rows are grouped by criterion, first the single-period criteria and then
#'   the ranges, each in the order of the criteria table; within a criterion,
#'   by spectral family and period in the row order of the design-mixture
#'   rows of `UHS`; in each, the `lower` row and then the `upper` row (the
#'   order of the reference products). `Sa.design` and `SaF.design` are the endpoint
#'   means in g; periods in s, return periods in years.
#' @details The labels `p` of the design-mixture rows are normalized once
#'   (`"0.5"` reads as `"0.50"` and `"MEAN"` as `"mean"`). Stops on the
#'   errors of the `UHSTable` check, missing columns, invalid branch
#'   provenance or rock-reference lineage (a `Vref` other than 760 m/s within
#'   `1e-12`), missing `p` labels or return periods, incomplete coverage and
#'   when the table fails its own check. Reads and writes nothing; `UHS` is
#'   not modified.
#' @examples
#' UHS <- readRDS(system.file("extdata", "deq.rds", package = "esteva"))
#' head(buildDEQTable(UHS))
#' @export
buildDEQTable <- function(UHS) {
  UHSTable <- as.data.table(UHS)
  .checkUHSProduct(DT = UHSTable)

  # The statistics the criteria are defined on (p.required): the mean, the
  # median of the ANCOLD SEE criteria Low to High A and 0.84 for Extreme and
  # for the ANCOLD post-closure criteria.
  P <- c("mean", .formatP(c(0.50, 0.84)))
  PROVENANCE <- c("modelID", "branch", "oqWeight")
  KEY <- c("siteID", "ID", PROVENANCE, "Vs30", "p", "TR", "Tn")
  REQUIRED <- c(KEY, "Sa", "SaF", "AF", "Vref")
  AUX <- setdiff(REQUIRED, names(UHSTable))
  if (length(AUX)) {
    stop("UHSTable missing required DEQ column(s): ",
         paste(AUX, collapse = ", "))
  }
  if (UHSTable[, any(
    is.na(ID) | !nzchar(ID) |
      is.na(siteID) | !nzchar(siteID) |
      is.na(modelID) | !nzchar(modelID) |
      is.na(branch) | !branch %in% BRANCHES |
      !is.finite(oqWeight) | oqWeight < 0 | oqWeight > 1
  )]) {
    stop("UHSTable has invalid UHS branch provenance")
  }
  ExpectedDesignRows <- nrow(UHSTable) / length(BRANCHES)
  DesignRows <- UHSTable[branch == "design-mixture"]
  if (!nrow(DesignRows)) {
    stop("UHSTable has no design-mixture branch for DEQ")
  }
  if (nrow(DesignRows) != ExpectedDesignRows) {
    stop("DEQ design-mixture selection changed row cardinality: expected ",
         ExpectedDesignRows, ", found ", nrow(DesignRows))
  }
  if (DesignRows[, any(
    ID != modelID |
      !is.finite(Sa) | Sa <= 0 |
      !is.finite(SaF) | SaF <= 0 |
      !is.finite(AF) | AF <= 0 |
      !is.finite(Vref) | !.isReferenceVs30(Vref, VREF)
  )]) {
    stop("UHSTable design-mixture rows have invalid rock-reference lineage")
  }
  UHSTable <- DesignRows
  UHSTable[, p := .normalizeProbability(p, "UHSTable$p")]
  AUX <- setdiff(P, unique(UHSTable$p))
  if (length(AUX)) {
    stop("UHSTable missing required p value(s) for DEQ: ",
         paste(AUX, collapse = ", "))
  }
  AUX <- UHSTable[, .N, by = KEY][N > 1L]
  if (nrow(AUX)) {
    stop("UHSTable is not unique by ", paste(KEY, collapse = ", "))
  }

  # The criteria table (chapter "Design-criterion spectra for dams"), return
  # periods in years on the processed UHS grid: the 500- and 2500-year
  # spectra stand for the 1/475 and 1/2,475 criteria, and a range is
  # resolved as the pointwise arithmetic mean of its two endpoints.
  # p.required carries the statistic each criterion is defined on, so the
  # rule lives with the criterion instead of in every report script. The
  # GISTM probabilities are those of GISTM (2020) Table 3, p. 36, which names
  # no statistic and attaches its MCE note (note 2) to every probability of
  # the table, so every GISTM criterion carries the MCE flag. The ANCOLD
  # probabilities and fractiles are those of Table 7 of the July 2019
  # addendum to its Guidelines on Tailings Dams, p. 8 (the median for SEE
  # Low to High A, the 85th fractile, read as 0.84, for Extreme, the OBE
  # without a fractile, read as the mean); its post-closure case, p. 9, is
  # the greater of the MCE and the 1/10,000 AEP event for every tailings
  # dam, without a statistic, read as 0.84. The mean of the CDA and GISTM
  # criteria is the proposed formulation. Pending a primary source: the CDA
  # levels.
  CriteriaTable <- rbindlist(list(
    data.table(
      Standard = "ANCOLD",
      Class = c("Low", "Significant", "High C", "High B", "High A", "Extreme"),
      Stage = "Operation",
      TR.lower = 500,
      TR.upper = c(500, 500, 1000, 1000, 1000, 1000),
      MCE = FALSE,
      p.required = "mean"
    ),
    data.table(
      Standard = "ANCOLD",
      Class = c("Low", "Significant", "High C", "High B", "High A", "Extreme"),
      Stage = "Closure",
      TR.lower = c(1000, 1000, 2000, 5000, 10000, 10000),
      TR.upper = c(1000, 1000, 2000, 5000, 10000, 10000),
      MCE = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
      p.required = .formatP(c(0.50, 0.50, 0.50, 0.50, 0.50, 0.84))
    ),
    data.table(
      Standard = "ANCOLD",
      Class = c("Low", "Significant", "High C", "High B", "High A", "Extreme"),
      Stage = "Post-Closure",
      TR.lower = 10000,
      TR.upper = 10000,
      MCE = TRUE,
      p.required = .formatP(0.84)
    ),
    data.table(
      Standard = "CDA",
      Class = c("Low", "Significant", "High", "Very High", "Extreme"),
      Stage = "Operation",
      TR.lower = c(100, 100, 2500, 2500, 10000),
      TR.upper = c(100, 1000, 2500, 10000, 10000),
      MCE = c(FALSE, FALSE, FALSE, TRUE, TRUE),
      p.required = "mean"
    ),
    data.table(
      Standard = "CDA",
      Class = c("Low", "Significant", "High", "Very High", "Extreme"),
      Stage = "Closure",
      TR.lower = c(1000, 2500, 2500, 10000, 10000),
      TR.upper = c(1000, 2500, 10000, 10000, 10000),
      MCE = c(FALSE, FALSE, TRUE, TRUE, TRUE),
      p.required = "mean"
    ),
    data.table(
      Standard = "GISTM",
      Class = c("Low", "Significant", "High", "Very High", "Extreme"),
      Stage = "Operation",
      TR.lower = c(200, 1000, 2500, 5000, 10000),
      TR.upper = c(200, 1000, 2500, 5000, 10000),
      MCE = TRUE,
      p.required = "mean"
    ),
    data.table(
      Standard = "GISTM",
      Class = c("Low", "Significant", "High", "Very High", "Extreme"),
      Stage = "Post-Closure",
      TR.lower = 10000,
      TR.upper = 10000,
      MCE = TRUE,
      p.required = "mean"
    )
  ), use.names = TRUE)

  RangeRows <- CriteriaTable[TR.lower < TR.upper]
  EndpointTable <- rbindlist(list(
    CriteriaTable[
      TR.lower == TR.upper,
      .(Standard, Class, Stage, TR.lower, TR.upper, MCE, p.required, TR = TR.lower)
    ],
    RangeRows[
      ,
      .(Standard, Class, Stage, TR.lower, TR.upper, MCE, p.required, TR = TR.lower)
    ],
    RangeRows[
      ,
      .(Standard, Class, Stage, TR.lower, TR.upper, MCE, p.required, TR = TR.upper)
    ]
  ), use.names = TRUE)

  AUX <- setdiff(unique(EndpointTable$TR), unique(UHSTable$TR))
  if (length(AUX)) {
    stop("UHSTable missing required DEQ return period(s): ",
         paste(sort(AUX), collapse = ", "))
  }

  RequiredTR <- sort(unique(EndpointTable$TR))
  FamilyKey <- c("siteID", "ID", PROVENANCE, "Vs30", "p", "Tn")
  FamilyTable <- unique(UHSTable[p %in% P, ..FamilyKey])
  CoverageTable <- UHSTable[
    p %in% P & TR %in% RequiredTR,
    .N,
    by = FamilyKey
  ][FamilyTable, on = FamilyKey]
  AUX <- CoverageTable[is.na(N) | N != length(RequiredTR)]
  if (nrow(AUX)) {
    stop("UHSTable missing required DEQ return-period coverage in ",
         nrow(AUX), " spectral family/families")
  }

  PSHAEndpointTable <- UHSTable[p %in% P][
    EndpointTable,
    on = .(TR),
    nomatch = 0L,
    allow.cartesian = TRUE
  ]
  GroupKey <- c(
    "siteID", "ID", PROVENANCE, "Vs30", "p", "Standard", "Class", "Stage",
    "TR.lower", "TR.upper", "MCE", "p.required", "Tn"
  )
  AUX <- PSHAEndpointTable[
    ,
    .(
      N = .N,
      N.expected = if (TR.lower[[1L]] == TR.upper[[1L]]) 1L else 2L,
      Vref.valid = all(is.finite(Vref) & .isReferenceVs30(Vref, VREF)),
      AF.valid = all(is.finite(AF) & AF > 0),
      Sa.valid = all(is.finite(Sa) & Sa > 0),
      SaF.valid = all(is.finite(SaF) & SaF > 0)
    ),
    by = GroupKey
  ][
    N != N.expected | !Vref.valid | !AF.valid | !Sa.valid | !SaF.valid
  ]
  if (nrow(AUX)) {
    stop("UHSTable has incomplete or invalid DEQ endpoint coverage in ",
         nrow(AUX), " spectral family/families")
  }

  # base::mean, the mean of the reference products: a j of means alone would select the
  # GForce mean of data.table, whose bits differ.
  DesignTable <- PSHAEndpointTable[
    ,
    .(Sa = base::mean(Sa), SaF = base::mean(SaF)),
    by = GroupKey
  ]

  COLS <- c(
    "TR", "Tn", "p", "Sa", "SaF", "AF", "Vs30", "Vref", "ID", "siteID",
    PROVENANCE,
    "Standard", "Class", "Stage", "TR.lower", "TR.upper", "MCE", "p.required",
    "Source"
  )
  DESIGNCOLS <- c("Sa.design", "SaF.design")
  setnames(DesignTable, c("Sa", "SaF"), DESIGNCOLS)
  PSHACandidates <- PSHAEndpointTable[
    ,
    c(COLS[COLS != "Source"]),
    with = FALSE
  ][
    DesignTable,
    on = GroupKey
  ]
  PSHACandidates[, Source := "PSHA"]
  DEQTable <- PSHACandidates[
    ,
    {
      OUT <- .SD[order(SaF, TR)]
      if (.N == 1L) OUT <- OUT[c(1L, 1L)]
      OUT[, Bound := c("lower", "upper")]
      OUT
    },
    by = GroupKey
  ]
  setcolorder(DEQTable, c(COLS, DESIGNCOLS, "Bound"))

  KEY <- c(
    "siteID", "ID", PROVENANCE, "Vs30", "p",
    "Standard", "Class", "Stage", "Tn"
  )
  AUX <- DEQTable[
    ,
    .(
      N = .N,
      N.bound = uniqueN(Bound),
      Bounds.valid = setequal(Bound, c("lower", "upper")),
      Sources.valid = all(Source == "PSHA"),
      Order.valid = SaF[Bound == "lower"] <= SaF[Bound == "upper"],
      Design.valid =
        all(is.finite(Sa) & Sa > 0) &&
        all(is.finite(AF) & AF > 0) &&
        all(is.finite(Vref) & .isReferenceVs30(Vref, VREF)) &&
        uniqueN(Sa.design) == 1L && all(is.finite(Sa.design)) &&
        uniqueN(SaF.design) == 1L && all(is.finite(SaF.design)) &&
        isTRUE(all.equal(Sa.design[[1L]], mean(Sa))) &&
        isTRUE(all.equal(SaF.design[[1L]], mean(SaF)))
    ),
    by = KEY
  ][
    N != 2L | N.bound != 2L | !Bounds.valid | !Sources.valid |
      !Order.valid | !Design.valid
  ]
  if (nrow(AUX)) {
    stop("DEQTable has invalid lower/upper bounds in ", nrow(AUX),
         " spectral family/families")
  }
  ExpectedRows <- FamilyTable[, .N] * CriteriaTable[, .N] * 2L
  if (nrow(DEQTable) != ExpectedRows) {
    stop("DEQTable row cardinality changed: expected ", ExpectedRows,
         ", found ", nrow(DEQTable))
  }

  DEQTable[]
}
