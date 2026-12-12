# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Schemas and checks of the UHS leaves (direct, rock, composed) and of the
# rock reference of the composed branches.
COLS.UHS <- c(
  "TR", "Tn", "p", "Sa", "SaF", "AF", "Vs30", "Vref", "ID", "siteID",
  "modelID", "branch", "oqWeight", "muLn", "sigmaLn"
)
COLS.UHS.direct <- c(
  "TR", "Tn", "p", "Sa", "SaF", "AF", "Vs30", "Vref", "ID", "siteID",
  "k", "muLn", "sigmaLn", "w"
)
COLS.UHS.rock <- c(
  "ID", "siteID", "TR", "Tn", "Sa", "Vs30", "Vref", "SaF", "AF",
  "k", "muLn", "sigmaLn", "w", "fitErr"
)

# The branches of a composed UHSTable.
BRANCHES <- c("design-mixture", "oq-direct", "st20")

.checkUHSDirect <- function(DT, name = "Direct UHSTable") {
  if (!identical(names(DT), COLS.UHS.direct)) {
    stop(name, " has an invalid schema")
  }
  DT <- data.table::copy(DT)
  DT[, `:=`(
    p = .normalizeProbability(p, paste0(name, "$p")),
    k = as.character(k)
  )]
  if (DT[, any(
    is.na(ID) | !nzchar(ID) |
      is.na(siteID) | !nzchar(siteID) |
      !is.finite(TR) | TR <= 0 |
      !is.finite(Tn) | Tn < 0 |
      is.na(p) | !nzchar(p) |
      !is.finite(Sa) | Sa <= 0 |
      !is.finite(SaF) | SaF <= 0 |
      abs(SaF - Sa) > 1e-12 * pmax(1, abs(SaF)) |
      !is.na(AF) |
      !is.finite(Vs30) | Vs30 <= 0 |
      !is.finite(Vref) | Vref != Vs30 |
      is.na(k) | !nzchar(k) |
      !is.finite(muLn) |
      !is.finite(sigmaLn) | sigmaLn < 0 |
      !is.finite(w) | abs(w - 1) > 1e-12
  )]) {
    stop(name, " has invalid analytic OpenQuake lineage")
  }
  Key <- c("ID", "siteID", "Vs30", "TR", "Tn", "p")
  if (anyDuplicated(DT[, ..Key])) {
    stop(name, " is not unique by ", paste(Key, collapse = ", "))
  }
  Groups <- c("ID", "siteID", "Vs30", "TR", "Tn")
  Invalid <- DT[, .(
    N = .N,
    pValid = setequal(p, PLABELS) && !anyDuplicated(p),
    kCount = data.table::uniqueN(k),
    muCount = data.table::uniqueN(muLn),
    sigmaCount = data.table::uniqueN(sigmaLn)
  ), by = Groups][
    N != length(PLABELS) | !pValid | kCount != 1L |
      muCount != 1L | sigmaCount != 1L
  ]
  if (nrow(Invalid)) {
    stop(name, " must contain one analytic distribution per physical cell")
  }
  Expected <- DT[, .(Sa.expected = exp(muLn + sigmaLn^2 / 2))]
  Quantile <- DT$p != "mean"
  Expected$Sa.expected[Quantile] <- exp(
    DT$muLn[Quantile] +
      DT$sigmaLn[Quantile] *
        stats::qnorm(as.numeric(DT$p[Quantile]))
  )
  if (Expected[, any(
    !is.finite(Sa.expected) |
      abs(Sa.expected / DT$Sa - 1) > 1e-10
  )]) {
    stop(name, " report rows do not match its analytic parameters")
  }
  invisible(TRUE)
}

.checkUHSRock <- function(DT, name = "UHSRock") {
  if (!identical(names(DT), COLS.UHS.rock)) {
    stop(name, " has an invalid schema")
  }
  if (DT[, any(
    is.na(ID) | !nzchar(ID) |
      is.na(siteID) | !nzchar(siteID) |
      !is.finite(TR) | TR <= 0 |
      !is.finite(Tn) | Tn < 0 |
      !is.finite(Sa) | Sa <= 0 |
      !is.finite(SaF) | SaF <= 0 |
      abs(SaF - Sa) > 1e-12 * pmax(1, abs(SaF)) |
      !is.na(AF) |
      !is.finite(Vs30) | !.isReferenceVs30(Vs30, VREF) |
      !is.finite(Vref) | !.isReferenceVs30(Vref, VREF) |
      is.na(k) | !nzchar(as.character(k)) |
      !is.finite(muLn) |
      !is.finite(sigmaLn) | sigmaLn < 0 |
      !is.finite(w) | w <= 0 |
      !is.finite(fitErr) | fitErr < 0
  )]) {
    stop(name, " has invalid analytic 760-m/s rock lineage")
  }
  Key <- c("ID", "siteID", "TR", "Tn", "k")
  if (anyDuplicated(DT[, ..Key])) {
    stop(name, " is not unique by ", paste(Key, collapse = ", "))
  }
  Groups <- c("ID", "siteID", "TR")
  Invalid <- DT[, .(
    components = uniqueN(k),
    weightsValid = all(abs(w - 1) <= 1e-12),
    hasPGA = any(Tn == 0)
  ), by = Groups][
    components != 1L | !weightsValid | !hasPGA
  ]
  if (nrow(Invalid)) {
    stop(name, " must contain one period-wise lognormal per spectrum")
  }
  Implied <- DT[, .(
    relativeError = abs(exp(muLn + sigmaLn^2 / 2) / Sa - 1)
  )]
  if (Implied[, any(!is.finite(relativeError) | relativeError > 1e-12)]) {
    stop(name, " analytic parameters do not preserve Sa")
  }
  invisible(TRUE)
}

.checkUHSReference <- function(product, rock, name = "UHSTable") {
  product <- data.table::copy(product)
  rock <- data.table::copy(rock)
  product[, p := .normalizeProbability(p, paste0(name, "$p"))]
  Key <- c("modelID", "siteID", "TR", "Tn", "p")
  TargetKey <- c(Key, "Vs30", "branch")
  Target <- product[
    branch %in% c("design-mixture", "st20"),
    .(modelID, siteID, TR, Tn, p, branch, Vs30, Sa)
  ]
  Reference <- rock[, {
    summarizeMixtureSpectrum(.SD[, .(Tn, k, muLn, sigmaLn, w)], nodes = FALSE)$report[, .(Tn, p, Sa.rock = Sa)]
  }, by = .(modelID = ID, siteID, TR)]
  if (anyDuplicated(Target, by = TargetKey) ||
      anyDuplicated(Reference, by = Key)) {
    stop(name, " or UHSRock has duplicate rock-reference keys")
  }
  if (nrow(data.table::fsetdiff(
        unique(Target[, ..Key]), Reference[, ..Key]
      )) ||
      nrow(data.table::fsetdiff(
        Reference[, ..Key], unique(Target[, ..Key])
      ))) {
    stop(name, " and UHSRock have different rock-reference keys")
  }
  Joined <- merge(
    Target,
    Reference,
    by = Key,
    all.x = TRUE,
    sort = FALSE
  )
  if (nrow(Joined) != nrow(Target) ||
      Joined[, any(
        !is.finite(Sa.rock) |
          abs(Sa - Sa.rock) > 1e-12 * pmax(1, abs(Sa.rock))
      )]) {
    stop(name, " does not preserve the exact UHSRock Sa reference")
  }
  invisible(TRUE)
}

.checkUHSProduct <- function(DT, name = "UHSTable") {
  if (!identical(names(DT), COLS.UHS)) {
    stop(name, " has an invalid consolidated schema")
  }
  DT <- data.table::copy(DT)
  DT[, p := .normalizeProbability(p, paste0(name, "$p"))]
  if (DT[, any(
    is.na(ID) | !nzchar(ID) |
      is.na(siteID) | !nzchar(siteID) |
      is.na(p) | !nzchar(p) |
      !is.finite(Vs30) | Vs30 <= 0 |
      !is.finite(TR) | TR <= 0 |
      !is.finite(Tn) | Tn < 0 |
      is.na(modelID) | !nzchar(modelID) |
      is.na(branch) | !branch %in% BRANCHES |
      !is.finite(oqWeight) | oqWeight < 0 | oqWeight > 1 |
      !is.finite(muLn) |
      !is.finite(sigmaLn) | sigmaLn < 0
  )] || DT[, data.table::uniqueN(oqWeight)] != 1L) {
    stop(name, " has invalid key or branch provenance")
  }
  ExpectedID <- data.table::fifelse(
    DT$branch == "oq-direct", paste0(DT$modelID, ".oq"),
    data.table::fifelse(
      DT$branch == "st20",
      paste0(DT$modelID, ".site"),
      DT$modelID
    )
  )
  if (any(DT$ID != ExpectedID, na.rm = FALSE)) {
    stop(name, " ID does not agree with modelID and branch")
  }
  Key <- c("ID", "siteID", "Vs30", "TR", "Tn", "p")
  if (anyDuplicated(DT[, ..Key])) {
    stop(name, " is not unique by ", paste(Key, collapse = ", "))
  }

  Groups <- c("modelID", "siteID", "Vs30", "TR", "Tn")
  Invalid <- DT[
    ,
    .(
      N = .N,
      P.valid = setequal(p, PLABELS) && !anyDuplicated(p)
    ),
    by = c(Groups, "branch")
  ][N != length(PLABELS) | !P.valid]
  if (nrow(Invalid)) {
    stop(name, " does not contain mean plus seven quantiles per branch")
  }
  Invalid <- DT[
    ,
    .(N = .N, Branches = paste(sort(unique(branch)), collapse = ",")),
    by = c(Groups, "p")
  ][
    N != length(BRANCHES) |
      Branches != paste(sort(BRANCHES), collapse = ",")
  ]
  if (nrow(Invalid)) {
    stop(name, " does not contain one complete design/oq/site triad")
  }
  Invalid <- DT[, .(
    muCount = uniqueN(muLn),
    sigmaCount = uniqueN(sigmaLn)
  ), by = c(Groups, "branch")][muCount != 1L | sigmaCount != 1L]
  if (nrow(Invalid)) {
    stop(name, " log-moment diagnostics vary across p")
  }
  Invalid <- DT[
    p != "mean"
  ][
    order(as.numeric(p)),
    .(Monotone = !is.unsorted(SaF)),
    by = c(Groups, "branch")
  ][Monotone == FALSE]
  if (nrow(Invalid)) {
    stop(name, " contains non-monotone branch quantiles")
  }

  OQ <- DT[branch == "oq-direct"]
  if (OQ[, any(
    !is.finite(Sa) | Sa <= 0 | !is.finite(SaF) | SaF <= 0 |
      abs(SaF - Sa) > 1e-12 * pmax(1, abs(SaF)) | !is.na(AF) |
      !is.finite(Vref) | Vref != Vs30
  )]) {
    stop(name, " has invalid OpenQuake lineage")
  }
  Site <- DT[branch == "st20"]
  if (Site[, any(
    !is.finite(Sa) | Sa <= 0 | !is.finite(SaF) | SaF <= 0 |
      !is.finite(AF) | AF <= 0 | !is.finite(Vref) | !.isReferenceVs30(Vref, VREF)
  )]) {
    stop(name, " has invalid ST20 lineage")
  }
  Design <- DT[branch == "design-mixture"]
  if (Design[, any(
    !is.finite(Sa) | Sa <= 0 | !is.finite(SaF) | SaF <= 0 |
      !is.finite(AF) | AF <= 0 | !is.finite(Vref) | !.isReferenceVs30(Vref, VREF)
  )]) {
    stop(name, " has invalid design-mixture lineage")
  }
  # AF is a ratio-distribution statistic, not the row-wise SaF/Sa quotient:
  # its published family must behave as quantiles plus a mean of one
  # distribution.
  Amplified <- DT[branch != "oq-direct"]
  Upper <- .formatP(PTARGET[PTARGET > 0.5])
  Invalid <- Amplified[
    p != "mean"
  ][
    order(as.numeric(p)),
    .(Monotone = !is.unsorted(AF)),
    by = c(Groups, "branch")
  ][Monotone == FALSE]
  if (nrow(Invalid)) {
    stop(name, " contains non-monotone AF quantiles")
  }
  Invalid <- Amplified[, .(
    Coherent = all(
      AF[p %in% Upper] >= AF[p == "mean"] - 1e-12
    )
  ), by = c(Groups, "branch")][Coherent == FALSE]
  if (nrow(Invalid)) {
    stop(name, " AF upper quantiles fall below the AF mean")
  }
  if (nrow(Design) != nrow(OQ) || nrow(Design) != nrow(Site) ||
      nrow(DT) != 3L * nrow(Design)) {
    stop(name, " lost rows from one or more UHS branches")
  }
  LineageKey <- c("modelID", "siteID", "Vs30", "TR", "Tn", "p")
  Joined <- merge(
    Design[, c(LineageKey, "Sa"), with = FALSE],
    Site[, c(LineageKey, "Sa"), with = FALSE],
    by = LineageKey,
    suffixes = c(".design", ".site"),
    sort = FALSE
  )
  if (nrow(Joined) != nrow(Design) ||
      Joined[, any(
        abs(Sa.design - Sa.site) > 1e-12 * pmax(1, abs(Sa.site))
      )]) {
    stop(name, " design-mixture does not preserve the ST20 rock Sa reference")
  }
  BypassKey <- c("modelID", "siteID", "Vs30", "TR", "Tn", "p")
  OQ760 <- OQ[
    .isReferenceVs30(Vs30, VREF),
    c(BypassKey, "SaF", "muLn", "sigmaLn"),
    with = FALSE
  ]
  data.table::setnames(
    OQ760,
    c("SaF", "muLn", "sigmaLn"),
    c("SaF.oq", "muLn.oq", "sigmaLn.oq")
  )
  Site760 <- Site[
    .isReferenceVs30(Vs30, VREF),
    c(BypassKey, "SaF", "AF", "muLn", "sigmaLn"),
    with = FALSE
  ]
  data.table::setnames(
    Site760,
    c("SaF", "AF", "muLn", "sigmaLn"),
    c("SaF.site", "AF.site", "muLn.site", "sigmaLn.site")
  )
  Design760 <- Design[
    .isReferenceVs30(Vs30, VREF),
    c(BypassKey, "SaF", "AF", "muLn", "sigmaLn"),
    with = FALSE
  ]
  data.table::setnames(
    Design760,
    c("SaF", "AF", "muLn", "sigmaLn"),
    c("SaF.design", "AF.design", "muLn.design", "sigmaLn.design")
  )
  if (nrow(OQ760)) {
    Bypass <- merge(
      OQ760,
      Site760,
      by = BypassKey,
      sort = FALSE
    )
    Bypass <- merge(
      Bypass,
      Design760,
      by = BypassKey,
      sort = FALSE
    )
    if (nrow(Bypass) != nrow(OQ760) ||
        Bypass[, any(
          SaF.site != SaF.oq |
            SaF.design != SaF.oq |
            AF.site != 1 |
            AF.design != 1 |
            muLn.site != muLn.oq |
            muLn.design != muLn.oq |
            sigmaLn.site != sigmaLn.oq |
            sigmaLn.design != sigmaLn.oq
        )]) {
      stop(name, " violates the exact Vs30=760 identity bypass")
    }
  }
  invisible(TRUE)
}
