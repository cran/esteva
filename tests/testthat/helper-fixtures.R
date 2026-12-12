# Synthetic fixtures: process contracts, UHS mixtures and MCER inputs.

# Write a process contract for a fixture tree and return its path. Directory
# values land in the path object; absolute fixture paths are respected.
writeContract <- function(root, dirs = character(), TR.gmdp = NULL, uhsOQWeight = NULL) {
  Contract <- setNames(list(), character())  # an empty contract must serialize as {}
  if (length(dirs)) Contract[["path"]] <- as.list(dirs)
  if (!is.null(TR.gmdp)) Contract[["TR.gmdp"]] <- TR.gmdp
  if (!is.null(uhsOQWeight)) Contract[["uhsOQWeight"]] <- uhsOQWeight
  FILE <- file.path(root, "esteva.json")
  jsonlite::write_json(Contract, FILE, auto_unbox = TRUE, digits = I(17))
  FILE
}

makeUHSFixture <- function() {
  ColumnsDirect <- c("TR", "Tn", "p", "Sa", "SaF", "AF", "Vs30", "Vref", "ID", "siteID", "k", "muLn", "sigmaLn", "w")
  ColumnsRock <- c("ID", "siteID", "TR", "Tn", "Sa", "Vs30", "Vref", "SaF", "AF", "k", "muLn", "sigmaLn", "w", "fitErr")
  ReturnPeriods <- c(100, 1000)
  Periods <- c(0, 0.2, 1)
  SigmaByPeriod <- c(0.25, 0.55, 0.90)

  makeAnalytic <- function(vs30) {
    OUT <- CJ(TR = ReturnPeriods, Tn = Periods, sorted = FALSE)
    OUT[, `:=`(
      Sa = (0.35 + 0.20 * (Tn == 0.2) - 0.12 * (Tn == 1)) *
        (1 + TR / 2000) *
        if (vs30 == 760) 1 else 0.92,
      sigmaLn = SigmaByPeriod[match(Tn, Periods)],
      k = "oq",
      w = 1
    )]
    OUT[, muLn := log(Sa) - sigmaLn^2 / 2]
    OUT[, fitErr := 0.02]
    OUT[]
  }

  makeDirect <- function(vs30) {
    Analytic <- makeAnalytic(vs30 = vs30)
    OUT <- rbindlist(
      l = lapply(
        X = ReturnPeriods,
        FUN = function(returnPeriod) {
          Mixture <- Analytic[
            TR == returnPeriod,
            .(Tn, k, muLn, sigmaLn, w)
          ]
          Report <- esteva::summarizeMixtureSpectrum(
            mixture = Mixture,
            nodes = FALSE
          )$report
          Report[, `:=`(
            TR = returnPeriod,
            SaF = Sa,
            AF = NA_real_,
            Vs30 = vs30,
            Vref = vs30,
            ID = "M",
            siteID = "S",
            k = "oq",
            w = 1
          )]
          Report[, ..ColumnsDirect]
        }
      ),
      use.names = TRUE
    )
    OUT[]
  }

  Rock <- makeAnalytic(vs30 = 760)
  Rock[, `:=`(
    ID = "M",
    siteID = "S",
    Vs30 = 760,
    Vref = 760,
    SaF = Sa,
    AF = NA_real_
  )]
  Rock <- Rock[, ..ColumnsRock]
  list(rock = Rock, direct270 = makeDirect(270), direct760 = makeDirect(760), periods = ReturnPeriods)
}

makeMCERFixture <- function() {
  P.prob <- c("0.05", "0.10", "0.16", "0.50", "0.84", "0.90", "0.95", "mean")
  Periods <- c(0, 0.2, 1, 2, 5)
  ReturnPeriods <- c(100, 200, 500, 1000, 2000, 2500, 5000, 10000)
  ProbabilisticTargets <- rbindlist(list(
    data.table(ID = "M", Tn = Periods, SaP = c(1, 2, 1.5, 1, 0.5)),
    data.table(
      ID = "MLOW", Tn = Periods,
      SaP = c(0.1, 0.2, 0.2, 0.1, 0.05)
    )
  ))
  BaseSa <- (ReturnPeriods / min(ReturnPeriods))^0.25
  BaseRTGM <- solveRiskTargetedOrdinate(
    Sa = BaseSa,
    AEP = 1 / ReturnPeriods,
    TR = 2474.915822,
    collapseProbability = 0.10,
    beta = 0.60,
    targetProbability = 0.01,
    timeHorizon = 50
  )$RTGM
  MeanCurves <- ProbabilisticTargets[, {
    data.table(
      TR = ReturnPeriods,
      SaF.mean = BaseSa * SaP[[1L]] / BaseRTGM
    )
  }, by = .(modelID = ID, Tn)]
  MeanCurves[, `:=`(siteID = "S", Vs30 = 270)]

  ProbabilityFactors <- data.table(
    p = P.prob,
    factor = c(0.45, 0.55, 0.65, 0.85, 1.20, 1.35, 1.55, 1)
  )
  buildUHSBranch <- function(branch, multiplier, direct = FALSE) {
    OUT <- MeanCurves[, .(
      p = ProbabilityFactors$p,
      factor = ProbabilityFactors$factor
    ), by = .(modelID, Tn, TR, SaF.mean, siteID, Vs30)]
    OUT[, SaF := SaF.mean * multiplier * factor]
    if (direct) {
      OUT[, `:=`(Sa = SaF, AF = NA_real_, Vref = Vs30)]
    } else {
      OUT[, Sa := SaF.mean * factor / 1.3]
      # Constant AF family: the degenerate ratio-distribution statistic that
      # the retired row-wise quotient happened to collapse to here.
      OUT[, `:=`(AF = 1.3 * multiplier, Vref = 760)]
    }
    OUT[, `:=`(
      ID = if (branch == "design-mixture") {
        modelID
      } else {
        paste0(
          modelID,
          if (branch == "oq-direct") ".oq" else ".site"
        )
      },
      branch = branch,
      oqWeight = 0.5
    )]
    OUT[, .(
      TR, Tn, p, Sa, SaF, AF, Vs30, Vref, ID, siteID,
      modelID, branch, oqWeight
    )]
  }
  UHSTableFixture <- rbindlist(list(
    buildUHSBranch("design-mixture", 1),
    buildUHSBranch("oq-direct", 10, direct = TRUE),
    buildUHSBranch("st20", 20)
  ), use.names = TRUE)

  ScenarioEnvelope <- data.table(
    Tn = Periods,
    Sa84 = c(1.2, 1, 1.1, 1.2, 0.4)
  )
  ScenarioFactors <- data.table(ID = c("S1", "S2"), factor.scenario = c(1, 0.8))
  ScenarioBase <- CJ(
    Tn = Periods,
    ID = ScenarioFactors$ID,
    p = ProbabilityFactors$p,
    sorted = FALSE
  )
  ScenarioBase[
    ScenarioEnvelope,
    on = "Tn",
    Sa84 := i.Sa84
  ]
  ScenarioBase[
    ScenarioFactors,
    on = "ID",
    factor.scenario := i.factor.scenario
  ]
  ScenarioBase[
    ProbabilityFactors,
    on = "p",
    factor := i.factor
  ]
  ScenarioBase[, SaF := Sa84 * factor.scenario * factor / 1.2]
  ScenarioBase[, `:=`(
    Sa = SaF / 1.25,
    AF = 1.25,
    Vs30 = 270,
    Vref = 760,
    siteID = "S"
  )]
  ScenarioBase[p == "0.84", `:=`(
    SaF = Sa84 * factor.scenario,
    Sa = Sa84 * factor.scenario / 1.25
  )]
  ScenarioBase <- ScenarioBase[, .(
    Tn, p, Sa, SaF, AF, Vs30, Vref, ID, siteID
  )]
  ScenarioOQ <- copy(ScenarioBase)
  ScenarioOQ[, `:=`(
    ID = paste0(ID, ".oq"),
    SaF = 10 * SaF,
    Sa = 10 * SaF,
    AF = NA_real_,
    Vref = Vs30
  )]
  ScenarioSite <- copy(ScenarioBase)
  ScenarioSite[, `:=`(
    ID = paste0(ID, ".site"),
    SaF = 20 * SaF,
    AF = 25
  )]
  ScenarioMCE <- copy(ScenarioBase[ID == "S1"])
  ScenarioMCE[, ID := "MCE"]
  MCETableFixture <- rbindlist(
    list(ScenarioBase, ScenarioOQ, ScenarioSite, ScenarioMCE),
    use.names = TRUE
  )

  ScenarioTableFixture <- data.table(
    ID = c("S1", "S2"),
    siteID = "S",
    TRT = "SIF",
    Mw = c(7, 7.5),
    Repi = c(30, 50),
    Rrup.min = c(25, 40),
    Rrup.max = c(25, 40),
    zhyp.min = c(10, 12),
    zhyp.max = c(10, 12),
    dip.min = c(20, 30),
    dip.max = c(20, 30),
    variants.n = 1L,
    models.n = 1L
  )

  list(uhs = UHSTableFixture, mce = MCETableFixture, scenario = ScenarioTableFixture)
}
