library(data.table)

test_that("buildDEQTable accepts the reference inputs without modifying them", {
  Fixtures <- list(extdata = readRDS(system.file("extdata", "deq.rds", package = "esteva")),
                   M2V4D = designM2V4D()$uhs)
  for (Name in names(Fixtures)) {
    UHS <- Fixtures[[Name]]
    Before <- copy(UHS)
    DEQTable <- buildDEQTable(UHS = UHS)
    expect_true(all(is.finite(DEQTable$SaF.design) & DEQTable$SaF.design > 0))
    expect_identical(dropSelfRef(UHS), dropSelfRef(Before))
    expect_identical(key(DEQTable), NULL)
  }
})

test_that("each criterion keeps its two bound rows, its fractile and the mean of its endpoints", {
  DEQTable <- buildDEQTable(UHS = designM2V4D()$uhs)
  Criteria <- unique(DEQTable[, .(Standard, Class, Stage, TR.lower, TR.upper, MCE, p.required)])
  # The criteria as the tables of the three standards name them (chapter
  # "Design-criterion spectra for dams"): the return periods of each class and
  # stage, the MCE flag (GISTM in every cell, note 2 of its Table 3; ANCOLD in
  # the Extreme category at closure and in every category at post-closure; CDA
  # in its Very High and Extreme levels at operation and from High at closure)
  # and the statistic of each criterion.
  Expected <- rbindlist(list(
    data.table(Standard = "ANCOLD", Class = c("Low", "Significant", "High C", "High B", "High A", "Extreme"), Stage = "Operation",
               TR.lower = 500, TR.upper = c(500, 500, 1000, 1000, 1000, 1000), MCE = FALSE, p.required = "mean"),
    data.table(Standard = "ANCOLD", Class = c("Low", "Significant", "High C", "High B", "High A", "Extreme"), Stage = "Closure",
               TR.lower = c(1000, 1000, 2000, 5000, 10000, 10000), TR.upper = c(1000, 1000, 2000, 5000, 10000, 10000),
               MCE = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE), p.required = c("0.50", "0.50", "0.50", "0.50", "0.50", "0.84")),
    data.table(Standard = "ANCOLD", Class = c("Low", "Significant", "High C", "High B", "High A", "Extreme"), Stage = "Post-Closure",
               TR.lower = 10000, TR.upper = 10000, MCE = TRUE, p.required = "0.84"),
    data.table(Standard = "CDA", Class = c("Low", "Significant", "High", "Very High", "Extreme"), Stage = "Operation",
               TR.lower = c(100, 100, 2500, 2500, 10000), TR.upper = c(100, 1000, 2500, 10000, 10000),
               MCE = c(FALSE, FALSE, FALSE, TRUE, TRUE), p.required = "mean"),
    data.table(Standard = "CDA", Class = c("Low", "Significant", "High", "Very High", "Extreme"), Stage = "Closure",
               TR.lower = c(1000, 2500, 2500, 10000, 10000), TR.upper = c(1000, 2500, 10000, 10000, 10000),
               MCE = c(FALSE, FALSE, TRUE, TRUE, TRUE), p.required = "mean"),
    data.table(Standard = "GISTM", Class = c("Low", "Significant", "High", "Very High", "Extreme"), Stage = "Operation",
               TR.lower = c(200, 1000, 2500, 5000, 10000), TR.upper = c(200, 1000, 2500, 5000, 10000), MCE = TRUE, p.required = "mean"),
    data.table(Standard = "GISTM", Class = c("Low", "Significant", "High", "Very High", "Extreme"), Stage = "Post-Closure",
               TR.lower = 10000, TR.upper = 10000, MCE = TRUE, p.required = "mean")
  ), use.names = TRUE)
  expect_equal(setorder(copy(Criteria), Standard, Stage, Class), setorder(Expected, Standard, Stage, Class))
  expect_identical(DEQTable[, .N, by = .(siteID, Vs30, p, Standard, Class, Stage, Tn)][, unique(N)], 2L)
  Range <- DEQTable[TR.lower < TR.upper]
  expect_identical(Range[, all(sort(TR) == c(TR.lower[[1L]], TR.upper[[1L]])), by = .(Vs30, p, Standard, Class, Stage, Tn)][, all(V1)], TRUE)
  expect_equal(Range[, .(d = SaF.design[[1L]] - mean(SaF)), by = .(Vs30, p, Standard, Class, Stage, Tn)][, max(abs(d))], 0)
  expect_identical(sort(unique(DEQTable$p.required)), c("0.50", "0.84", "mean"))
})

test_that("the design-mixture rows accept the rock reference within VREFTOL", {
  # One reference predicate in the UHSTable validation (F3) and in the DEQ
  # checks: a design-mixture Vref within VREFTOL of VREF passes and travels to
  # the table; the reference products stopped in the UHSTable validation.
  UHS <- readRDS(system.file("extdata", "deq.rds", package = "esteva"))
  Expected <- buildDEQTable(UHS = UHS)
  Shifted <- copy(UHS)[branch == "design-mixture", Vref := Vref + 5e-13]
  DEQTable <- buildDEQTable(UHS = Shifted)
  expect_equal(DEQTable[, !"Vref"], Expected[, !"Vref"])
  expect_identical(unique(DEQTable$Vref), VREF + 5e-13)
  Shifted <- copy(UHS)[branch == "design-mixture", Vref := Vref + 1e-9]
  expect_error(buildDEQTable(UHS = Shifted), "invalid design-mixture lineage")
})

test_that("the design-mixture labels p are normalized once at entry (H5-A1)", {
  UHS <- readRDS(system.file("extdata", "deq.rds", package = "esteva"))
  Expected <- buildDEQTable(UHS = UHS)
  # The median written 0.5 at one period: the reference products dropped its rows.
  Written <- copy(UHS)[branch == "design-mixture" & p == "0.50" & Tn == 0, p := "0.5"]
  expect_equal(buildDEQTable(UHS = Written), Expected)
  # The mean written MEAN: the reference products stopped with a missing mean.
  Written <- copy(UHS)[branch == "design-mixture" & p == "mean", p := "MEAN"]
  expect_equal(buildDEQTable(UHS = Written), Expected)
})

test_that("buildDEQTable stops on missing quantiles, triads and return periods", {
  UHS <- readRDS(system.file("extdata", "deq.rds", package = "esteva"))
  expect_error(buildDEQTable(UHS = UHS[p != "0.05"]), "seven quantiles")
  expect_error(buildDEQTable(UHS = UHS[!(branch == "design-mixture" & TR == 200 & Tn == 0)]), "triad")
  expect_error(buildDEQTable(UHS = UHS[!(TR == 200 & Tn == 0)]), "missing required DEQ return-period coverage")
  expect_error(buildDEQTable(UHS = UHS[TR != 10000]), "missing required DEQ return period\\(s\\): 10000")
})
