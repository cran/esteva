library(data.table)

test_that("summarizeMixtureSpectrum inverts the mixture distribution and keeps its analytic mean", {
  One <- data.table(Tn = c(0, 1), k = "A", muLn = log(c(0.3, 0.1)), sigmaLn = c(0.5, 0.7), w = 1)
  Before <- copy(One)
  OUT <- summarizeMixtureSpectrum(One)
  expect_identical(One, Before)
  expect_identical(names(OUT), c("report", "nodes"))
  expect_identical(names(OUT$report), c("Tn", "p", "Sa", "muLn", "sigmaLn"))
  expect_identical(OUT$report$p, rep(PLABELS, 2L))
  # One lognormal component: the mean is exp(mu + sigma^2 / 2) and the
  # quantile exp(mu + sigma z_p), the latter by root search to 1e-12 in log Sa.
  expect_equal(OUT$report[p == "mean", Sa], exp(One$muLn + One$sigmaLn^2 / 2))
  expect_equal(OUT$report[p == "0.84", Sa], exp(One$muLn + One$sigmaLn * qnorm(0.84)), tolerance = 1e-10)
  expect_equal(OUT$report[, unique(.SD), .SDcols = c("Tn", "muLn", "sigmaLn")], One[, .(Tn, muLn, sigmaLn)])
  # Gauss-Legendre nodes of order GLORDER on (0, 1) at every period.
  expect_identical(names(OUT$nodes), c("Tn", "u", "w", "Sa"))
  expect_identical(OUT$nodes[, .N, by = Tn]$N, c(GLORDER, GLORDER))
  expect_equal(OUT$nodes[, sum(w), by = Tn]$V1, c(1, 1), tolerance = 1e-12)
  expect_false("nodes" %in% names(summarizeMixtureSpectrum(One, nodes = FALSE)))
  expect_error(summarizeMixtureSpectrum(One[, w := 0.5]), "weights must sum to one")
})

test_that("summarizeMixtureSpectrum takes its quantiles and mean from newmark::summarizeMixture (AB18)", {
  Gmm <- makeRockMixture()
  OUT <- summarizeMixtureSpectrum(Gmm, nodes = FALSE)$report
  Newmark <- newmark::summarizeMixture(Gmm, levels = PTARGET)
  expect_equal(OUT$Sa, Newmark$Sa)
  expect_equal(summarizeMixtureSpectrum(Gmm[.N:1L]), summarizeMixtureSpectrum(Gmm))
})

test_that("summarizeSiteMixture refines the site mixture with newmark", {
  Gmm <- makeRockMixture()
  Before <- copy(Gmm)
  Site <- summarizeSiteMixture(Gmm, VS30 = 270, Vref = 760)
  expect_identical(Gmm, Before)
  expect_identical(names(Site), c("report", "mixture", "order", "change", "nodes"))
  expect_identical(names(Site$report), c("Tn", "p", "Sa", "SaF", "AF", "muLn", "sigmaLn"))
  Refined <- newmark::refineSiteMixture(Gmm, VS30 = 270, Vref = 760, model = "ST20", levels = PTARGET,
                                        orders = SITEORDERS, tolerance = SITETOL)
  expect_equal(Site$mixture, Refined$mixture)
  expect_identical(Site$order, Refined$order)
  expect_equal(Site$change, Refined$change)
})

test_that("summarizeSiteMixture returns the reference itself at Vs30 = Vref", {
  Gmm <- makeRockMixture()
  Site <- summarizeSiteMixture(Gmm, VS30 = 760, Vref = 760)
  Rock <- summarizeMixtureSpectrum(Gmm)
  expect_identical(Site$report, Rock$report[, .(Tn, p, Sa, SaF = Sa, AF = 1, muLn, sigmaLn)])
  expect_identical(Site$mixture, .checkMixture(Gmm))
  expect_identical(Site$order, NA_integer_)
  expect_identical(Site$change, c(all = NA_real_, mean = NA_real_))
  expect_identical(Site$nodes, Rock$nodes[, .(Tn, u, w, SaF = Sa)])
  # Registered difference D5: the reference predicate has one tolerance, VREFTOL.
  expect_identical(summarizeSiteMixture(Gmm, VS30 = 760 + 1e-13, Vref = 760)$report, Site$report)
  expect_error(summarizeSiteMixture(Gmm, VS30 = -1, Vref = 760), "VS30")
})

test_that("combineMixtures weights the direct branch by OQWeight and the site branch by its complement", {
  Gmm <- makeRockMixture()
  Site <- summarizeSiteMixture(Gmm, VS30 = 270, Vref = 760, nodes = FALSE)$mixture
  Before <- copy(list(Gmm, Site))
  OUT <- combineMixtures(Gmm, Site, OQWeight = 0.35)
  expect_identical(list(Gmm, Site), Before)
  expect_identical(names(OUT), c("Tn", "k", "muLn", "sigmaLn", "w"))
  expect_true(all(startsWith(OUT$k, "oq:") | startsWith(OUT$k, "site:")))
  expect_equal(OUT[startsWith(k, "oq:"), sum(w), by = Tn]$V1, c(0.35, 0.35), tolerance = 1e-15)
  # The mixture of the two branches: its mean is the weighted mean of
  # the branch means (reports/sha, site.uncertainty, eq-site-branch-mean).
  Mean <- function(x) summarizeMixtureSpectrum(x, nodes = FALSE)$report[p == "mean", Sa]
  expect_equal(Mean(OUT), 0.35 * Mean(Gmm) + 0.65 * Mean(Site), tolerance = 1e-14)
  expect_equal(combineMixtures(Gmm, Site, OQWeight = 1), .checkMixture(Gmm))
  expect_equal(combineMixtures(Gmm, Site, OQWeight = 0), .checkMixture(Site))
  expect_error(combineMixtures(Gmm, Site, OQWeight = 1.2), "OQWeight must be one finite value between 0 and 1")
  expect_error(combineMixtures(Gmm, Site[Tn == 0], OQWeight = 0.5), "different periods")
})
