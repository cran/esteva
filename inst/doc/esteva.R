## ----setup, include=FALSE-----------------------------------------------------
library(esteva)
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## ----mixture------------------------------------------------------------------
Gmm <- data.frame(Tn = c(0, 1), k = "0:Example",
                  muLn = log(c(.3, .1)), sigmaLn = .5, w = 1)
Rock <- summarizeMixtureSpectrum(Gmm, nodes = FALSE)
head(Rock$report)
summarizeGMMSpectra(Gmm)

## ----composition--------------------------------------------------------------
if (requireNamespace("newmark", quietly = TRUE)) {
  Fixture <- readRDS(system.file("extdata", "products.rds", package = "esteva"))
  Product <- buildUHSTable(Fixture$uhs$rock, Fixture$uhs$direct270,
                           modelID = "M", siteID = "S", VS30 = 270, OQWeight = .35)
  print(head(Product$UHSTable))
  print(head(buildASCETable(UHS = Fixture$mcer$uhs, MCE = Fixture$mcer$mce,
                            scenario = Fixture$mcer$scenario)))
}

## ----deq----------------------------------------------------------------------
UHS <- readRDS(system.file("extdata", "deq.rds", package = "esteva"))
head(buildDEQTable(UHS))

## ----sources------------------------------------------------------------------
Rates <- data.frame(source_id = c("A:1", "A:2"), imt = "PGA",
                    iml = .1, afoe = c(.01, .02))
buildAEPSTable(Rates, IT = 50, modelID = "M", siteID = "S",
               VS30 = 760, lon = -70, lat = -30)

