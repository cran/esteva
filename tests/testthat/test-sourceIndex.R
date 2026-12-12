library(data.table)

# Runs `code` with ESTEVA_PYTHON set to `python`, then restores it.
withPython <- function(python, code) {
  Old <- Sys.getenv("ESTEVA_PYTHON", unset = NA)
  on.exit(if (is.na(Old)) Sys.unsetenv("ESTEVA_PYTHON") else Sys.setenv(ESTEVA_PYTHON = Old), add = TRUE)
  Sys.setenv(ESTEVA_PYTHON = python)
  force(code)
}

test_that("buildSSMTable reproduces the stored AR-M2V4D leaf from its source index", {
  # index.rds: the sources and distances that ssm_index.py of the reference products wrote
  # for specs/calcs/classical/M2V4D.json and site CFD of the frozen AR-M2V4D
  # copy; SSMTable.rds: data/hazard/tables/ssm/M2V4D/CFD/SSMTable.Rds of that
  # copy without its oqt attribute.
  Index <- readRDS(test_path("fixtures", "ssm-M2V4D", "index.rds"))
  Expected <- readRDS(test_path("fixtures", "ssm-M2V4D", "SSMTable.rds"))
  Leaf <- buildSSMTable(Index$sources, Index$distances, modelID = "M2V4D", siteID = "CFD")
  # Trace lengths are formatted from numeric source values in this R session.
  expect_equal(Leaf[, !"traceLength"], Expected[, !"traceLength"])
  Sources <- copy(Index$sources)
  Sources[, providerID := .extractProviderID(sourceID)]
  Lengths <- Sources[, .(traceLength = .collapseValues(traceLength)), by = providerID]
  expect_identical(Leaf$traceLength, Lengths[Leaf, on = "providerID", traceLength])
  expect_identical(nrow(Leaf), 195L)
  expect_equal(Leaf[providerID == "COC2", .(aValue, bValue, maxMag, hostKind, Rjb, Rrup)],
               data.table(aValue = "2.9396", bValue = "1.0189", maxMag = "8",
                          hostKind = "zone", Rjb = 0, Rrup = 0))
  expect_identical(Leaf[, .N, keyby = nModelBranches],
                   data.table(nModelBranches = 1:3, N = c(188L, 4L, 3L), key = "nModelBranches"))
})

test_that("buildSSMTable reduces source occurrences to their provider", {
  # Values of the reference products on the same inputs.
  Sources <- data.frame(sourceID = "A:1", sourceName = "A", maxMag = 6)
  Distances <- data.frame(sourceID = "A:1", siteID = "S", hostKind = "zone",
                          Rjb = 0, Rrup = 10, distMethod = "example")
  Leaf <- buildSSMTable(Sources, Distances, modelID = "M", siteID = "S")
  expect_identical(names(Leaf), esteva:::COLS.SSM)
  expect_equal(Leaf[, .(ID, siteID, providerID, sourceName, maxMag, hostKind, Rjb, Rrup,
                        distMethod, nModelBranches, branchVaries)],
               data.table(ID = "M", siteID = "S", providerID = "A", sourceName = "A",
                          maxMag = "6", hostKind = "zone", Rjb = 0, Rrup = 10,
                          distMethod = "example", nModelBranches = 1L, branchVaries = 0L))
  expect_true(all(is.na(unlist(Leaf[, .(sourceType, aValue, file)]))))

  Sources <- data.frame(sourceID = c("A:1", "A:2", "B"), sourceName = c("A", "A", "B"),
                        maxMag = c(6, 7, 5))
  Distances <- data.frame(sourceID = c("A:1", "A:2", "B", "B"), siteID = c("S", "S", "S", "T"),
                          hostKind = c("", "under", "", ""), Rjb = c(12, 3, NA, 1),
                          Rrup = c(15, 4, NA, 2), distMethod = c("x", "y", "FAILED x", "z"))
  Leaf <- buildSSMTable(Sources, Distances, modelID = "M", siteID = "S")
  expect_equal(Leaf[, .(providerID, sourceName, maxMag, hostKind, Rjb, Rrup, distMethod,
                        nModelBranches, branchVaries)],
               data.table(providerID = c("A", "B"), sourceName = c("A", "B"),
                          maxMag = c("6|7", "5"), hostKind = c("under", NA),
                          Rjb = c(3, NA), Rrup = c(4, NA), distMethod = c("x|y", "FAILED x"),
                          nModelBranches = 2:1, branchVaries = 1:0))
  expect_error(buildSSMTable(Sources, Distances, modelID = "M", siteID = "U"),
               "No distances for site U")
})

test_that("indexSourceModel checks its inputs before running Python", {
  Root <- tempfile("index-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeLines("<nrml/>", file.path(Root, "ssmLT.xml"))
  Sites <- data.frame(siteID = "S", lon = 0.5, lat = 0)
  expect_error(indexSourceModel(file.path(Root, "absent.xml"), Sites), "Source model tree not found")
  expect_error(indexSourceModel(file.path(Root, "ssmLT.xml"), Sites[c("siteID", "lon")]),
               "sites needs columns siteID, lon and lat")
  skip_on_os("windows")
  # system2() warns when /bin/false exits with an error status.
  expect_error(withPython("/bin/false", suppressWarnings(indexSourceModel(file.path(Root, "ssmLT.xml"), Sites))),
               "hazardlib is unavailable in /bin/false")
  # The resolution leaves the interpreter variable as it found it.
  expect_identical(withPython("/bin/false", {
    try(suppressWarnings(indexSourceModel(file.path(Root, "ssmLT.xml"), Sites)), silent = TRUE)
    Sys.getenv("ESTEVA_PYTHON")
  }), "/bin/false")
})

test_that("indexSourceModel keeps the uncertainty assignment of the reference products", {
  skip_on_cran()
  skip_if(!hasHazardlib(), "no interpreter with OpenQuake hazardlib")
  Root <- writeUncertaintyTree(tempfile("tree-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Sites <- data.frame(siteID = "S", lon = 0.5, lat = 0)
  Snapshot <- data.table::copy(Sites)
  Index <- suppressMessages(indexSourceModel(file.path(Root, "ssmLT.xml"), Sites))
  expect_identical(Sites, Snapshot)
  expect_identical(names(Index), c("sources", "distances"))
  # The characterization of the reference products (characterizeBug10-baseline.log): source
  # A, with an a/b set of its own, receives only that set; B receives the set
  # without applyToSources. Empty fields read as "". BUG-AUDIT-10 waits for the
  # owner's answer.
  expect_identical(Index$sources[order(sourceID), .(sourceID, mmaxLTType, mmaxLTValues,
                                                    mmaxLTWeights, abLTType, abLTValues, abLTWeights)],
                   data.table(sourceID = c("A", "B"),
                              mmaxLTType = c("", "maxMagGRRelative"), mmaxLTValues = c("", "-0.2|0.2"),
                              mmaxLTWeights = c("", "0.5|0.5"), abLTType = c("abGRAbsolute", ""),
                              abLTValues = c("3.1|1.0|2.9|0.9", ""), abLTWeights = c("0.6|0.4", "")))
  expect_identical(Index$distances$siteID, c("S", "S"))
  expect_identical(names(Index$distances), c("sourceID", "siteID", "hostKind", "Rjb", "Rrup",
                                             "distMethod", "meshSpacing", "nodeSpacing"))
})

test_that("indexSourceModel stops when a source file cannot be read", {
  skip_on_cran()
  skip_if(!hasHazardlib(), "no interpreter with OpenQuake hazardlib")
  Root <- writeUncertaintyTree(tempfile("tree-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  writeLines(c('<?xml version="1.0"?>',
               '<nrml xmlns="http://openquake.org/xmlns/nrml/0.5"><sourceModel name="x"><broken/></sourceModel></nrml>'),
             file.path(Root, "broken.xml"))
  writeLines(c(
    '<?xml version="1.0" encoding="utf-8"?>',
    '<nrml xmlns="http://openquake.org/xmlns/nrml/0.5">',
    '  <logicTree logicTreeID="lt1"><logicTreeBranchSet uncertaintyType="sourceModel" branchSetID="bs1">',
    '    <logicTreeBranch branchID="b1"><uncertaintyModel>sources.xml</uncertaintyModel><uncertaintyWeight>0.5</uncertaintyWeight></logicTreeBranch>',
    '    <logicTreeBranch branchID="b2"><uncertaintyModel>broken.xml</uncertaintyModel><uncertaintyWeight>0.5</uncertaintyWeight></logicTreeBranch>',
    '  </logicTreeBranchSet></logicTree>', '</nrml>'), file.path(Root, "ssmLT.xml"))
  # The reference products printed PARSE-FAIL, skipped the file and published the index
  # (characterizeBug09-baseline-broken.log; BUG-AUDIT-09).
  expect_error(indexSourceModel(file.path(Root, "ssmLT.xml"), data.frame(siteID = "S", lon = 0.5, lat = 0)),
               "ssm_index.py failed for .*:\n(.|\n)*broken[.]xml could not be parsed")
})
