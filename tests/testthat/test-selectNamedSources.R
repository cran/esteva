# A source-model tree whose one sourceModel branch names `models`; each model
# file carries the ids given for it.
writeNamedTree <- function(root, models) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  writeLines(c(
    '<?xml version="1.0" encoding="utf-8"?>',
    '<nrml xmlns="http://openquake.org/xmlns/nrml/0.5">',
    '  <logicTree logicTreeID="lt1"><logicTreeBranchSet uncertaintyType="sourceModel" branchSetID="bs1">',
    sprintf('    <logicTreeBranch branchID="b1"><uncertaintyModel>%s</uncertaintyModel><uncertaintyWeight>1</uncertaintyWeight></logicTreeBranch>',
            paste(names(models), collapse = " ")),
    '  </logicTreeBranchSet></logicTree>',
    '</nrml>'), file.path(root, "ssmLT.xml"))
  for (Model in names(models)) {
    writeLines(c('<?xml version="1.0" encoding="utf-8"?>', '<nrml xmlns="http://openquake.org/xmlns/nrml/0.5">',
                 sprintf('  <pointSource id="%s" name="%s"/>', models[[Model]], models[[Model]]), '</nrml>'),
               file.path(root, Model))
  }
  file.path(root, "ssmLT.xml")
}

test_that("selectNamedSources names the contributing sources of a small model file", {
  Root <- tempfile("classify-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Sources <- sprintf("SRC%02d", seq_len(60L))
  # The case of test-saep of the reference products: ten of sixty contributing sources.
  Tree <- writeNamedTree(Root, list(sources.xml = Sources[1:10]))
  expect_message(OUT <- selectNamedSources(Tree, Sources),
                 "Named source model: sources.xml \\(10 contributing sources\\)")
  expect_identical(OUT, Sources[1:10])
  expect_error(selectNamedSources(file.path(Root, "absent.xml"), Sources), "Source model tree not found")
})

test_that("selectNamedSources collapses a file with more than fifty contributing sources", {
  Root <- tempfile("classify-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Sources <- sprintf("SRC%02d", seq_len(60L))
  Tree <- writeNamedTree(Root, list(grid.xml = Sources[1:51], faults.xml = c("F1", "F2")))
  expect_message(OUT <- selectNamedSources(Tree, c(Sources, "F1")),
                 "Bulk source model: grid.xml \\(51 contributing sources -> collapse\\)")
  expect_identical(OUT, "F1")
  expect_identical(suppressMessages(selectNamedSources(Tree, Sources)), character())
})

test_that("selectNamedSources reads every file of a packaged uncertaintyModel", {
  skip_on_os("windows")
  Root <- tempfile("classify-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Tree <- writeNamedTree(file.path(Root, "tree"),
                         list(faults.xml = c("F1", "F2"), zones.xml = c("Z1", "Z2", "Z3")))
  Package <- file.path(Root, "M.S.760.zip")
  Previous <- setwd(dirname(Tree))
  on.exit(setwd(Previous), add = TRUE, after = FALSE)
  utils::zip(Package, c("ssmLT.xml", "faults.xml", "zones.xml"), flags = "-q")
  # The caller extracts the package copy; the reference products classified that copy
  # without splitting the uncertaintyModel and returned NULL (BUG-AUDIT-07).
  Copy <- file.path(Root, "copy")
  utils::unzip(Package, exdir = Copy)
  Sources <- c("F1", "F2", "Z1", "Z2", "Z3", sprintf("G%02d", 1:60))
  expect_message(OUT <- selectNamedSources(file.path(Copy, "ssmLT.xml"), Sources),
                 "Named source model: zones.xml \\(3 contributing sources\\)")
  expect_identical(OUT, c("F1", "F2", "Z1", "Z2", "Z3"))
})

test_that("the saep classifier keeps its NULL contract and reads a packaged split model", {
  skip_on_os("windows")
  Root <- tempfile("classify-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Tree <- writeNamedTree(file.path(Root, "tree"),
                         list(faults.xml = c("F1", "F2"), zones.xml = c("Z1", "Z2", "Z3")))
  Sources <- c("F1", "F2", "Z1", "Z2", "Z3", sprintf("G%02d", 1:60))
  # The tree the calc spec points at, absent or without a qualifying file,
  # and no run package to fall back on: the warning names the package.
  Run <- file.path(Root, "run")
  expect_warning(expect_null(esteva:::.resolveNamedSources(Run, "classical", "M", "S", "760", Sources,
                                                           ssmDir = file.path(Root, "absent"), ssmFile = "ssmLT.xml")),
                 paste0("No named sources for M/S/760: the run package ", Run, "/classical/M/M.S.760.zip does not exist"),
                 fixed = TRUE)
  expect_warning(expect_null(suppressMessages(esteva:::.resolveNamedSources(
    Run, "classical", "M", "S", "760", "G01", ssmDir = dirname(Tree), ssmFile = "ssmLT.xml"))), "does not exist")
  # The run package of the cell under the run directory of the contract;
  # the reference products returned NULL here (characterizeBug07-baseline.log).
  Package <- file.path(Run, "classical", "M", "M.S.760.zip")
  dir.create(dirname(Package), recursive = TRUE)
  Previous <- setwd(dirname(Tree))
  on.exit(setwd(Previous), add = TRUE, after = FALSE)
  utils::zip(Package, c("ssmLT.xml", "faults.xml", "zones.xml"), flags = "-q")
  expect_identical(suppressMessages(esteva:::.resolveNamedSources(
    Run, "classical", "M", "S", "760", Sources)),
    c("F1", "F2", "Z1", "Z2", "Z3"))
  expect_warning(expect_null(suppressMessages(esteva:::.resolveNamedSources(Run, "classical", "M", "S", "760", "G01"))),
                 "no model file of the tree in .*M[.]S[.]760[.]zip holds between 1 and 50 contributing sources")
})
