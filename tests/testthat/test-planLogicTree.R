# Logic-tree accounting; cited values are countLT and .applyLtOverrides of
# the reference products on the same trees.
# Counts are doubles (a product of branch counts can exceed the integer
# range). sampleCount and maxPaths keep the storage of the reference products, which
# job.ini writes as R prints it: an integer 0 or recipe value, a double from
# min(NSAMPLES, pathCount) or max(MAXPATHS, pathCount); maxPaths is NA
# without a bound.

assembledTree <- function(root) {
  copyPackFixture(root)
  FILE <- file.path(root, "check", "gmmLT.xml")
  esteva:::.writeGMMTree(c(ASC = "ASC", SCC = "SCC"), file.path(root, "gmm"), FILE)
  FILE
}

test_that("the assembled GMM tree is byte-identical to the one of the reference products", {
  Root <- tempfile("lt-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  expect_identical(digest::digest(assembledTree(Root), algo = "sha256", file = TRUE),
                   "38a7114717eefa74f98ffb095ae2440ea2e84fa695e2e616b690509eea74ff8a")
})

test_that("planLogicTree enumerates small trees and samples large ones", {
  Root <- tempfile("lt-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  GMM <- assembledTree(Root)
  Plan <- planLogicTree(file.path(Root, "ssm", "ssmLT.xml"), GMM, TRT = c("ASC", "SCC"))
  expect_identical(Plan[c("sourcePathCount", "GMMPathCount", "pathCount", "TRT", "sampleCount", "maxPaths")],
                   list(sourcePathCount = 2, GMMPathCount = 2, pathCount = 4, TRT = c("ASC", "SCC"),
                        sampleCount = 0L, maxPaths = 30000))
  expect_identical(vapply(Plan$included, `[[`, "", "applyToTRT"), c("ASC", "SCC"))
  expect_identical(vapply(Plan$included, `[[`, 0L, "n"), c(1L, 2L))
  expect_identical(planLogicTree(file.path(Root, "ssm", "ssmLT.xml"), GMM, TRT = "SCC")[c("sourcePathCount", "GMMPathCount", "pathCount")],
                   list(sourcePathCount = 2, GMMPathCount = 2, pathCount = 4))

  Big <- file.path(Root, "check", "big.xml")
  Sets <- vapply(1:3, function(i) paste0('<logicTreeBranchSet branchSetID="s', i, '" uncertaintyType="sourceModel">',
    paste0('<logicTreeBranch branchID="b', i, "_", 1:32, '"><uncertaintyModel>model/source.xml</uncertaintyModel>',
           '<uncertaintyWeight>0.03125</uncertaintyWeight></logicTreeBranch>', collapse = ""),
    "</logicTreeBranchSet>"), "")
  writeLines(paste0('<nrml xmlns="http://openquake.org/xmlns/nrml/0.4"><logicTree logicTreeID="big">',
                    paste(Sets, collapse = ""), "</logicTree></nrml>"), Big)
  Plan <- planLogicTree(Big, GMM, TRT = c("ASC", "SCC"))
  expect_identical(Plan[c("sourcePathCount", "GMMPathCount", "pathCount", "sampleCount", "maxPaths")],
                   list(sourcePathCount = 32768, GMMPathCount = 2, pathCount = 65536, sampleCount = 25000,
                        maxPaths = NA_real_))
})

test_that("job.logic_tree fixes the sample count or the path bound", {
  Root <- tempfile("lt-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  GMM <- assembledTree(Root)
  SSM <- file.path(Root, "ssm", "ssmLT.xml")
  pick <- function(x) x[c("sampleCount", "maxPaths")]
  expect_identical(pick(planLogicTree(SSM, GMM, "SCC", list(number_of_logic_tree_samples = 3L))),
                   list(sampleCount = 3L, maxPaths = NA_real_))
  expect_identical(pick(planLogicTree(SSM, GMM, "SCC", list(number_of_logic_tree_samples = 0L))),
                   list(sampleCount = 0L, maxPaths = 30000))
  expect_identical(pick(planLogicTree(SSM, GMM, "SCC", list(max_potential_paths = 10L))),
                   list(sampleCount = 0L, maxPaths = 10L))
  expect_error(planLogicTree(SSM, GMM, "SCC", list(number_of_logic_tree_samples = 5L)),
               "number_of_logic_tree_samples \\(5\\) exceeds potential paths \\(4\\)")
  expect_error(planLogicTree(SSM, GMM, "SCC", list(max_potential_paths = 3L)),
               "max_potential_paths must be >= potential paths \\(4\\)")
  expect_error(planLogicTree(SSM, GMM, "SCC", list(bogus = 1L)), "unsupported job[.]logic_tree keys: bogus")
  Empty <- file.path(Root, "check", "empty.xml")
  writeLines('<nrml xmlns="http://openquake.org/xmlns/nrml/0.4"><logicTree logicTreeID="e"/></nrml>', Empty)
  expect_error(planLogicTree(Empty, GMM, "SCC"), "No logicTreeBranchSet in SMLT")
})
