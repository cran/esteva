library(data.table)

test_that("the newmark functions that esteva calls are exports of the imported newmark", {
  # newmark is imported, so loading esteva loads it; no step checks it again.
  expect_true(all(c("classifySite", "refineSiteMixture", "summarizeMixture") %in% getNamespaceExports("newmark")))
})
