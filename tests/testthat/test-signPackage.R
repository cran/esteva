# Package signature OQT_SIG.

writeSignedDir <- function(root) {
  dir.create(file.path(root, "model"), recursive = TRUE)
  # This signature fixture fixes bytes, so its LF must not become CRLF.
  writeBin(charToRaw("<source id='a'/>\n"), file.path(root, "model", "source.xml"))
  writeLines(c("[general]", "description = fixture", "random_seed = 23"), file.path(root, "job.ini"))
  root
}

test_that("signPackage gives the signature of the reference products for the same directory", {
  Root <- writeSignedDir(tempfile("sig-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  # The first 16 characters of the package digest that hashDir of the reference
  # products gave this directory.
  expect_identical(signPackage(Root), "4771c7bff7e13b8f")
})

test_that("the signature follows contents, never timestamps or the description", {
  Root <- writeSignedDir(tempfile("sig-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Source <- file.path(Root, "model", "source.xml")
  Job <- file.path(Root, "job.ini")
  Stamp <- file.info(Source)$mtime
  Signature <- signPackage(Root)
  Sys.setFileTime(Source, Stamp - 3600)
  expect_identical(signPackage(Root), Signature)
  writeLines(c("[general]", "description = fixture OQT_SIG=0123456789abcdef", "random_seed = 23"), Job)
  expect_identical(signPackage(Root), Signature)
  writeLines("<source id='b'/>", Source)
  expect_false(identical(signPackage(Root), Signature))
  Signature <- signPackage(Root)
  writeLines(c("[general]", "description = fixture", "random_seed = 24"), Job)
  expect_false(identical(signPackage(Root), Signature))
  Signature <- signPackage(Root)
  expect_true(file.rename(Source, file.path(Root, "model", "renamed.xml")))
  expect_false(identical(signPackage(Root), Signature))
})

test_that("a directory path with regular-expression metacharacters signs alike (BUG-AUDIT-02)", {
  Parent <- tempfile("sig-")
  on.exit(unlink(Parent, recursive = TRUE), add = TRUE)
  Plain <- writeSignedDir(file.path(Parent, "plain"))
  for (Name in c("with(parentheses)", "c++ build", "a[1].b", "dollar$sign")) {
    expect_identical(signPackage(writeSignedDir(file.path(Parent, Name))), signPackage(Plain), label = Name)
  }
})

test_that("an absent or empty directory has no signature", {
  Root <- tempfile("sig-")
  expect_error(signPackage(Root), "Package directory not found")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  expect_error(signPackage(Root), "Package directory is empty")
})
