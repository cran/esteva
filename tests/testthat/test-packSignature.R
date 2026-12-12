test_that("package signatures follow contents instead of file timestamps", {
  Root <- tempfile("signature-")
  dir.create(Root)
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Source <- file.path(Root, "source.xml")
  Job <- file.path(Root, "job.ini")
  writeLines("<source id='a'/>", Source)
  writeLines(c("[general]", "description = fixture", "random_seed = 23"), Job)
  Stamp <- file.info(Source)$mtime
  Signature <- .digestPackage(Root)
  Sys.setFileTime(Source, Stamp - 3600)
  expect_identical(.digestPackage(Root), Signature)

  writeLines("<source id='b'/>", Source)
  Sys.setFileTime(Source, Stamp)
  expect_false(identical(.digestPackage(Root), Signature))

  Signature <- .digestPackage(Root)
  writeLines(c("[general]", "description = fixture OQT_SIG=0123456789abcdef",
               "random_seed = 23"), Job)
  expect_identical(.digestPackage(Root), Signature)
  writeLines(c("[general]", "description = fixture", "random_seed = 24"), Job)
  expect_false(identical(.digestPackage(Root), Signature))
  Signature <- .digestPackage(Root)
  expect_true(file.rename(Source, file.path(Root, "renamed.xml")))
  expect_false(identical(.digestPackage(Root), Signature))
})

test_that("repacking the same classical inputs preserves OQT_SIG", {
  Root <- tempfile("pack-signature-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  dir.create(file.path(Root, "ssm/model"), recursive = TRUE)
  dir.create(file.path(Root, "gmm/SCC"), recursive = TRUE)
  dir.create(file.path(Root, "calcs/classical"), recursive = TRUE)
  writeLines('<nrml><sourceModel><pointSource id="1" tectonicRegion="SCC"/></sourceModel></nrml>',
             file.path(Root, "ssm/model/source.xml"))
  writeLines(paste0('<nrml><logicTree><logicTreeBranchSet uncertaintyType="sourceModel">',
    '<logicTreeBranch branchID="one"><uncertaintyModel>model/source.xml</uncertaintyModel>',
    '<uncertaintyWeight>1</uncertaintyWeight></logicTreeBranch>',
    '</logicTreeBranchSet></logicTree></nrml>'), file.path(Root, "ssm/ssmLT.xml"))
  writeLines(paste0('<nrml><logicTree><logicTreeBranchSet uncertaintyType="gmpeModel" ',
    'applyToTectonicRegionType="SCC"><logicTreeBranch branchID="one">',
    '<uncertaintyModel>BooreAtkinson2008</uncertaintyModel><uncertaintyWeight>1</uncertaintyWeight>',
    '</logicTreeBranch></logicTreeBranchSet></logicTree></nrml>'),
    file.path(Root, "gmm/SCC/gmmLT_SCC.xml"))
  Site <- jsonlite::fromJSON(system.file("templates/spec.site.json", package = "esteva"),
                            simplifyVector = FALSE)
  Site$siteID <- "S"
  Site$lon <- 0
  Site$lat <- 0
  Site$vs30 <- list(760)
  Calc <- jsonlite::fromJSON(system.file("templates/spec.classical.json", package = "esteva"),
                            simplifyVector = FALSE)
  Calc$modelID <- "M"
  Calc$ssmDir <- file.path(Root, "ssm")
  Calc$ssmFile <- "ssmLT.xml"
  Calc$gmmDir <- file.path(Root, "gmm")
  Calc$gmmFile <- "gmmLT.xml"
  Calc$TRT <- list(SCC = "SCC")
  writeLines(c("[calculation]", "investigation_time = 50", "[output]", "poes = 0.1"), file.path(Root, "ssm/IT_X.ini"))
  jsonlite::write_json(Site, file.path(Root, "S.json"), auto_unbox = TRUE)
  jsonlite::write_json(Calc, file.path(Root, "calcs/classical/M.json"), auto_unbox = TRUE)
  Jobs <- character()
  for (Run in c("first", "second")) {
    if (Run == "second") Sys.sleep(1.1)  # Cross the old signature's timestamp precision.
    RunDir <- file.path(Root, Run)
    suppressMessages(packOpenQuake(site = file.path(Root, "S.json"), calc = file.path(Root, "calcs/classical/M.json"),
                                   runDir = RunDir, root = Root))
    utils::unzip(file.path(RunDir, "classical/M/M.S.760.zip"), exdir = file.path(RunDir, "unpacked"))
    Jobs[[Run]] <- paste(readLines(file.path(RunDir, "unpacked/job.ini")), collapse = "\n")
  }
  expect_match(Jobs[["first"]], "OQT_SIG=[0-9a-f]{16}")
  expect_identical(Jobs[["second"]], Jobs[["first"]])
})
