# SRMw uses the existing portable model and bin controls. These are test
# inputs, not defaults for project recipes.
test_that("pack carries an explicit SRMw target only at its declared velocity", {
  Root <- copyPackFixture(tempfile("source-disagg-"))
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Calc <- file.path(Root, "specs", "calcs", "classical", "M.json")
  Bins <- jsonlite::read_json(file.path(Root, "specs", "calcs", "disaggregation", "M.json"))$job$disaggregation
  Bins <- Bins[c("mag_bin_width", "distance_bin_width", "coordinate_bin_width", "num_epsilon_bins")]
  editCalc(Calc, function(x) {
    x$sourceDisagg <- c(x$sourceDisagg, list(TR = 100, imts = c("PGA", "SA(0.20)")), Bins)
    x
  })
  Effects <- suppressMessages(packOpenQuake(site = file.path(Root, "specs", "sites", "S.json"), calc = Calc, root = Root))
  Paths <- file.path(Root, Effects$path)
  expect_false("sourceDisagg.json" %in% utils::unzip(Paths[[1L]], list = TRUE)$Name)
  expect_true("sourceDisagg.json" %in% utils::unzip(Paths[[2L]], list = TRUE)$Name)
  Connection <- unz(Paths[[2L]], "sourceDisagg.json", open = "rb")
  Bytes <- readBin(Connection, "raw", n = utils::unzip(Paths[[2L]], list = TRUE)$Length[
    utils::unzip(Paths[[2L]], list = TRUE)$Name == "sourceDisagg.json"])
  close(Connection)
  expect_false(as.raw(13L) %in% Bytes)
  expect_identical(tail(Bytes, 1L), as.raw(10L))
  Target <- jsonlite::fromJSON(paste(readLines(unz(Paths[[2L]], "sourceDisagg.json")), collapse = "\n"))
  expect_equal(as.numeric(Target$poe), -expm1(-50 / 100))
  expect_identical(Target$imts, c("PGA", "SA(0.20)"))
  expect_equal(Target$bins, Bins)
  expect_true("hazard_maps = true" %in% zipJob(Paths[[2L]]))
  expect_false(any(grepl("postproc_", zipJob(Paths[[1L]]))))
  expect_false(any(grepl("postproc_", zipJob(Paths[[2L]]))))
  # A declared cell without its export fails locally, while a later producer
  # still runs. This is the former srmw planning abort.
  dir.create(file.path(Root, "data"))
  saveRDS(readRDS(system.file("extdata", "deq.rds", package = "esteva")), file.path(Root, "data", "UHSTable.Rds"))
  Contract <- writeContract(Root)
  Failure <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = c("srmw", "deq"))), error = identity)
  expect_s3_class(Failure, "estevaPartialPublication")
  expect_identical(Failure$failed, "srmw")
  expect_false(Failure$stopped)
  expect_match(conditionMessage(Failure$parent$parent), "srmw cell M/S/760")
  expect_true(file.exists(file.path(Root, "data", "DEQTable.Rds")))
  Archive <- writeSRMwArchive(file.path(Root, "output"), "M", "S", "760", "123",
                               c("SRC,6.8,20,0,PGA,0.01", "SRC,6.8,20,0,SA(0.2),0.05"),
                               targetIML = c(PGA = 0.4, `SA(0.2)` = 0.8))
  Description <- grep("^description", zipJob(Paths[[2L]]), value = TRUE)
  Signature <- sub(".*OQT_SIG=([0-9a-f]{16}).*", "\\1", Description)
  Proof <- list(oqt_sig = Signature, producer = list(identity = list(calc_id = 122), sourceDisagg = list(calc_id = 123)),
                 files = setNames(list(digest::digest(Archive, algo = "sha256", file = TRUE)), basename(Archive)))
  Receipt <- file.path(dirname(Archive), ".oqt-remote.json")
  jsonlite::write_json(Proof, Receipt, auto_unbox = TRUE)
  expect_no_error(suppressMessages(processProject(Contract, root = Root, steps = "srmw")))
  Hash <- tools::md5sum(file.path(Root, "data", "SRMwTable.Rds"))
  Proof$oqt_sig <- "0000000000000000"
  jsonlite::write_json(Proof, Receipt, auto_unbox = TRUE)
  Failure <- tryCatch(suppressMessages(processProject(Contract, root = Root, steps = "srmw")), error = identity)
  expect_match(conditionMessage(Failure$parent), "current package generation")
  expect_identical(tools::md5sum(file.path(Root, "data", "SRMwTable.Rds")), Hash)
  editCalc(Calc, function(x) { x$sourceDisagg$poe <- 0.1; x })
  expect_error(readCalculationSpecification(Calc), "exactly one of sourceDisagg.TR and sourceDisagg.poe")
  editCalc(Calc, function(x) { x$sourceDisagg$TR <- NULL; x$sourceDisagg$mag_bin_width <- NULL; x })
  expect_error(readCalculationSpecification(Calc), "sourceDisagg.mag_bin_width")
  editCalc(Calc, function(x) {
    x$sourceDisagg <- list(enabled = TRUE, vs30 = 760)
    x$job$general$postproc_func <- "disagg_by_rel_sources.main"
    x
  })
  expect_error(readCalculationSpecification(Calc), "reuse fixed IMLs across sites")
})

test_that("SRMw reads the declared IMTs without a fixed PGA and SA(1.0) pair", {
  Root <- tempfile("source-disagg-reader-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Archive <- writeSRMwArchive(Root, "M", "S", "760", "123", "SRC,6.8,20,0,SA(0.2),0.05",
                               targetIML = c(`SA(0.2)` = 0.8))
  Table <- readSRMw(Archive, modelID = "M", siteID = "S", VS30 = 760)
  expect_identical(Table$imt, "SA(0.2)")
  expect_identical(Table$Tn, 0.2)
  expect_identical(Table$targetIML, 0.8)
})
