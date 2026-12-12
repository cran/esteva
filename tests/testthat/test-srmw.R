library(data.table)

srmwRun <- function(root, ...) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  Contract <- writeContract(root, dirs = c(output = file.path(root, "output"),
                                           uhs = file.path(root, "uhs"),
                                           data = file.path(root, "data")))
  suppressMessages(processProject(Contract, root = root, steps = "srmw", ...))
}

# The error of a run of srmw that stops, and the messages it reported.
srmwFailure <- function(root) {
  Messages <- character()
  Contract <- writeContract(root, dirs = c(output = file.path(root, "output"),
                                           uhs = file.path(root, "uhs"),
                                           data = file.path(root, "data")))
  Error <- tryCatch(withCallingHandlers(processProject(Contract, root = root, steps = "srmw"), message = function(m) {
    Messages <<- c(Messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  }), error = identity)
  list(error = Error, messages = Messages)
}

test_that("srmw produces canonical leaves and rebuilds the global in full or by cell", {
  Root <- tempfile("srmw-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Output <- file.path(Root, "output")
  Archive <- writeSRMwArchive(Output, "M1", "S1", "760", "00123", SRMW.rows, includeMetadata = TRUE)

  expect_identical(unique(srmwRun(Root, dryRun = TRUE)$step), "srmw")
  expect_false(dir.exists(file.path(Root, "uhs")))

  expect_identical(unique(srmwRun(Root)$step), "srmw")
  Leaf <- file.path(Root, "uhs", "M1", "S1", "760", "SRMwTable.Rds")
  Cell <- readRDS(Leaf)
  expect_identical(names(Cell), COLS.SRMw)
  expect_identical(nrow(Cell), 4L)
  expect_identical(unique(Cell$calcID), "00123")
  expect_true("001" %in% Cell$sourceID)
  expect_equal(unique(Cell[imt == "PGA", Tn]), 0)
  expect_equal(unique(Cell[imt == "SA(1.0)", Tn]), 1)
  expect_equal(unique(Cell[imt == "PGA", targetIML]), 0.4)
  expect_equal(unique(Cell[imt == "SA(1.0)", targetIML]), 0.2)
  expect_true(all(Cell$targetIML.units == "g" & Cell$Rrup.units == "km" & Cell$afoe.units == "1/year"))
  expect_true(all(Cell$oq.meta == readLines(unz(Archive, "mean_disagg_by_src_00123.csv"), n = 1L, warn = FALSE)))
  Sorted <- copy(Cell)
  setorder(Sorted, ID, siteID, Vs30, imt, sourceID, Mw, Rrup, eps)
  expect_equal(as.data.frame(Cell), as.data.frame(Sorted))
  Global <- file.path(Root, "data", "SRMwTable.Rds")
  expect_equal(readRDS(Global), Cell)
  expect_length(list.files(Root, pattern = "SRMwTable[.]csv$", recursive = TRUE), 0L)

  Hash <- tools::md5sum(Leaf)
  srmwRun(Root)
  expect_identical(tools::md5sum(Leaf), Hash)

  writeSRMwArchive(Output, "M2", "S2", "1250", "7",
    c("SRC2,7.0,30,-0.5,PGA,0.05", "SRC2,7.0,30,0.5,SA(1.0),0.06"),
    targetIML = c(PGA = 0.5, `SA(1.0)` = 0.25))
  srmwRun(Root)
  Table <- readRDS(Global)
  expect_setequal(unique(Table$ID), c("M1", "M2"))
  Kept <- Table[ID == "M2"]

  # A selected cell replaces only its own rows of the existing global.
  writeSRMwArchive(Output, "M1", "S1", "760", "00124", sub(",0.0([1234])$", ",0.1\\1", SRMW.rows))
  expect_identical(unique(srmwRun(Root, modelID = "M1")$step), "srmw")
  Table <- readRDS(Global)
  expect_identical(Table[ID == "M2"], Kept)
  expect_identical(unique(Table[ID == "M1", calcID]), "00124")
  expect_true(all(Table[ID == "M1", afoe] >= 0.11))
  Hash <- tools::md5sum(Global)
  srmwRun(Root, modelID = "M1")
  expect_identical(tools::md5sum(Global), Hash)

  # The global assembles the leaves at the destinations of the cells: a cell
  # without its rebuilt leaf, a leaf whose identity is not its directory and
  # an invalid existing global stop it before any write.
  Destinations <- esteva:::.buildDestinations("srmw", 1:2, c("M1", "MISSING"), "S1", "760", "SRMwTable",
                                              file.path(Root, "uhs", c("M1", "MISSING"), "S1", "760"), Root)
  expect_error(esteva:::.assembleSRMwTable(Destinations, Global, partial = TRUE, built = list()),
               "Missing rebuilt SRMwTable")
  Bad <- copy(readRDS(Leaf))[, siteID := "OTHER"]
  expect_error(esteva:::.assembleSRMwTable(Destinations[1L], Global, partial = TRUE,
                                           built = setNames(list(Bad), Destinations$file[[1L]])),
               "identity disagrees with path")
  Invalid <- file.path(Root, "invalid.Rds")
  saveRDS(copy(Table)[, targetIML.units := "UNKNOWN"], Invalid)
  expect_error(esteva:::.assembleSRMwTable(Destinations[1L], Invalid, partial = TRUE, built = list()),
               "existing global")
  expect_identical(tools::md5sum(Global), Hash)
})

test_that("srmw rejects invalid exports cell by cell, publishes the others and skips the global", {
  Root <- tempfile("srmw-")
  on.exit(unlink(Root, recursive = TRUE), add = TRUE)
  Output <- file.path(Root, "output")
  expect_equal(nrow(srmwRun(Root)), 0L)
  dir.create(file.path(Output, "classical", "M8", "S8", "760"), recursive = TRUE)
  expect_equal(nrow(srmwRun(Root)), 0L)

  Cases <- list(
    ambiguous = function() writeSRMwArchive(Output, "M3", "S3", "760", "8", SRMW.rows, memberIDs = c("8", "9")),
    extraTarget = function() writeSRMwArchive(Output, "M4", "S4", "760", "10",
      c(SRMW.rows, "SRC3,6.8,20,0,SA(0.2),0.05")),
    vs30Mismatch = function() writeSRMwArchive(Output, "M5", "S5", "760", "11", SRMW.rows, vs30Meta = 759),
    siteQualified = function() writeSRMwArchive(Output, "M6", "S6", "760", "12", SRMW.rows,
      memberNames = "mean_disagg_by_src-S6_12.csv"),
    duplicateKey = function() writeSRMwArchive(Output, "M7", "S7", "760", "13", c(SRMW.rows, SRMW.rows[[1L]])),
    memberMissing = function() writeSRMwArchive(Output, "M9", "S9", "760", "14", SRMW.rows,
      memberIDs = character(), memberNames = character(), includeMetadata = TRUE),
    malformed = function() writeSRMwArchive(Output, "M10", "S10", "760", "15", SRMW.rows,
      header = "source_id,mag,dist,eps,imt,rate"),
    domain = function() writeSRMwArchive(Output, "M11", "S11", "760", "16",
      c("SRC_BAD,0,15,0.5,SA(1.0),0.03", "SRC_BAD,6.0,10,-1,PGA,0.01"))
  )
  for (Case in names(Cases)) {
    Cases[[Case]]()
    # The only cell fails and nothing is published: the reported failure
    # reaches the caller as the original error.
    Run <- srmwFailure(Root)
    expect_match(conditionMessage(Run$error), "^1 of 1 cell\\(s\\) failed; the global tables were not replaced$",
                 label = Case)
    expect_true(any(grepl("^srmw cell M[0-9]+/S[0-9]+/760 \\(", Run$messages)), label = Case)
    expect_false(file.exists(file.path(Root, "data", "SRMwTable.Rds")), label = Case)
    unlink(file.path(Output, "classical"), recursive = TRUE)
  }
  expect_length(list.files(file.path(Root, "uhs"), pattern = "SRMwTable[.]Rds$", recursive = TRUE), 0L)

  # With a valid cell beside an invalid one, the valid leaf is published, the
  # global is not, and the step is reported failed.
  writeSRMwArchive(Output, "M1", "S1", "760", "00123", SRMW.rows)
  Cases$ambiguous()
  Error <- tryCatch(srmwRun(Root), error = identity)
  expect_s3_class(Error, "estevaPartialPublication")
  expect_identical(Error$failed, "srmw")
  expect_false(Error$stopped)
  expect_true(file.exists(file.path(Root, "uhs", "M1", "S1", "760", "SRMwTable.Rds")))
  expect_false(file.exists(file.path(Root, "data", "SRMwTable.Rds")))
})
