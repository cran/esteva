# A project tree for the process layer, built from the portable SABP0
# fixture: the classical export of the fixture as the cell of each velocity
# in `classical` (the curves are the same; the velocity of the directory
# decides the leaves), the disaggregation exports when `disaggregation` is
# TRUE, and a contract with the return periods of helper-products.R.
writeProcessProject <- function(root, classical = c("760", "270"), disaggregation = TRUE,
                                TR.gmdp = c(100, 200, 500, 1000, 2000, 2500, 5000, 10000)) {
  for (Vs in classical) {
    DIR <- file.path(root, "output", "classical", "SABP0", "caldera", Vs)
    dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(SABP0.fixture, "classical", "hazard_curves.SABP0.caldera.760.zip"),
              file.path(DIR, paste0("hazard_curves.SABP0.caldera.", Vs, ".zip")))
  }
  if (disaggregation) {
    DIR <- file.path(root, "output", "disaggregation", "SABP0", "caldera")
    dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(SABP0.fixture, "disaggregation",
                        c("disagg_mag_dist.SABP0.caldera.zip", "hazard_curves.SABP0.caldera.zip")), DIR)
  }
  writeContract(root, TR.gmdp = TR.gmdp, uhsOQWeight = 0.5)
}

# Every file under a root with its SHA-256, to show that a run left a tree
# unchanged.
treeDigest <- function(root) {
  FILES <- sort(list.files(root, recursive = TRUE, all.files = TRUE, include.dirs = TRUE))
  setNames(vapply(file.path(root, FILES), function(x) if (dir.exists(x)) "dir" else digest::digest(file = x, algo = "sha256"),
                  ""), FILES)
}

# The probabilities of the disaggregation export of the SABP0 fixture, as a
# recipe would write them.
SABP0.POEs <- c("0.00005", "0.0001", "0.0002", "0.0004", "0.0005", "0.001", "0.002", "0.005", "0.01")

# The disaggregation export of the SABP0 fixture split by probability into
# the parts that extract publishes under `cell`: <cell>/<POE>/ with the rows
# of that probability, Mag_Dist members of their own calculation (ID and
# checksum) and a receipt whose description marks VS30s=760. Returns the
# part directories named by probability.
writeDisaggregationParts <- function(cell, POEs = SABP0.POEs) {
  Source <- file.path(SABP0.fixture, "disaggregation", "disagg_mag_dist.SABP0.caldera.zip")
  Parts <- character()
  for (i in seq_along(POEs)) {
    DIR <- file.path(cell, POEs[[i]])
    Stage <- tempfile("part-")
    dir.create(DIR, recursive = TRUE)
    dir.create(Stage)
    for (Member in utils::unzip(Source, list = TRUE)$Name) {
      Lines <- readLines(unz(Source, Member))
      Rows <- Lines[-(1:2)]
      Keep <- vapply(strsplit(Rows, ",", fixed = TRUE), `[[`, "", 3L) == sprintf("%.5E", as.numeric(POEs[[i]]))
      writeLines(c(sub("checksum=[0-9]+", paste0("checksum=", i), Lines[[1L]]), Lines[[2L]], Rows[Keep]),
                 file.path(Stage, sub("_1687[.]csv$", paste0("_", 2000L + i, ".csv"), Member)))
    }
    utils::zip(file.path(normalizePath(DIR), paste0("disagg_mag_dist.SABP0.caldera.", POEs[[i]], ".zip")),
               list.files(Stage, full.names = TRUE), flags = "-jq")
    unlink(Stage, recursive = TRUE)
    jsonlite::write_json(list(producer = list(key = paste0("disaggregation/SABP0/caldera/", POEs[[i]]), identity = list(
      calc_id = 2000L + i, description = "SABP0 VS30s=760 OQT_MODE=DISAGG OQT_SIG=0123456789abcdef."))),
      file.path(DIR, ".oqt-remote.json"), auto_unbox = TRUE)
    Parts[[POEs[[i]]]] <- DIR
  }
  Parts
}

# The disaggregation recipe of the parts, <root>/calcs/disaggregation/SABP0.json,
# with the IT_*.ini of its source model declaring IT and the probabilities POEs.
writeDisaggregationRecipe <- function(root, POEs = SABP0.POEs, IT = "1.0") {
  dir.create(file.path(root, "ssm"), recursive = TRUE, showWarnings = FALSE)
  writeLines(c("[calculation]", paste("investigation_time =", IT), "[disaggregation]",
               paste("poes_disagg =", paste(POEs, collapse = " "))), file.path(root, "ssm", "IT_SABP0.ini"))
  dir.create(file.path(root, "calcs", "disaggregation"), recursive = TRUE, showWarnings = FALSE)
  Calc <- jsonlite::read_json(file.path(PACK.fixture, "specs", "calcs", "disaggregation", "M.json"))
  Calc$modelID <- "SABP0"
  jsonlite::write_json(Calc, file.path(root, "calcs", "disaggregation", "SABP0.json"), auto_unbox = TRUE, digits = I(17),
                       pretty = TRUE)
}
