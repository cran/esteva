# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Read the exports of a scenario cell
#'
#' Reads every table that `extractCalculations` publishes for one scenario
#' cell: the engine exports of the calculation and the sidecars of its
#' package.
#' @param path Directory of the extracted scenario cell.
#' @return A named list: `calcID`, the calculation identifier taken from the
#'   name `gmf-data_<calcID>.csv`; and new data.tables without key, with the
#'   rows of their files: `gmf-data`, `events`, `realizations`, `site_model`
#'   and `gmm_stats` as exported, `rupture_variants` and `rupture_distances`
#'   as packed, and `sigma_epsilon` with one row per event, realization and
#'   IMT (`event_id`, `rlz_id`, `IMT`, `sig.inter`, `eps.inter`). Lines that
#'   start with `#` are not read; the realizations are read with their
#'   declared schema, because a GSIM label can span several lines. Reads the
#'   cell; writes nothing.
#' @details Stops when the cell or a required file is missing, naming it.
#' @examples
#' \dontrun{
#' # Requires the exports of an OpenQuake scenario calculation.
#' readScenarioExports("data/esteva/output/scenario/S1/CFD/760")
#' }
#' @export
readScenarioExports <- function(path) {
  if (!dir.exists(path)) stop("scenario cell not found: ", path, call. = FALSE)
  Calc <- .readCalculationID(path)
  need <- function(name) {
    FILE <- file.path(path, name)
    if (!file.exists(FILE)) stop(name, " not found: ", FILE, call. = FALSE)
    FILE
  }
  need(paste0("sigma_epsilon_", Calc, ".csv"))
  list(calcID = Calc,
       "gmf-data" = .readOQCSV(need(paste0("gmf-data_", Calc, ".csv"))),
       events = .readOQCSV(need(paste0("events_", Calc, ".csv"))),
       realizations = .readOQRealizations(need(paste0("realizations_", Calc, ".csv"))),
       site_model = .readOQCSV(need(paste0("site_model_", Calc, ".csv"))),
       sigma_epsilon = .readSigmas(path, Calc),
       rupture_variants = fread(need("rupture_variants.csv")),
       rupture_distances = fread(need("rupture_distances.csv")),
       gmm_stats = fread(need("gmm_stats.csv")))
}

.readOQCSV <- function(path) {
  FILE <- path
  AUX <- readLines(FILE, warn = FALSE)
  AUX <- AUX[!grepl("^#", AUX)]
  fread(text = paste(AUX, collapse = "\n"))
}

# OpenQuake writes the realization label as the GSIM's string representation:
# a parametrized GSIM spans several lines inside one quoted field, and fread
# picks the wrong quoting rule on such an export. This export is the only one
# carrying free text, so it is parsed by read.csv with its schema declared.
.readOQRealizations <- function(path) {
  AUX <- readLines(path, warn = FALSE)
  AUX <- AUX[!grepl("^#", AUX)]
  as.data.table(read.csv(
    text = AUX, check.names = FALSE,
    colClasses = c(rlz_id = "integer", branch_path = "character", weight = "numeric")
  ))
}

.findFile <- function(root, pattern) {
  FILES <- list.files(root, pattern = pattern, full.names = TRUE)
  if (length(FILES) != 1L) {
    stop("Expected one file matching ", pattern, " under ", root,
         "; found ", length(FILES))
  }
  FILES[[1L]]
}

.readCalculationID <- function(root) {
  sub("^.*gmf-data_([0-9]+)[.]csv$", "\\1",
      .findFile(root = root, pattern = "^gmf-data_[0-9]+[.]csv$"))
}

.readSigmas <- function(inputDir, calc) {
  DT <- .readOQCSV(file.path(inputDir, paste0("sigma_epsilon_", calc, ".csv")))
  COLS <- grep("^sig_inter_", names(DT), value = TRUE)
  AUX <- melt(DT, id.vars = c("event_id", "rlz_id"), measure.vars = COLS,
              variable.name = "IMT", value.name = "sig.inter",
              variable.factor = FALSE)
  AUX[, IMT := sub("^sig_inter_", "", IMT)]
  COLS <- grep("^eps_inter_", names(DT), value = TRUE)
  OUT <- melt(DT, id.vars = c("event_id", "rlz_id"), measure.vars = COLS,
              variable.name = "IMT", value.name = "eps.inter",
              variable.factor = FALSE)
  OUT[, IMT := sub("^eps_inter_", "", IMT)]
  AUX[OUT, on = .(event_id, rlz_id, IMT), eps.inter := i.eps.inter]
  AUX[]
}
