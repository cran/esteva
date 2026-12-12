# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# "mean", "std" or the fractile level written as a number; NA otherwise.
.readCurveKind <- function(line) {
  if (grepl("kind='mean'", line)) return("mean")
  if (grepl("kind='std'", line)) return("std")
  Match <- regexpr("kind='quantile-([0-9\\.]+)'", line)
  if (Match > 0) return(as.character(as.numeric(sub("'", "", sub("kind='quantile-", "", regmatches(line, Match))))))
  NA_character_
}

# The whole token after investigation_time=, exponential notation included,
# as a number; NA when that token is not a number, never a prefix of it.
.readCurveInvestigationTime <- function(line) {
  Token <- regmatches(line, regexec("investigation_time=([^,[:space:]'\"]*)", line))[[1L]]
  if (length(Token) != 2L || !grepl("^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?$", Token[[2L]])) {
    return(NA_real_)
  }
  as.numeric(Token[[2L]])
}

#' Read the hazard curves of a calculation cell
#'
#' Reads the hazard-curve ZIP files that `extractCalculations` publishes for
#' one cell and states every curve level in the three measures of
#' exceedance.
#' @param path Directory of the cell. Its `hazard_curves.*.zip` files, the
#'   family `hazard_curves`, are read; the other families of the cell (by
#'   source, disaggregation) are not.
#' @return A new data.table without key, one row per curve level, in the
#'   order of the ZIP files, of their CSV files and of the levels: `lon`,
#'   `lat` and `depth` (text, as OpenQuake writes them); `Tn` (s; 0 for PGA);
#'   `p`, the kind of the exported curve (`"mean"`, `"std"` or the fractile
#'   as a number written as text); `IT`, the investigation time in years;
#'   `Sa`, the level in g; `POE`, the probability of exceedance in `IT`;
#'   `AEP` (1/year) and `TR` (years), by `convertPOE`, which are `NA` in the
#'   `std` rows, whose `POE` is a standard deviation. Population: the mean,
#'   standard deviation and fractile curves the engine exports (no
#'   realizations); the mean and fractile levels whose `TR` is not finite or
#'   not positive are left out, and every `std` row is kept.
#' @details Stops when `path` holds no `hazard_curves` ZIP file, when the
#'   cell has no PGA curve, or when a curve's IMT is neither PGA nor SA(T). A
#'   ZIP without curves, with a malformed header or without `poe-` columns is
#'   skipped with a `warning()` that names it. Extracts each ZIP into a
#'   temporary directory removed on exit; writes nothing else.
#' @examples
#' \dontrun{
#' # Requires the hazard-curve exports of an OpenQuake classical calculation.
#' readHazardCurves("data/esteva/output/classical/M/S/760")
#' }
#' @export
readHazardCurves <- function(path) {
  FILES <- list.files(path, pattern = "^hazard_curves[.].*[.]zip$", full.names = TRUE)
  if (!length(FILES)) stop("No hazard_curves ZIP files found in ", path, call. = FALSE)
  DT <- rbindlist(lapply(FILES, .readCurveZIP), use.names = TRUE, fill = TRUE)
  if (!nrow(DT) || !any(DT$Tn == 0)) stop("No PGA curve in ", path, call. = FALSE)
  DT[]
}

# The curves of one ZIP. A failure to read it skips the archive by name; the
# IMTs are resolved after, so an IMT outside PGA and SA(T) stops the reading.
.readCurveZIP <- function(FILE) {
  .inform("moduleDetail", "Reading hazard curves from ", FILE, operation = "readHazardCurves", path = FILE)
  DIR <- tempfile("curves")
  on.exit(unlink(DIR, recursive = TRUE, force = TRUE), add = TRUE)
  DT <- tryCatch({
    dir.create(DIR)
    utils::unzip(FILE, junkpaths = TRUE, exdir = DIR)
    .readCurveCSVs(DIR)
  }, error = function(e) {
    warning("Skipping ", FILE, ": ", conditionMessage(e), call. = FALSE)
    NULL
  })
  if (is.null(DT)) return(NULL)
  set(DT, j = "IMT", value = .resolveIMTPeriod(DT$IMT))
  setnames(DT, "IMT", "Tn")
  DT[]
}

.readCurveCSVs <- function(DIR) {
  FILES <- c(list.files(DIR, pattern = "quantile_curve"), list.files(DIR, pattern = "hazard_curve"),
             list.files(DIR, pattern = "hcurves-csv"))
  if (!length(FILES)) stop("No hazard_curve, quantile_curve, or hcurves-csv files found in ", DIR)
  DT <- rbindlist(lapply(file.path(DIR, FILES), .readCurveCSV), use.names = TRUE)
  DT <- DT[p == "std" | (is.finite(TR) & TR > 0)]
  if (!nrow(DT)) stop("No valid hazard data in: ", DIR)
  DT[]
}

# One CSV: a header line with kind, investigation time and IMT, then a table
# whose first row holds the column names lon, lat, depth, poe-<level>. The IMT
# is kept as exported; .readCurveZIP resolves its period.
.readCurveCSV <- function(FILE) {
  Line <- readLines(FILE, n = 1L)
  Kind <- .readCurveKind(Line)
  IT <- .readCurveInvestigationTime(Line)
  IMT <- regmatches(Line, regexec("imt=[\"']?([^\"',]+)[\"']?", Line))[[1L]]
  if (is.na(Kind) || is.na(IT) || length(IMT) != 2L) stop("Malformed header in file: ", FILE)
  # Read as text, so the coordinates keep their exported form.
  DT <- fread(FILE, skip = 1, header = FALSE, blank.lines.skip = TRUE)
  if (!nrow(DT)) {
    warning("Empty data in file: ", FILE, call. = FALSE)
    return(NULL)
  }
  COLS <- unlist(DT[1L], use.names = FALSE)
  setnames(DT, COLS)
  COLS <- grep("poe-", COLS, value = TRUE)
  if (!length(COLS)) stop("No 'poe-' columns in file: ", FILE)
  DT <- melt(DT[-1], id.vars = c("lon", "lat", "depth"), measure.vars = COLS, variable.name = "Sa", value.name = "POE")
  DT[, `:=`(Sa = as.numeric(sub("^poe-", "", Sa)), POE = as.numeric(POE))]
  DT[, `:=`(IMT = IMT[[2L]], p = Kind, IT = IT)]
  DT[, c("AEP", "TR") := convertPOE(POE, IT)]
  DT[p == "std", c("AEP", "TR") := list(NA_real_, NA_real_)]
  setcolorder(DT, c("lon", "lat", "depth", "IMT", "p", "IT", "Sa", "POE", "AEP", "TR"))
  DT
}

# The investigation time of a calculation cell, read from the header line of
# the CSV members of its ZIP files: those that declare investigation_time must
# declare one value. Reading no curve, it needs no PGA curve; the rmw step
# gives it to readDisaggregation and buildRMwTable.
.readInvestigationTime <- function(path) {
  Times <- numeric()
  for (FILE in list.files(path, pattern = "[.]zip$", full.names = TRUE)) {
    for (Member in grep("[.]csv$", utils::unzip(FILE, list = TRUE)$Name, value = TRUE)) {
      Line <- readLines(unz(FILE, Member), n = 1L, warn = FALSE)
      if (length(Line)) Times <- c(Times, .readCurveInvestigationTime(Line))
    }
  }
  Times <- unique(Times[!is.na(Times)])
  if (!length(Times)) stop("No export in ", path, " declares investigation_time", call. = FALSE)
  if (length(Times) > 1L) {
    stop("The exports in ", path, " declare several investigation times: ", paste(Times, collapse = ", "),
         call. = FALSE)
  }
  Times
}
