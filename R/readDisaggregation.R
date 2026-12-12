# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The fields of the first line of an OpenQuake CSV export, `key=value`
# separated by commas, as text named by key: a list keeps its brackets and a
# text its quotes.
.readExportFields <- function(line) {
  Match <- regmatches(line, gregexpr("[A-Za-z_]+=(\\[[^]]*\\]|'[^']*'|[^],\"]+)", line))[[1L]]
  stats::setNames(sub("^[^=]*=", "", Match), sub("=.*$", "", Match))
}

# Site and realization weights in the first line of an OpenQuake CSV export
# (`lon=...`, `lat=...`, `rlz_ids=[...]`, `weights=[...]`): a coordinate the
# line lacks is NA; the weights are named by their column label rlz<ID>. A
# list the line lacks reads as a single NA and lists of different lengths
# stop with an error naming the file, so a line with neither list, or with
# only one list holding a single entry, gives every member the weight NA.
.readExportHeader <- function(FILE) {
  Fields <- .readExportFields(readLines(FILE, n = 1L))
  field <- function(key) {
    if (!key %in% names(Fields)) return(NA_character_)
    strsplit(gsub("^\\[|\\]$", "", Fields[[key]]), ",", fixed = TRUE)[[1L]]
  }
  ID <- trimws(field("rlz_ids"))
  Weight <- as.numeric(field("weights"))
  if (length(ID) != length(Weight)) {
    stop("The header of ", FILE, " lists ", length(ID), " realization IDs and ", length(Weight), " weights.")
  }
  Weight <- stats::setNames(Weight, paste0("rlz", ID))[!is.na(ID)]
  list(lon = as.numeric(field("lon")), lat = as.numeric(field("lat")), weight = Weight)
}

#' Read the magnitude-distance disaggregation of a calculation cell
#'
#' Reads the `Mag_Dist` exports of one disaggregation cell, with every
#' exported member: the realizations and the mean.
#' @param path Directory holding the `Mag_Dist` CSV files, or ZIP files that
#'   contain them.
#' @param IT Investigation time of the disaggregation calculation, in years.
#' @return A new data.table without key, one row per exported value of each
#'   member, in the order of the files, of the member columns and of the rows
#'   of each file: `lon` and `lat` of the export header (degrees); `IMT`, the
#'   measure as the engine exports it; `Sa`, the disaggregated level `iml`
#'   (g; `NA` when not exported); `POE`; `Mw`; `R` (km); `member` (`"mean"` or
#'   `rlz<ID>`); `w`, the realization weight of the header (`NA` for the mean
#'   and for a realization without one); `p`, the exported contribution of the
#'   cell; `Tn` (s); `IT`; `AEP` (1/year) and `TR` (years). Population: the
#'   member columns of the `Mag_Dist` files whose name does not contain `TRT`,
#'   without the levels whose `AEP` or `TR` is not finite or not positive and
#'   without repeated rows. Without `Mag_Dist` files or rows, the empty table
#'   with these columns.
#' @details Stops when `path` does not exist, when an IMT is neither PGA nor
#'   SA(T), and when a header lists realization IDs and weights of different
#'   lengths. A file that cannot be read, lacks the columns `mag`, `dist`,
#'   `poe` and `imt`, or has no member column is skipped with a `warning()`
#'   that names it. Extracts ZIP files into a temporary directory removed on
#'   exit; writes nothing else.
#' @examples
#' \dontrun{
#' # Requires the exports of an OpenQuake disaggregation calculation.
#' readDisaggregation("data/esteva/output/disaggregation/M/S", IT = 50)
#' }
#' @export
readDisaggregation <- function(path, IT) {
  if (!dir.exists(path)) stop("Path does not exist: ", path, call. = FALSE)
  DIR <- path
  FILES <- list.files(path, pattern = "\\.zip$", full.names = TRUE)
  if (length(FILES)) {
    DIR <- tempfile("disaggregation")
    on.exit(unlink(DIR, recursive = TRUE, force = TRUE), add = TRUE)
    dir.create(DIR)
    for (FILE in FILES) utils::unzip(FILE, exdir = DIR, junkpaths = TRUE)
  }
  FILES <- list.files(DIR, pattern = "Mag_Dist", full.names = TRUE)
  FILES <- FILES[!grepl("TRT", basename(FILES))]
  if (!length(FILES)) {
    .inform("moduleNote", "No 'Mag_Dist' files found in ", path, operation = "readDisaggregation", path = path)
    return(.buildEmptyDisaggregation())
  }
  DT <- rbindlist(lapply(FILES, .readDisaggregationCSV, IT = IT), fill = TRUE)
  if (!nrow(DT)) return(.buildEmptyDisaggregation())
  unique(DT)
}

.buildEmptyDisaggregation <- function() {
  data.table(lon = numeric(), lat = numeric(), IMT = character(), Sa = numeric(), POE = numeric(), Mw = numeric(),
             R = numeric(), member = character(), w = numeric(), p = numeric(), Tn = numeric(), IT = numeric(),
             AEP = numeric(), TR = numeric())
}

# One Mag_Dist CSV in long form, one row per value of each member column.
.readDisaggregationCSV <- function(FILE, IT) {
  skip <- function(reason) {
    warning("Skipping ", FILE, ": ", reason, call. = FALSE)
    NULL
  }
  DT <- tryCatch(fread(FILE, skip = 1, header = TRUE, blank.lines.skip = TRUE), error = function(e) e)
  if (inherits(DT, "error")) return(skip(conditionMessage(DT)))
  if (!nrow(DT) || !all(c("mag", "dist", "poe", "imt") %in% names(DT))) {
    return(skip("no rows with the columns mag, dist, poe and imt"))
  }
  COLS <- grep("rlz|mean", names(DT), value = TRUE)
  if (!length(COLS)) return(skip("no member column"))
  Header <- .readExportHeader(FILE)
  if (!"iml" %in% names(DT)) set(DT, j = "iml", value = NA_real_)
  setnames(DT, old = c("imt", "iml", "poe", "mag", "dist"), new = c("IMT", "Sa", "POE", "Mw", "R"))
  DT[, `:=`(lon = Header$lon, lat = Header$lat, Tn = .resolveIMTPeriod(IMT), IT = IT)]
  DT[, c("AEP", "TR") := convertPOE(POE, IT)]
  DT <- melt(DT[is.finite(TR) & TR > 0 & is.finite(AEP) & AEP > 0], measure.vars = COLS, variable.name = "member",
             value.name = "p", variable.factor = FALSE)
  DT[, w := unname(Header$weight[member])]
  setcolorder(DT, c("lon", "lat", "IMT", "Sa", "POE", "Mw", "R", "member", "w", "p", "Tn", "IT", "AEP", "TR"))
  DT[]
}

# A probability as an OpenQuake export writes it (export_disagg_csv, %.5E):
# the representation in which two disaggregation levels are one.
.formatExportedPOE <- function(x) sprintf("%.5E", x)

# The parts of one disaggregation, each read from its own directory, as the
# native table of the whole calculation. `parts` holds the directories of the
# parts named by their probabilities, and POEs, IT and VS30 are the
# probabilities, investigation time and velocity of the recipe. The parts
# must cover exactly POEs, and each one must export its own probability
# alone, at IT, with VS30 in the VS30s mark of its receipt, and the IMTs,
# members and export header of every other part but the start_date and
# checksum that name its calculation. The rows follow the whole export: by
# IMT, then by probability.
.readDisaggregationParts <- function(parts, POEs, IT, VS30) {
  fail <- function(...) stop(..., call. = FALSE)
  Missing <- setdiff(POEs, names(parts))
  Extra <- setdiff(names(parts), POEs)
  if (length(Missing) || length(Extra)) {
    fail("the parts do not cover the probabilities of the recipe",
         if (length(Missing)) paste0("; missing: ", paste(Missing, collapse = ", ")),
         if (length(Extra)) paste0("; not in the recipe: ", paste(Extra, collapse = ", ")))
  }
  parts <- parts[order(as.numeric(names(parts)))]
  Tables <- vector("list", length(parts))
  for (i in seq_along(parts)) {
    Name <- paste0("part ", names(parts)[[i]], " (", parts[[i]], ")")
    Velocity <- .readReceiptVs30(parts[[i]])
    if (is.na(Velocity)) fail(Name, ": no receipt .oqt-remote.json names its velocity (VS30s)")
    if (Velocity != VS30) fail(Name, ": its receipt names VS30s=", Velocity, "; the recipe's velocity is ", VS30)
    Time <- .readInvestigationTime(parts[[i]])
    if (Time != IT) fail(Name, ": investigation time ", Time, "; the recipe's is ", IT)
    DT <- readDisaggregation(parts[[i]], IT = IT)
    Exported <- unique(.formatExportedPOE(DT$POE))
    if (!identical(Exported, .formatExportedPOE(as.numeric(names(parts)[[i]])))) {
      fail(Name, " exports the probabilities ", paste(Exported, collapse = ", "))
    }
    Identity <- c(as.list(.readExportIdentity(parts[[i]])), list(IMT = unique(DT$IMT), member = sort(unique(DT$member))))
    if (i == 1L) Reference <- Identity
    Keys <- union(names(Reference), names(Identity))
    Differ <- Keys[!mapply(identical, Identity[Keys], Reference[Keys])]
    if (length(Differ)) fail(Name, " differs from part ", names(parts)[[1L]], " in ", paste(Differ, collapse = ", "))
    Tables[[i]] <- DT
  }
  DT <- rbindlist(Tables)
  DT[order(match(IMT, unique(IMT)))]
}

# The fields of the export header of a part, from the first line of each
# Mag_Dist member of its ZIP files, but start_date and checksum, which name
# its calculation: one value per field, named and sorted by field.
.readExportIdentity <- function(dir) {
  Fields <- character()
  for (FILE in list.files(dir, pattern = "[.]zip$", full.names = TRUE)) {
    Members <- grep("Mag_Dist", utils::unzip(FILE, list = TRUE)$Name, value = TRUE)
    for (Member in Members[!grepl("TRT", basename(Members))]) {
      Fields <- c(Fields, .readExportFields(readLines(unz(FILE, Member), n = 1L, warn = FALSE)))
    }
  }
  Fields <- Fields[!duplicated(paste(names(Fields), Fields)) & !names(Fields) %in% c("start_date", "checksum")]
  Repeated <- unique(names(Fields)[duplicated(names(Fields))])
  if (length(Repeated)) stop("The Mag_Dist exports of ", dir, " disagree in ", paste(Repeated, collapse = ", "), call. = FALSE)
  Fields[order(names(Fields))]
}

# The velocity of the calculation whose exports a directory holds: the VS30s
# mark of the producer's description in the receipt that extract writes
# beside them, or NA without one.
.readReceiptVs30 <- function(dir) {
  FILE <- file.path(dir, ".oqt-remote.json")
  if (!file.exists(FILE)) return(NA_character_)
  Description <- jsonlite::read_json(FILE)[["producer"]][["identity"]][["description"]] %||% ""
  Mark <- regmatches(Description, regexec("(?i)\\bVS30s\\s*=\\s*([^\\s.]+)", Description, perl = TRUE))[[1L]]
  if (length(Mark)) Mark[[2L]] else NA_character_
}
