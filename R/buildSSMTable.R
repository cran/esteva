# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
COLS.SSM <- c(
  "ID", "siteID", "providerID", "sourceName", "sourceType", "trt",
  "mfdType", "aValue", "bValue", "minMag", "maxMag",
  "mmaxLTType", "mmaxLTValues", "mmaxLTWeights",
  "abLTType", "abLTValues", "abLTWeights",
  "usd", "lsd", "hypoDepths", "meanHypoDepth", "midSeismoDepth",
  "dip", "rake", "traceLength", "seismoThickness", "downDipWidth",
  "magScaleRel", "ruptAspectRatio",
  # The parser already emits these; they were computed and then dropped at the
  # boundary. totalRate and nMagBins characterise the MFD, and the bounding box
  # characterises the reach of the model, which is the aggregate question --
  # distinct from "is the site over seismicity", which hostKind and the node
  # distance answer.
  "totalRate", "nMagBins", "lonMin", "lonMax", "latMin", "latMax",
  "hostKind", "Rjb", "Rrup", "distMethod",
  "nModelBranches", "branchVaries", "file"
)
KEY.SSM <- c("ID", "siteID", "providerID")

.extractProviderID <- function(x) {
  sub(pattern = "[:;].*$", replacement = "",
      x = sub(pattern = "!.*$", replacement = "", x = trimws(x = x)))
}

# A parameter that differs between branch files is reported as the set of its
# values, never as one arbitrary pick.
.collapseValues <- function(x) {
  AUX <- unique(x = as.character(x = x))
  AUX <- AUX[!is.na(x = AUX) & nzchar(x = AUX)]
  if (!length(x = AUX)) return(value = NA_character_)
  paste(AUX, collapse = "|")
}

.checkSSM <- function(x) {
  if (!inherits(x = x, what = "data.table") ||
      !identical(x = names(x = x), y = COLS.SSM)) {
    stop("Invalid SSMTable schema")
  }
  if (x[, any(is.na(x = ID) | !nzchar(x = ID) |
               is.na(x = siteID) | !nzchar(x = siteID) |
               is.na(x = providerID) | !nzchar(x = trimws(x = providerID)))]) {
    stop("Invalid SSMTable identity")
  }
  COLS.num <- c("Rjb", "Rrup")
  if (any(!vapply(X = x[, ..COLS.num], FUN = is.numeric,
                  FUN.VALUE = logical(length = 1L)))) {
    stop("Invalid SSMTable numeric domain")
  }
  COLS.count <- c("nModelBranches", "branchVaries")
  COLS.text <- setdiff(x = COLS.SSM, y = c(COLS.num, COLS.count))
  if (any(!vapply(X = x[, ..COLS.count], FUN = is.integer,
                  FUN.VALUE = logical(length = 1L))) ||
      any(!vapply(X = x[, ..COLS.text], FUN = is.character,
                  FUN.VALUE = logical(length = 1L)))) {
    stop("Invalid SSMTable column types")
  }
  if (x[, any(!is.na(x = Rjb) & (!is.finite(x = Rjb) | Rjb < 0))] ||
      x[, any(!is.na(x = Rrup) & (!is.finite(x = Rrup) | Rrup < 0))]) {
    stop("Invalid SSMTable distance domain")
  }
  if (x[, anyDuplicated(x = .SD), .SDcols = KEY.SSM]) {
    stop("SSMTable natural key is not unique")
  }
  if (any(x$ID %in% c(".", "..") | x$siteID %in% c(".", "..") |
          grepl(pattern = "[/\\\\]", x = x$ID) |
          grepl(pattern = "[/\\\\]", x = x$siteID))) {
    stop("Invalid SSMTable path identity")
  }
  invisible(x = TRUE)
}

#' Build the SSMTable leaf of one model and site
#'
#' Reduces the source occurrences of a source index to their provider for one
#' site: the identifier without its branch suffix, the minimum finite
#' distances over occurrences, the number of occurrences, whether a branch
#' parameter differs between them, and the set of distinct values of every
#' other column.
#' @param sources Source table of [indexSourceModel()], one row per source
#'   occurrence.
#' @param distances Distance table of [indexSourceModel()] with `sourceID`
#'   and `siteID`.
#' @param modelID,siteID Model and site identifiers of the leaf.
#' @return data.table with the SSMTable columns in their contract order, one
#'   row per provider, ordered by `ID`, `siteID` and `Rrup` (missing last):
#'   `Rjb` and `Rrup` in km (minimum finite over occurrences, `NA` without
#'   one), `nModelBranches` (occurrences), `branchVaries` (1 when `aValue`,
#'   `bValue`, `maxMag`, `minMag`, `usd` or `lsd` differ between occurrences)
#'   and every other value as text, distinct values joined with `|`. The
#'   inputs are not modified and no files are used.
#' @details Stops when the site has no distances, when the join changes the
#'   number of rows or when the result breaks the SSMTable contract.
#' @examples
#' Sources <- data.frame(sourceID = "A:1", sourceName = "A", maxMag = 6)
#' Distances <- data.frame(sourceID = "A:1", siteID = "S", hostKind = "zone",
#'                         Rjb = 0, Rrup = 10, distMethod = "example")
#' buildSSMTable(Sources, Distances, modelID = "M", siteID = "S")
#' @export
buildSSMTable <- function(sources, distances, modelID, siteID) {
  Sources <- as.data.table(sources)
  Distances <- as.data.table(distances)
  ModelID <- modelID
  SiteID <- siteID
  AUX <- Distances[siteID == SiteID]
  if (!nrow(x = AUX)) stop("No distances for site ", SiteID)
  # One row per source occurrence; reduce to one per id BEFORE the join or
  # it fans out and inflates the branch counts computed below.
  AUX <- AUX[, .(hostKind = .collapseValues(x = hostKind),
                 Rjb = suppressWarnings(expr = min(Rjb, na.rm = TRUE)),
                 Rrup = suppressWarnings(expr = min(Rrup, na.rm = TRUE)),
                 distMethod = .collapseValues(x = distMethod)), by = sourceID]
  AUX[!is.finite(x = Rjb), Rjb := NA_real_]
  AUX[!is.finite(x = Rrup), Rrup := NA_real_]
  DT <- merge(x = Sources, y = AUX, by = "sourceID", all.x = TRUE)
  if (nrow(x = DT) != nrow(x = Sources)) stop("Distance merge changed the row count")

  DT[, providerID := .extractProviderID(x = sourceID)]
  COLS.num <- c("Rjb", "Rrup")
  COLS.val <- setdiff(x = names(x = DT), y = c("providerID", COLS.num, "sourceID"))
  AUX.near <- DT[, lapply(X = .SD, FUN = function(x) suppressWarnings(expr = min(x, na.rm = TRUE))),
             by = providerID, .SDcols = COLS.num]
  AUX.near[, (COLS.num) := lapply(X = .SD, FUN = function(x) ifelse(test = is.finite(x = x), yes = x, no = NA_real_)),
       .SDcols = COLS.num]
  AUX.cnt <- DT[, .(nModelBranches = .N), by = providerID]
  # Branch variation is a STRUCTURAL fact: the same provider carrying
  # different values across branch files. Compute it on the uncollapsed rows;
  # inferring it from "|" in collapsed strings misread a MultiMFD range
  # (one source, one branch) as a logic-tree signal.
  COLS.branch <- intersect(x = c("aValue", "bValue", "maxMag", "minMag",
                                 "usd", "lsd"), y = names(x = DT))
  AUX.vary <- DT[, .(branchVaries = as.integer(x =
    any(vapply(X = .SD, FUN = uniqueN, FUN.VALUE = integer(length = 1L)) > 1L))),
    by = providerID, .SDcols = COLS.branch]
  DT <- DT[, lapply(X = .SD, FUN = .collapseValues), by = providerID, .SDcols = COLS.val]
  DT <- merge(x = merge(x = DT, y = AUX.near, by = "providerID"),
              y = AUX.cnt, by = "providerID")
  DT <- merge(x = DT, y = AUX.vary, by = "providerID")
  DT[, `:=`(ID = ModelID, siteID = SiteID)]
  COLS.missing <- setdiff(x = COLS.SSM, y = names(x = DT))
  if (length(x = COLS.missing)) DT[, (COLS.missing) := NA_character_]
  DT <- DT[, ..COLS.SSM]
  setorderv(x = DT, cols = c("ID", "siteID", "Rrup"), na.last = TRUE)
  # merge() keys the table by providerID, and setorderv() keeps that key when
  # the order does not change; the leaf carries no key.
  setkeyv(x = DT, cols = NULL)
  .checkSSM(x = DT)
  DT[]
}
