# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
COLS.SRMw <- c(
  "ID", "siteID", "calcID", "lon", "lat", "Vs30", "sourceID", "imt",
  "Tn", "targetIML", "targetIML.units", "Mw", "Rrup", "Rrup.units",
  "eps", "afoe", "afoe.units", "oq.meta"
)
KEY.SRMw <- c(
  "ID", "siteID", "calcID", "Vs30", "sourceID", "imt", "targetIML",
  "Mw", "Rrup", "eps"
)

.extractSingleMatch <- function(x, pattern, label) {
  Matches <- regmatches(x, gregexpr(pattern, x, perl = TRUE))[[1L]]
  if (length(Matches) != 1L) {
    stop("Expected exactly one ", label, " in OpenQuake metadata")
  }
  Matches[[1L]]
}

.readFieldMetadata <- function(x, name) {
  Pattern <- paste0("(^|[,[:space:]])", name, "=([^,}]+)")
  Token <- .extractSingleMatch(x, Pattern, name)
  AUX <- regmatches(Token, regexec(Pattern, Token, perl = TRUE))[[1L]]
  v <- suppressWarnings(as.numeric(trimws(AUX[[3L]])))
  if (!is.finite(v)) stop("Invalid ", name, " in OpenQuake metadata")
  v
}

.readIMLTarget <- function(x) {
  Token <- .extractSingleMatch(
    x, "iml_disagg=\\{[^}]*\\}", "iml_disagg"
  )
  s <- sub("^iml_disagg=\\{", "", sub("\\}$", "", Token))
  AUX <- trimws(strsplit(s, ",", fixed = TRUE)[[1L]])
  if (!length(AUX) || any(!nzchar(AUX))) {
    stop("Empty iml_disagg in OpenQuake metadata")
  }

  LIST <- lapply(AUX, function(s) {
    Pattern <- "^[[:space:]]*'([^']+)'[[:space:]]*:[[:space:]]*(.+)[[:space:]]*$"
    Match <- regmatches(s, regexec(Pattern, s, perl = TRUE))[[1L]]
    if (length(Match) != 3L) {
      stop("Invalid iml_disagg entry in OpenQuake metadata: ", s)
    }
    Value <- trimws(Match[[3L]])
    # Engine >= 3.26 (numpy 2) prints the IML as np.float64(0.0041) where
    # 3.25 printed the bare number. Unwrap before parsing; never blend the
    # two by guessing.
    Value <- sub("^np[.]float[0-9]+\\((.*)\\)$", "\\1", Value)
    v <- suppressWarnings(as.numeric(Value))
    if (!is.finite(v) || v <= 0) {
      stop("Invalid target IML for ", Match[[2L]])
    }
    list(imt = Match[[2L]], value = v)
  })

  IMTs <- vapply(LIST, `[[`, character(1L), "imt")
  IMLs <- vapply(LIST, `[[`, numeric(1L), "value")
  if (anyDuplicated(.resolveIMTPeriod(IMTs))) stop("iml_disagg repeats an IMT")
  setNames(IMLs, IMTs)
}

.checkSRMw <- function(x, name = "SRMwTable") {
  if (!inherits(x, "data.table") || !identical(names(x), COLS.SRMw)) {
    stop("Invalid ", name, " schema")
  }
  COLS.descriptor <- c(
    "ID", "siteID", "calcID", "sourceID", "imt", "targetIML.units",
    "Rrup.units", "afoe.units", "oq.meta"
  )
  COLS <- c(
    "lon", "lat", "Vs30", "Tn", "targetIML", "Mw", "Rrup", "eps", "afoe"
  )
  if (any(!vapply(x[, ..COLS.descriptor], is.character, logical(1L))) ||
      any(!vapply(x[, ..COLS], is.numeric, logical(1L)))) {
    stop("Invalid ", name, " column types")
  }
  if (x[, any(!is.finite(lon) | !is.finite(lat) | !is.finite(Vs30) |
              Vs30 <= 0 | !is.finite(targetIML) | targetIML <= 0 |
              !is.finite(Mw) | Mw <= 0 | !is.finite(Rrup) | Rrup < 0 |
              !is.finite(eps) | !is.finite(afoe) | afoe <= 0)]) {
    stop("Invalid ", name, " numeric domain")
  }
  if (x[, any(is.na(ID) | !nzchar(ID) | is.na(siteID) | !nzchar(siteID) |
              is.na(calcID) | !nzchar(calcID) | is.na(sourceID) |
              !nzchar(trimws(sourceID)) | is.na(oq.meta) |
              !startsWith(oq.meta, "#"))]) {
    stop("Invalid ", name, " identity or metadata")
  }
  if (!nrow(x) || any(x$Tn != .resolveIMTPeriod(x$imt)) ||
      x[, any(targetIML.units != "g" | Rrup.units != "km" |
              afoe.units != "1/year")]) {
    stop("Invalid ", name, " target or units")
  }
  # Every cell is one calculation with all its declared targets and one site.
  Cells <- x[, .(
    nCalc = uniqueN(calcID),
    nMeta = uniqueN(oq.meta),
    nLon = uniqueN(lon),
    nLat = uniqueN(lat),
    targetsMatch = setequal(unique(imt), names(.readIMLTarget(oq.meta[[1L]])))
  ), by = .(ID, siteID, Vs30)]
  if (Cells[, any(nCalc != 1L | nMeta != 1L | nLon != 1L | nLat != 1L)] || any(!Cells$targetsMatch)) {
    stop("Invalid ", name, " cell coverage")
  }
  Coverage <- x[, .(
    nIMT = uniqueN(imt),
    nTarget = uniqueN(targetIML),
    nMeta = uniqueN(oq.meta),
    nLon = uniqueN(lon),
    nLat = uniqueN(lat)
  ), by = .(ID, siteID, calcID, Vs30, imt)]
  if (Coverage[, any(nIMT != 1L | nTarget != 1L | nMeta != 1L |
                    nLon != 1L | nLat != 1L)]) {
    stop("Inconsistent ", name, " cell metadata")
  }
  if (x[, anyDuplicated(.SD), .SDcols = KEY.SRMw]) {
    stop(name, " natural key is not unique")
  }
  invisible(TRUE)
}

#' Read source-resolved magnitude-distance disaggregation
#' @param archive ZIP containing exactly one top-level
#'   `mean_disagg_by_src_<calcID>.csv`.
#' @param modelID,siteID Owning model and site identifiers.
#' @param VS30 Owning cell velocity (numeric or directory token), in m/s.
#' @return SRMwTable as a data.table with source/calc identity, coordinates,
#'   declared PGA or SA(T) targets, magnitude, rupture distance (km), epsilon and
#'   annual frequency of exceedance (1/year). Original metadata is retained.
#' @details Uses a temporary extraction directory, removed when the function
#'   returns or raises an error. No persistent products are written.
#' @examples
#' \dontrun{
#' # Requires a dedicated OpenQuake source-disaggregation export.
#' readSRMw("disagg_by_source.M.S.760.zip",
#'           modelID = "M", siteID = "S", VS30 = 760)
#' }
#' @export
readSRMw <- function(archive, modelID, siteID, VS30) {
  .checkID(modelID, "modelID")
  .checkID(siteID, "siteID")
  if (length(VS30) != 1L ||
      !grepl("^[0-9]+([.][0-9]+)?$", VS30)) {
    stop("Invalid VS30 directory token: ", VS30)
  }
  Vs30 <- suppressWarnings(as.numeric(VS30))
  if (!is.finite(Vs30) || Vs30 <= 0) stop("Invalid VS30 value: ", VS30)

  Archive <- archive
  if (!file.exists(Archive)) stop("Archive not found: ", Archive)
  Members <- utils::unzip(Archive, list = TRUE)$Name
  if (any(grepl("(^|/)mean_disagg_by_src-.*[.]csv$", Members))) {
    stop("Multi-site mean_disagg_by_src members are not supported: ", Archive)
  }
  MembersProduction <- Members[
    grepl("^mean_disagg_by_src_[^/]+[.]csv$", Members)
  ]
  if (length(MembersProduction) != 1L) {
    stop(
      "Expected exactly one mean_disagg_by_src_<calcID>.csv member in: ",
      Archive
    )
  }
  Member <- MembersProduction[[1L]]
  CalcID <- sub(
    "^mean_disagg_by_src_(.+)[.]csv$", "\\1", Member
  )
  if (!nzchar(CalcID)) stop("Empty calcID in source-disaggregation member")

  DIR.temp <- tempfile("esteva.srmw.")
  dir.create(DIR.temp, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(DIR.temp, recursive = TRUE, force = TRUE), add = TRUE)
  utils::unzip(
    Archive, files = Member, exdir = DIR.temp, junkpaths = TRUE
  )
  FILE.csv <- file.path(DIR.temp, basename(Member))
  if (!file.exists(FILE.csv)) stop("Failed to extract member: ", Member)

  Meta <- readLines(FILE.csv, n = 1L, warn = FALSE)
  if (length(Meta) != 1L || !startsWith(Meta, "#")) {
    stop("Missing leading OpenQuake metadata record: ", Member)
  }
  Lon <- .readFieldMetadata(Meta, "lon")
  Lat <- .readFieldMetadata(Meta, "lat")
  Vs30.meta <- .readFieldMetadata(Meta, "vs30")
  if (!identical(Vs30.meta, Vs30)) {
    stop(
      "Owning-cell VS30 disagrees with OpenQuake metadata: ",
      VS30, " != ", Vs30.meta
    )
  }
  IML.target <- .readIMLTarget(Meta)

  DT <- data.table::fread(
    FILE.csv, skip = 1L, header = TRUE, blank.lines.skip = TRUE,
    showProgress = FALSE,
    colClasses = list(character = c("source_id", "imt"))
  )
  COLS.expected <- c("source_id", "mag", "dist", "eps", "imt", "afoe")
  if (!identical(names(DT), COLS.expected) || !nrow(DT)) {
    stop("Invalid or empty mean_disagg_by_src CSV schema: ", Member)
  }
  COLS <- c("mag", "dist", "eps", "afoe")
  DT[, (COLS) := lapply(.SD, function(x) suppressWarnings(as.numeric(x))),
     .SDcols = COLS]
  if (DT[, any(is.na(source_id) | !nzchar(trimws(source_id)) |
              is.na(imt) | !nzchar(imt) | !is.finite(mag) | mag <= 0 |
              !is.finite(dist) | dist < 0 | !is.finite(eps) |
              !is.finite(afoe) | afoe <= 0)]) {
    stop("Invalid mean_disagg_by_src row domain: ", Member)
  }
  if (!setequal(unique(DT$imt), names(IML.target))) {
    stop(
      "CSV rows must contain exactly: ",
      paste(names(IML.target), collapse = ", ")
    )
  }

  SRMwTable <- data.table(
    ID = modelID,
    siteID = siteID,
    calcID = CalcID,
    lon = Lon,
    lat = Lat,
    Vs30 = Vs30,
    sourceID = DT$source_id,
    imt = DT$imt,
    Tn = .resolveIMTPeriod(DT$imt),
    targetIML = unname(IML.target[DT$imt]),
    targetIML.units = "g",
    Mw = DT$mag,
    Rrup = DT$dist,
    Rrup.units = "km",
    eps = DT$eps,
    afoe = DT$afoe,
    afoe.units = "1/year",
    oq.meta = Meta
  )
  setcolorder(SRMwTable, COLS.SRMw)
  setorder(
    SRMwTable, ID, siteID, Vs30, imt, sourceID, Mw, Rrup, eps
  )
  .checkSRMw(SRMwTable)

  SRMwTable[]
}
