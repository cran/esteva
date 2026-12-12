# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The saep step: every selected classical cell with a source-first export
# becomes its AEPSTable leaf; then the AEPSTable leaves of the whole uhs tree
# become the global AEPSTable.
.planSAEP <- function(contract, selection, built) {
  Cells <- .listVs30Cells(file.path(contract$outputDir, "classical"), selection$modelID, selection$siteID,
                          selection$VS30, pattern = "^hazard_curves_by_source[.].*[.]zip$")
  if (!length(Cells)) stop("No matching output cells found for saep", call. = FALSE)
  for (Family in c("hazard_curves_by_source", "hazard_curves")) {
    FILES <- vapply(Cells, function(Cell) .locateCellExport(Cell, Family), "")
    if (any(!file.exists(FILES))) {
      stop("Missing ", Family, " export for saep: ", paste(FILES[!file.exists(FILES)], collapse = ", "), call. = FALSE)
    }
  }
  Destinations <- rbindlist(lapply(seq_along(Cells), function(i) {
    .buildDestinations("saep", i, Cells[[i]]$model, Cells[[i]]$site, Cells[[i]]$vs30, "AEPSTable",
                       file.path(contract$uhsDir, Cells[[i]]$model, Cells[[i]]$site, Cells[[i]]$vs30), contract$root)
  }))
  Destinations <- rbind(Destinations, .buildDestinations("saep", 0L, NA_character_, NA_character_, NA_character_,
                                                         "AEPSTable", contract$dataDir, contract$root))
  list(step = "saep", cells = Cells, destinations = Destinations,
       produce = function(cell, built) .produceSAEPCell(cell, calcsDir = contract$calcsDir, runDir = contract$dirs[["run"]]),
       assemble = function(built) .assembleAEPSTable(contract$uhsDir, built))
}

# The export <family>.<modelID>.<siteID>.<Vs30>.zip of a classical cell, as
# extract names it.
.locateCellExport <- function(cell, family) {
  file.path(cell$path, sprintf("%s.%s.%s.%s.zip", family, cell$model, cell$site, cell$vs30))
}

# The AEPSTable leaf of one classical cell: the rates of its source-first
# export with the investigation time of its exports and, when more than
# MAXSOURCES sources contribute, the named sources of its source model.
.produceSAEPCell <- function(cell, calcsDir, runDir) {
  SourceZip <- .locateCellExport(cell, "hazard_curves_by_source")
  IT <- .readInvestigationTime(cell$path)
  DIR <- tempfile("esteva.aeps.")
  dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(DIR, recursive = TRUE, force = TRUE), add = TRUE)
  utils::unzip(SourceZip, exdir = DIR, junkpaths = TRUE)
  FILES <- list.files(DIR, pattern = "^mean_rates_by_src.*\\.csv$", full.names = TRUE)
  if (!length(FILES)) stop("No mean_rates_by_src*.csv files found in: ", SourceZip)
  Rates <- fread(FILES[[1L]], skip = 1L, header = TRUE, blank.lines.skip = TRUE)
  if (!nrow(Rates)) stop("Empty by-source CSV: ", FILES[[1L]])
  SourceIDs <- if ("source_id" %in% names(Rates)) Rates$source_id else Rates$src_id
  Named <- NULL
  if (uniqueN(SourceIDs) > MAXSOURCES) {
    Pointer <- .readSSMPointer(cell$model, calcsDir = calcsDir)
    Named <- .resolveNamedSources(runDir = runDir, mode = "classical", modelID = cell$model, siteID = cell$site,
                                  VS30 = cell$vs30, csvSourceIds = unique(SourceIDs),
                                  ssmDir = Pointer$ssmDir, ssmFile = Pointer$ssmFile)
  }
  Header <- readLines(FILES[[1L]], n = 1L, warn = FALSE)
  Lon <- as.numeric(sub(".*lon=([0-9.e+-]+).*", "\\1", Header))
  Lat <- as.numeric(sub(".*lat=([0-9.e+-]+).*", "\\1", Header))
  Leaf <- buildAEPSTable(rates = Rates, IT = IT, modelID = cell$model, siteID = cell$site,
                         VS30 = as.numeric(cell$vs30), lon = Lon, lat = Lat, namedSources = Named)
  list(tables = list(AEPSTable = Leaf$AEPSTable),
       metas = list(AEPSTable = .buildAEPSMetadata(producer = "saep / runAEPS.R", selection = Leaf$selection,
                                                   inputs = c(basename(SourceZip),
                                                              basename(.locateCellExport(cell, "hazard_curves"))))))
}

# The oqt attribute of the AEPSTable leaves and global, one owner of the
# units and the key rule they declare.
.buildAEPSMetadata <- function(producer, selection, inputs) {
  .buildTableMetadata(
    producer = producer,
    units = c(AEP = "1/year (annual rate, NOT a probability)",
              POE = "probability over ITo", TR = "year",
              Sa = "g", Tn = "s", Vs30 = "m/s", Vref = "m/s"),
    keyRule = 'providerID = sub("[:;].*$", "", sub("!.*$", "", trimws(source_id)))',
    selection = selection,
    inputs = inputs
  )
}

# The calc spec of a model: classical/<model>.json under the contract's calcs
# directory. A missing or unreadable spec warns with its path and yields empty
# pointers; the source model is then looked for inside the run package.
.readSSMPointer <- function(model, calcsDir) {
  FILE <- file.path(calcsDir, "classical", paste0(model, ".json"))
  DATA <- list(ssmDir = "", ssmFile = "")
  if (!file.exists(FILE)) warning("Calc spec not found: ", FILE, call. = FALSE)
  if (file.exists(FILE)) DATA <- tryCatch(jsonlite::fromJSON(FILE), error = function(e) {
    warning("Cannot read calc spec ", FILE, ": ", conditionMessage(e), call. = FALSE)
    DATA
  })
  for (s in c("ssmDir", "ssmFile")) if (is.null(DATA[[s]])) DATA[[s]] <- ""
  DATA[c("ssmDir", "ssmFile")]
}

# The named sources of a classical cell: those of the tree the calc spec
# points at, when it is on disk and names some, else those of the tree packed
# in the run package of the cell under the contract's run directory, which is
# the copy usually missing, since extraction runs on the compute host and
# only the outputs come back. Without named sources it warns with what it
# looked for and did not find, and returns NULL.
.resolveNamedSources <- function(runDir, mode, modelID, siteID, VS30, csvSourceIds, ssmDir = NULL, ssmFile = NULL) {
  if (!is.null(ssmDir) && nzchar(ssmDir) && !is.null(ssmFile) && nzchar(ssmFile)) {
    Tree <- file.path(path.expand(ssmDir), ssmFile)
    OUT <- if (file.exists(Tree)) selectNamedSources(Tree, csvSourceIds) else character()
    if (length(OUT)) return(OUT)
  }
  Cell <- paste(modelID, siteID, VS30, sep = "/")
  Package <- file.path(runDir, mode, modelID, sprintf("%s.%s.%s.zip", modelID, siteID, VS30))
  if (!file.exists(Package)) {
    warning("No named sources for ", Cell, ": the run package ", Package, " does not exist", call. = FALSE)
    return(NULL)
  }
  Members <- utils::unzip(Package, list = TRUE)$Name
  Tree <- Members[grepl("^ssmLT", Members)]
  if (!length(Tree)) {
    warning("No named sources for ", Cell, ": the run package ", Package, " holds no ssmLT tree", call. = FALSE)
    return(NULL)
  }
  DIR <- tempfile("esteva.aeps.ssm.")
  dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(DIR, recursive = TRUE, force = TRUE), add = TRUE)
  utils::unzip(Package, files = Tree[1L], exdir = DIR, junkpaths = TRUE)
  Tree <- file.path(DIR, basename(Tree[1L]))
  Models <- intersect(.listTreeModels(Tree), Members)
  if (length(Models)) utils::unzip(Package, files = Models, exdir = DIR)
  OUT <- selectNamedSources(Tree, csvSourceIds)
  if (!length(OUT)) {
    warning("No named sources for ", Cell, ": no model file of the tree in ", Package, " holds between 1 and ",
            MAXSOURCES, " contributing sources", call. = FALSE)
    return(NULL)
  }
  OUT
}

COLS.AEPS <- c("ID", "siteID", "providerID", "lon", "lat", "depth", "imt", "Tn",
               "Sa", "POE", "AEP", "TR", "p", "ITo", "Vref", "Vs30")

# The AEPSTable leaves of the uhs tree as the global AEPSTable. rbindlist
# drops the attributes of the leaves, so the selection of every leaf is
# carried forward: when a leaf was truncated, the global table says so too.
.assembleAEPSTable <- function(uhsDir, built) {
  Planned <- as.character(names(built))
  if (!dir.exists(uhsDir) && !length(Planned)) stop("UHS_DIR not found: ", uhsDir)
  FILES <- .listVs30Tables(uhsDir, "AEPSTable.Rds", Planned)
  if (!length(FILES)) stop("No AEPSTable.Rds files found under ", uhsDir)
  LIST <- lapply(FILES, .readLeaf, cols = COLS.AEPS, built = built)
  Selection <- unique(unlist(lapply(LIST, function(x) {
    AUX <- attr(x, "oqt")
    if (is.null(AUX$selection)) "UNKNOWN (cell written before the product contract)" else AUX$selection
  })))
  list(tables = list(AEPSTable = rbindlist(LIST, use.names = TRUE)),
       metas = list(AEPSTable = .buildAEPSMetadata(producer = "saep / aggregateAEPS.R", selection = Selection,
                                                   inputs = sprintf("%d per-cell AEPSTable.Rds under %s",
                                                                    length(FILES), uhsDir))))
}
