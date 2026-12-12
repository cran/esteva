# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The srmw step: every selected classical cell with a dedicated
# source-disaggregation export becomes its SRMwTable leaf; then, when every
# cell was produced, the leaves of the cells of the run become the global
# SRMwTable: with a selection they replace their own rows of the existing
# global, without one they are the global.
.planSRMw <- function(contract, selection, built) {
  DIR <- file.path(contract$outputDir, "classical")
  Cells <- if (dir.exists(DIR)) .listVs30Cells(DIR, selection$modelID, selection$siteID,
                                              selection$VS30, pattern = "^disagg_by_source[.].*[.]zip$") else list()
  # Include declared cells even before extract creates their directories, so
  # missing SRMw input is reported by the cell producer, not hidden by a glob.
  Packages <- list.files(file.path(contract$dirs[["run"]], "classical"), pattern = "[.]zip$", recursive = TRUE, full.names = TRUE)
  for (FILE in Packages) {
    Tokens <- strsplit(sub("[.]zip$", "", basename(FILE)), ".", fixed = TRUE)[[1L]]
    if (length(Tokens) != 3L) next
    if (length(selection$modelID) && !Tokens[[1L]] %in% selection$modelID) next
    if (length(selection$siteID) && !Tokens[[2L]] %in% selection$siteID) next
    if (length(selection$VS30) && !Tokens[[3L]] %in% selection$VS30) next
    if (!"sourceDisagg.json" %in% utils::unzip(FILE, list = TRUE)$Name) next
    Path <- file.path(DIR, Tokens[[1L]], Tokens[[2L]], Tokens[[3L]])
    .checkCellDirectory(Path, Tokens[[1L]], Tokens[[2L]], Tokens[[3L]])
    i <- match(Path, vapply(Cells, `[[`, "", "path"))
    if (is.na(i)) {
      i <- length(Cells) + 1L
      Cells[[i]] <- list(model = Tokens[[1L]], site = Tokens[[2L]], vs30 = Tokens[[3L]], path = Path)
    }
    Cells[[i]]$package <- FILE
  }
  if (!length(Cells)) {
    .inform("moduleNote", "srmw: no selected SRMw packages or exports", operation = "process", phase = "srmw")
    return(NULL)
  }
  Destinations <- rbindlist(lapply(seq_along(Cells), function(i) {
    .buildDestinations("srmw", i, Cells[[i]]$model, Cells[[i]]$site, Cells[[i]]$vs30, "SRMwTable",
                       file.path(contract$uhsDir, Cells[[i]]$model, Cells[[i]]$site, Cells[[i]]$vs30), contract$root)
  }))
  Global <- .buildDestinations("srmw", 0L, NA_character_, NA_character_, NA_character_, "SRMwTable",
                               contract$dataDir, contract$root)
  Partial <- length(c(selection$modelID, selection$siteID, selection$VS30)) > 0L
  list(step = "srmw", cells = Cells, destinations = rbind(Destinations, Global),
       produce = function(cell, built) .produceSRMwCell(cell),
       assemble = function(built) {
         list(tables = list(SRMwTable = .assembleSRMwTable(Destinations, Global$file, Partial, built)))
       })
}

# The SRMwTable leaf of one classical cell: its single canonical
# source-disaggregation archive, read by readSRMw().
.produceSRMwCell <- function(cell) {
  Archives <- sort(list.files(cell$path, pattern = "^disagg_by_source[.].*[.]zip$", full.names = TRUE))
  Expected <- .locateCellExport(cell, "disagg_by_source")
  if (length(Archives) != 1L || !identical(basename(Archives), basename(Expected))) {
    stop("Expected exactly one canonical source-disaggregation archive: ", Expected)
  }
  ChildID <- NULL
  if (!is.null(cell$package)) {
    # Automatic SRMw must belong to the packed generation. Legacy manual
    # exports without a requesting package retain the reader-only contract.
    Proof <- .readJSON(file.path(cell$path, ".oqt-remote.json"))
    Description <- grep("^description[[:space:]]*=", readLines(unz(cell$package, "job.ini"), warn = FALSE), value = TRUE)
    Signature <- regmatches(Description, regexpr("OQT_SIG=[0-9a-f]{16}", Description))
    ChildID <- Proof[["producer"]][["sourceDisagg"]][["calc_id"]]
    Hash <- Proof[["files"]][[basename(Expected)]]
    if (length(Signature) != 1L || !identical(Signature, paste0("OQT_SIG=", Proof[["oqt_sig"]])) ||
        is.null(ChildID) || is.null(Hash) || !identical(Hash, digest::digest(Expected, algo = "sha256", file = TRUE))) {
      stop("SRMw export does not belong to the current package generation: ", cell$package)
    }
  }
  Table <- readSRMw(archive = Archives[[1L]], modelID = cell$model, siteID = cell$site, VS30 = cell$vs30)
  if (!is.null(ChildID) && !identical(unique(Table$calcID), as.character(ChildID))) {
    stop("SRMw export calcID differs from its child receipt: ", Expected)
  }
  list(tables = list(SRMwTable = Table), metas = list())
}

# The key of a cell of SRMwTable: its model, site and velocity.
.buildSRMwKey <- function(x) {
  paste(x$ID, x$siteID, format(x$Vs30, digits = 17, scientific = FALSE, trim = TRUE), sep = "\r")
}

# The rebuilt leaves, at the cell destinations of the plan, as the global
# SRMwTable: each leaf carries the identity of its directory and together
# they cover the cells; a partial refresh keeps every other cell of the
# existing global.
.assembleSRMwTable <- function(destinations, global, partial, built) {
  Cells <- destinations[, .(ID = modelID, siteID, Vs30 = as.numeric(Vs30), file)]
  LIST <- lapply(seq_len(nrow(Cells)), function(i) {
    Cell <- Cells[i]
    DT <- .readDestination(Cell$file, built)
    if (is.null(DT)) stop("Missing rebuilt SRMwTable: ", Cell$file)
    .checkSRMw(DT, paste0("per-cell SRMwTable: ", Cell$file))
    if (DT[, any(ID != Cell$ID | siteID != Cell$siteID | Vs30 != Cell$Vs30)]) {
      stop("Per-cell SRMwTable identity disagrees with path: ", Cell$file)
    }
    DT
  })
  Rebuilt <- rbindlist(LIST, use.names = TRUE)
  .checkSRMw(Rebuilt, "rebuilt SRMwTable")
  if (!setequal(unique(.buildSRMwKey(Rebuilt)), .buildSRMwKey(Cells))) {
    stop("Rebuilt SRMwTable coverage differs from the cells of the step")
  }
  SRMwTable <- Rebuilt
  Existing <- if (partial) .readDestination(global, built)
  if (!is.null(Existing)) {
    .checkSRMw(Existing, paste0("existing global: ", global))
    SRMwTable <- rbindlist(list(Existing[!.buildSRMwKey(Existing) %in% .buildSRMwKey(Cells)], Rebuilt),
                           use.names = TRUE)
  }
  setorder(SRMwTable, ID, siteID, Vs30, imt, sourceID, Mw, Rrup, eps)
  .checkSRMw(SRMwTable, "global SRMwTable")
  SRMwTable
}
