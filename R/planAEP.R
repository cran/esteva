# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The aep step: every selected classical cell becomes its direct leaves, and
# the rock cell also its rock mixture; then the AEP leaves of the whole uhs
# tree become the global AEPTable.
.planAEP <- function(contract, selection, built) {
  Cells <- .listVs30Cells(file.path(contract$outputDir, "classical"), selection$modelID, selection$siteID,
                          selection$VS30)
  if (!length(Cells)) stop("No matching output cells found for aep", call. = FALSE)
  .requireExport(Cells, "aep", "hazard_curves", "hazard_curves.*.zip")
  Destinations <- rbindlist(lapply(seq_along(Cells), function(i) {
    Cell <- Cells[[i]]
    DIR <- file.path(contract$uhsDir, Cell$model, Cell$site)
    OUT <- .buildDestinations("aep", i, Cell$model, Cell$site, Cell$vs30, c("UHSTable", "AEPTable"),
                              file.path(DIR, Cell$vs30), contract$root)
    if (!.isReferenceVs30(as.numeric(Cell$vs30), VREF)) return(OUT)
    rbind(OUT, .buildDestinations("aep", i, Cell$model, Cell$site, NA_character_, "UHSRock", DIR, contract$root))
  }))
  Destinations <- rbind(Destinations, .buildDestinations("aep", 0L, NA_character_, NA_character_, NA_character_,
                                                         "AEPTable", contract$dataDir, contract$root))
  TR <- contract$returnPeriods
  list(step = "aep", cells = Cells, destinations = Destinations,
       produce = function(cell, built) .produceAEPCell(cell, TR),
       assemble = function(built) list(tables = list(AEPTable = .assembleAEPTable(contract$uhsDir, built))))
}

# The leaves of one classical cell, with the oqt attribute of the rock
# mixture.
.produceAEPCell <- function(cell, TR) {
  Cell <- buildAEPTables(readHazardCurves(cell$path), modelID = cell$model, siteID = cell$site,
                         VS30 = as.numeric(cell$vs30), TR = TR)
  Metas <- list()
  if (!is.null(Cell$UHSRock)) {
    Worst <- Cell$calibration[which.max(fitErr)]
    Metas$UHSRock <- .buildTableMetadata(
      producer = "aep / runAEP.R",
      units = c(Sa = "g", SaF = "g", Tn = "s", TR = "year", Vs30 = "m/s",
                Vref = "m/s", fitErr = "max |q_fit/q_oq - 1| over the seven fractiles"),
      selection = sprintf("max fitErr %.3f at TR=%g Tn=%g", Worst$fitErr, Worst$TR, Worst$Tn)
    )
  }
  list(tables = list(UHSTable = Cell$UHSTable, AEPTable = Cell$AEPTable, UHSRock = Cell$UHSRock), metas = Metas)
}

COLS.AEP <- c("lon", "lat", "depth", "Sa", "POE", "AEP", "TR", "Tn", "p", "ITo",
              "Vref", "Vs30", "ID", "siteID")

# The AEP leaves of the uhs tree, each one checked against the direct UHS
# cell beside it, as the global AEPTable. `built` holds, by destination, the
# leaves a dry run built, read in place of the tree. A leaf without its
# direct cell, raw fractiles and two curves merged into one cell stop the
# assembly.
.assembleAEPTable <- function(uhsDir, built) {
  Planned <- as.character(names(built))
  if (!dir.exists(uhsDir) && !length(Planned)) stop("UHS_DIR not found: ", uhsDir)
  COLS.KEY <- c("ID", "siteID", "Vs30")
  FILES <- .listVs30Tables(uhsDir, "UHSTable.Rds", Planned)
  if (!length(FILES)) stop("No UHSTable.Rds files found under ", uhsDir)
  Reference <- lapply(FILES, function(path) {
    DT <- .readLeaf(path, cols = COLS.UHS.direct, built = built)
    .checkUHSDirect(DT, name = path)
    unique(DT[, ..COLS.KEY])
  })
  FILES <- file.path(dirname(FILES), "AEPTable.Rds")
  Extra <- setdiff(.listVs30Tables(uhsDir, "AEPTable.Rds", Planned), FILES)
  if (length(Extra)) stop("AEP leaves without direct UHS inputs: ", paste(Extra, collapse = ", "))
  LIST <- lapply(FILES, .readLeaf, cols = COLS.AEP, built = built)
  OK <- lengths(LIST) > 0L
  if (!any(OK)) stop("No AEP leaves available under ", uhsDir)
  for (i in which(OK)) {
    DT <- LIST[[i]]
    if (!fsetequal(unique(DT[, ..COLS.KEY]), Reference[[i]])) {
      stop("AEP leaf differs from its direct UHS cell: ", FILES[[i]])
    }
    DT[, p := .normalizeProbability(p, name = "AEPTable$p")]
    if (DT[, any(p != "mean")]) stop("AEPTable contains raw OpenQuake fractiles")
  }
  AEPTable <- rbindlist(LIST[OK], use.names = TRUE)
  DT <- AEPTable[, .(N = .N, U = uniqueN(Sa)), by = c(COLS.KEY, "p", "Tn")][N != U]
  if (nrow(DT)) {
    stop("AEPTable: ", nrow(DT), " cell/period groups hold duplicated Sa: two hazard curves merged into one")
  }
  AEPTable
}
