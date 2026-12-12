# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The rmw step: every selected disaggregation cell becomes its RMwTable leaf;
# then the leaves of the whole disagg tree become the global RMwTable. A cell
# holds the export of its whole calculation or the exports of its parts,
# each of which must hold its own.
.planRMw <- function(contract, selection, built) {
  Cells <- .listCells(file.path(contract$outputDir, "disaggregation"), selection$modelID, selection$siteID)
  if (!length(Cells)) stop("No matching disagg output cells", call. = FALSE)
  Cells <- lapply(Cells, function(Cell) c(Cell, list(parts = .listDisaggregationParts(Cell$path))))
  Exports <- unlist(lapply(Cells, function(Cell) {
    if (length(Cell$parts)) lapply(Cell$parts, function(DIR) list(path = DIR)) else list(Cell)
  }), recursive = FALSE)
  .requireExport(Exports, "rmw", "Mag_Dist", "disagg_mag_dist.*.zip")
  Destinations <- rbindlist(lapply(seq_along(Cells), function(i) {
    .buildDestinations("rmw", i, Cells[[i]]$model, Cells[[i]]$site, NA_character_, "RMwTable",
                       file.path(contract$disaggDir, Cells[[i]]$model, Cells[[i]]$site), contract$root)
  }))
  Destinations <- rbind(Destinations, .buildDestinations("rmw", 0L, NA_character_, NA_character_, NA_character_,
                                                         "RMwTable", contract$dataDir, contract$root))
  TR <- contract$returnPeriods
  list(step = "rmw", cells = Cells, destinations = Destinations,
       produce = function(cell, built) .produceRMwCell(cell, TR, calcsDir = contract$calcsDir, root = contract$root),
       assemble = function(built) list(tables = list(RMwTable = .assembleRMwTable(contract$disaggDir, built))))
}

# The RMwTable leaf of one disaggregation cell. The export of a whole
# calculation is read with the investigation time it declares; the parts of
# a disaggregation, with the probabilities, investigation time and velocity
# of its recipe <calcsDir>/disaggregation/<modelID>.json, which they must
# cover exactly. The cell is computed at the reference velocity, which
# RMwTable stores as an integer.
.produceRMwCell <- function(cell, TR, calcsDir, root) {
  if (length(cell$parts)) {
    Calc <- readCalculationSpecification(file.path(calcsDir, "disaggregation", paste0(cell$model, ".json")))$spec
    Policy <- .readITPolicy(Calc, .resolvePath(Calc$ssmDir, root))
    IT <- Policy$investigation_time
    Disaggregation <- .readDisaggregationParts(cell$parts, POEs = .partitionPOEs(Policy), IT = IT,
                                               VS30 = .selectDisaggregationVs30(Calc))
  } else {
    IT <- .readInvestigationTime(cell$path)
    Disaggregation <- readDisaggregation(cell$path, IT = IT)
  }
  RMwTable <- buildRMwTable(Disaggregation, IT = IT, modelID = cell$model, siteID = cell$site, VS30 = as.integer(VREF),
                            TR = TR)
  list(tables = list(RMwTable = RMwTable), metas = list())
}

# The parts of a disaggregation cell, <cell>/<POE>, named by their
# probabilities; none when the cell holds the export of a whole calculation.
# A cell that holds both stops.
.listDisaggregationParts <- function(path) {
  DIR <- list.files(path, full.names = TRUE)
  Parts <- DIR[dir.exists(DIR)]
  Whole <- grep("^disagg_mag_dist[.].*[.]zip$", basename(DIR), value = TRUE)
  if (length(Parts) && length(Whole)) {
    stop(path, " holds the export of a whole disaggregation (", paste(Whole, collapse = ", "), ") and parts (",
         paste(basename(Parts), collapse = ", "), ")", call. = FALSE)
  }
  stats::setNames(Parts, basename(Parts))
}

COLS.RMw <- c("imt", "Mw", "R", "Tn", "IT", "SID", "Vs30", "SM", "TR", "p", "ID", "siteID")

# The RMwTable leaves of the disagg tree as the global RMwTable. `built`
# holds, by destination, the leaves a dry run built, read in place of the
# tree. p is a contribution normalized within each hazard level: every sum is
# finite, not negative, and one unless the level holds only zeros, so the raw
# engine scale never reaches the global table.
.assembleRMwTable <- function(disaggDir, built) {
  Planned <- as.character(names(built))
  if (!dir.exists(disaggDir) && !length(Planned)) stop("DISAGG_DIR not found: ", disaggDir)
  FILES <- .listSiteTables(disaggDir, "RMwTable.Rds", Planned)
  if (!length(FILES)) stop("No RMwTable.Rds files found under ", disaggDir)
  RMwTable <- rbindlist(lapply(FILES, .readLeaf, cols = COLS.RMw, built = built), use.names = TRUE)
  AUX <- RMwTable[, .(s = sum(p)), by = .(ID, siteID, Vs30, Tn, TR)]
  AUX <- AUX[!is.finite(s) | s < 0 | (s > 0 & abs(s - 1) > 1e-6)]
  if (nrow(AUX)) {
    stop("RMwTable p is not a normalized contribution (sum(p) != 1) in ", nrow(AUX),
         " (ID, siteID, Vs30, Tn, TR) groups: ", AUX[, paste(ID, siteID, Vs30, Tn, TR, sep = "/", collapse = ", ")])
  }
  RMwTable
}
