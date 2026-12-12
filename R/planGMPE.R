# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The gmpe step: every selected gmpe recipe, in the order of the files,
# replaces the rows of its ID in the global GMPETable, which is published
# after each recipe, so a recipe that fails leaves the rows of the earlier
# ones published.
.planGMPE <- function(contract, selection, built) {
  FILES <- .listCalculationFiles(file.path(contract$calcsDir, "gmpe"), selection$modelID)
  Cells <- lapply(FILES, function(FILE) list(model = sub("[.]json$", "", basename(FILE)), path = FILE))
  Destinations <- rbindlist(lapply(seq_along(Cells), function(i) {
    .buildDestinations("gmpe", i, NA_character_, NA_character_, NA_character_, "GMPETable", contract$dataDir,
                       contract$root)
  }))
  Global <- Destinations$file[[1L]]
  list(step = "gmpe", cells = Cells, destinations = Destinations,
       produce = function(cell, built) .produceGMPETable(cell$path, global = .readDestination(Global, built)),
       assemble = NULL)
}

# The global GMPETable after one recipe: the rows of the grid that hazardlib
# evaluates for the recipe in place of the rows of its ID.
.produceGMPETable <- function(calc, global) {
  Recipe <- jsonlite::fromJSON(calc, simplifyVector = TRUE)
  Rows <- buildGMPETable(grid = evaluateGMMGrid(calc), modelID = Recipe[["modelID"]],
                         TRT = names(Recipe[["TRT"]])[[1L]], VS30 = as.numeric(Recipe[["vs30"]]))
  if (!is.null(global)) {
    AUX <- as.data.table(global)
    Rows <- rbindlist(list(AUX[!ID %in% unique(Rows$ID)], Rows), use.names = TRUE)
  }
  list(tables = list(GMPETable = Rows), metas = list())
}

# Every recipe under one mode directory of the contract's calcs directory,
# optionally restricted to the selected models.
.listCalculationFiles <- function(dir, models) {
  FILES <- list.files(dir, pattern = "[.]json$", full.names = TRUE)
  if (length(models)) FILES <- FILES[sub("[.]json$", "", basename(FILES)) %in% models]
  if (!length(FILES)) stop("No matching calc JSONs under ", dir)
  FILES
}
