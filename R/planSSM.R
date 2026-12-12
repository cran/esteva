# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The ssm step: every selected classical recipe, whose source model is
# indexed with hazardlib against the selected sites, becomes the SSMTable
# leaf of each site; then the leaves of <path.data>/ssm become the global
# SSMTable. The index runs without an engine calculation -- it reads the
# source model the recipe already points at -- so the table is available
# before anything has been packed or run, which is when it is useful for
# deciding which scenarios to postulate.
.planSSM <- function(contract, selection, built) {
  if (!dir.exists(contract$sitesDir)) stop("Sites directory not found: ", contract$sitesDir)
  FILES <- .listCalculationFiles(file.path(contract$calcsDir, "classical"), selection$modelID)
  Sites <- .readSSMSites(contract$sitesDir, selection$siteID)
  Cells <- lapply(FILES, function(FILE) list(model = sub("[.]json$", "", basename(FILE)), path = FILE))
  SSMDir <- file.path(contract$dataDir, "ssm")
  Destinations <- rbindlist(lapply(seq_along(Cells), function(i) {
    Model <- Cells[[i]]$model
    for (Site in Sites$siteID) .checkCellDirectory(file.path(SSMDir, Model, Site), Model, Site)
    .buildDestinations("ssm", i, Model, Sites$siteID, NA_character_, "SSMTable", file.path(SSMDir, Model, Sites$siteID),
                       contract$root, entry = Sites$siteID)
  }))
  Destinations <- rbind(Destinations, .buildDestinations("ssm", 0L, NA_character_, NA_character_, NA_character_,
                                                         "SSMTable", contract$dataDir, contract$root))
  list(step = "ssm", cells = Cells, destinations = Destinations,
       produce = function(cell, built) .produceSSMTables(cell$path, sites = Sites),
       assemble = function(built) .assembleSSMTable(SSMDir, built))
}

# The selected site specs of the project: the declared identity must agree
# with the file name, and lon/lat are required for the source distances.
.readSSMSites <- function(sitesDir, sites) {
  FILES <- list.files(sitesDir, pattern = "[.]json$", full.names = TRUE)
  if (length(sites)) FILES <- FILES[sub("[.]json$", "", basename(FILES)) %in% sites]
  if (!length(FILES)) stop("No matching site JSON under ", sitesDir)
  rbindlist(lapply(FILES, function(path) {
    Site <- jsonlite::fromJSON(path, simplifyVector = TRUE)
    SiteID <- sub("[.]json$", "", basename(path))
    if (!is.null(Site$siteID) && !identical(as.character(Site$siteID), SiteID)) {
      stop("Site identity does not match its JSON path: ", path)
    }
    if (is.null(Site$lon) || is.null(Site$lat)) {
      stop("Site ", SiteID, " has no lon/lat: ", path)
    }
    data.table(siteID = SiteID, lon = as.numeric(Site$lon), lat = as.numeric(Site$lat))
  }))
}

# The SSMTable leaves of one classical recipe, one per site, with the oqt
# attribute that names the interpreter of hazardlib as the engine.
.produceSSMTables <- function(calc, sites) {
  Recipe <- jsonlite::fromJSON(calc, simplifyVector = TRUE)
  ModelID <- sub("[.]json$", "", basename(calc))
  if (!is.null(Recipe[["modelID"]]) && !identical(as.character(Recipe[["modelID"]]), ModelID)) {
    stop("Model identity does not match its JSON path: ", calc)
  }
  if (is.null(Recipe[["ssmDir"]]) || is.null(Recipe[["ssmFile"]])) stop("Calc spec has no ssmDir/ssmFile: ", calc)
  DIR <- path.expand(Recipe[["ssmDir"]])
  if (!dir.exists(DIR)) stop("ssmDir does not exist: ", DIR)
  Python <- .resolveHazardlibPython()
  Index <- indexSourceModel(file.path(DIR, Recipe[["ssmFile"]]), sites)
  Meta <- .buildTableMetadata(
    producer = "ssm / runSSM.R",
    units = c(Rjb = "km", Rrup = "km", usd = "km", lsd = "km",
              meanHypoDepth = "km", midSeismoDepth = "km",
              traceLength = "km", downDipWidth = "km",
              seismoThickness = "km", dip = "deg", rake = "deg",
              maxMag = "Mw", minMag = "Mw",
              totalRate = "1/year (sum over MFD bins)", nMagBins = "count",
              lonMin = "deg E", lonMax = "deg E",
              latMin = "deg N", latMax = "deg N"),
    keyRule = paste("providerID normalized as in runAEPS.R so SSMTable joins",
                    "AEPSTable on (ID, siteID, providerID); SRMwTable keeps",
                    "the raw sourceID and needs consumer-side normalization"),
    selection = paste("complete: every source in the model, no distance cut",
                      "and no ranking truncation"),
    engine = Python,
    inputs = c(basename(Recipe[["ssmFile"]]), "1 sites")
  )
  Tables <- lapply(setNames(nm = sites$siteID), function(Site) {
    buildSSMTable(sources = Index$sources, distances = Index$distances, modelID = ModelID, siteID = Site)
  })
  list(tables = Tables, metas = lapply(Tables, function(x) Meta))
}

# The validated site leaves <path.data>/ssm/<model>/<site>/SSMTable.Rds whose
# directories keep the cell name rule, in the order of their paths, as the
# global SSMTable, with the oqt attribute of the last leaf under the producer
# of the global.
.assembleSSMTable <- function(ssmDir, built) {
  FILES <- sort(.listSiteTables(ssmDir, "SSMTable.Rds", as.character(names(built))))
  if (!length(FILES)) stop("No SSM site products under ", ssmDir)
  LIST <- lapply(FILES, function(path) {
    DT <- .readDestination(path, built)
    .checkSSM(DT)
    if (!nrow(DT) || !all(DT$ID == basename(dirname(dirname(path))) & DT$siteID == basename(dirname(path)))) {
      stop("SSM product identity does not match its path: ", path)
    }
    DT
  })
  OUT <- rbindlist(LIST, use.names = TRUE)
  setorderv(OUT, c("ID", "siteID", "Rrup"), na.last = TRUE)
  .checkSSM(OUT)
  Meta <- attr(LIST[[length(LIST)]], "oqt")
  if (!is.null(Meta)) {
    Meta <- .buildTableMetadata(producer = "ssm / aggregateSSM.R", units = Meta$units, keyRule = Meta$keyRule,
                                selection = Meta$selection, engine = Meta$engine, inputs = FILES)
  }
  list(tables = list(SSMTable = OUT), metas = list(SSMTable = Meta))
}
