# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The uhs step: every selected <path.uhs>/<model>/<site> that holds the rock
# mixture of aep composes each of its direct velocity leaves into a
# three-branch leaf under <site>.site; then the composed leaves of the whole
# uhs tree, each checked against its direct leaf, become the global UHSTable,
# their rock mixtures the global UHSRock and the AEP leaves the global
# AEPTable. `VS30` does not select the velocities.
.planUHS <- function(contract, selection, built) {
  Planned <- as.character(names(built))
  Rocks <- .listSiteTables(contract$uhsDir, "UHSRock.Rds", Planned)
  if (!dir.exists(contract$uhsDir) && !length(Rocks)) stop("Directory not found: ", contract$uhsDir)
  Model <- basename(dirname(dirname(Rocks)))
  Site <- basename(dirname(Rocks))
  Rocks <- Rocks[(!length(selection$modelID) | Model %in% selection$modelID) &
                   (!length(selection$siteID) | Site %in% selection$siteID)]
  if (!length(Rocks)) stop("No (model, site) cells with UHSRock found under ", contract$uhsDir)
  Cells <- lapply(Rocks, function(FILE) {
    DIR <- dirname(FILE)
    Velocity <- union(basename(list.dirs(DIR, recursive = FALSE)),
                      basename(dirname(Planned[dirname(dirname(Planned)) == DIR])))
    Velocity <- Velocity[grepl(VS30PATTERN, Velocity)]
    list(model = basename(dirname(DIR)), site = basename(DIR), path = DIR,
         values = as.character(sort(unique(as.numeric(Velocity)))))
  })
  Destinations <- rbindlist(lapply(seq_along(Cells), function(i) {
    Cell <- Cells[[i]]
    Site <- paste0(Cell$site, ".site")
    .buildDestinations("uhs", i, Cell$model, Site, Cell$values, "UHSTable",
                       file.path(contract$uhsDir, Cell$model, Site, Cell$values), contract$root, entry = Cell$values)
  }))
  Destinations <- rbind(Destinations, .buildDestinations("uhs", 0L, NA_character_, NA_character_, NA_character_,
                                                         c("UHSTable", "UHSRock", "AEPTable"), contract$dataDir,
                                                         contract$root))
  OQWeight <- contract$oqWeight
  list(step = "uhs", cells = Cells, destinations = Destinations,
       produce = function(cell, built) .produceUHSTables(cell, OQWeight = OQWeight, built = built),
       assemble = function(built) .assembleUHSTables(contract$uhsDir, sites = selection$siteID, built = built))
}

# The composed leaves of one model and site: buildUHSTable() of the rock
# mixture and the direct leaf of every velocity, which must include the
# reference velocity.
.produceUHSTables <- function(cell, OQWeight, built) {
  if (!format(VREF) %in% cell$values) {
    stop("VS30=", format(VREF), " missing under ", cell$path, "; required as Vref for site amplification")
  }
  Rock <- .readDestination(file.path(cell$path, "UHSRock.Rds"), built)
  Tables <- lapply(setNames(nm = cell$values), function(Velocity) {
    FILE <- file.path(cell$path, Velocity, "UHSTable.Rds")
    Direct <- .readDestination(FILE, built)
    if (is.null(Direct)) stop("Missing direct UHSTable: ", FILE)
    buildUHSTable(Rock, Direct, modelID = cell$model, siteID = cell$site, VS30 = as.numeric(Velocity),
                  OQWeight = OQWeight)$UHSTable
  })
  list(tables = Tables, metas = list())
}

# The composed and direct UHS leaves of the uhs tree, and the rock references
# of their sites, as the global UHSTable and UHSRock; the composed OpenQuake
# branch must reproduce its direct leaf exactly. With a site selection, every
# selected site must have composed leaves. The AEP leaves become the global
# AEPTable, as in the aep step.
.assembleUHSTables <- function(uhsDir, sites, built) {
  Planned <- as.character(names(built))
  if (!dir.exists(uhsDir) && !length(Planned)) stop("UHS_DIR not found: ", uhsDir)
  FILES <- .listVs30Tables(uhsDir, "UHSTable.Rds", Planned, suffix = ".site")
  if (!length(FILES)) stop("No composed UHSTable.Rds files found under ", uhsDir)
  LIST <- lapply(FILES, function(path) {
    tryCatch(.readLeaf(path, cols = COLS.UHS, built = built), error = function(e) {
      stop("Invalid composed UHSTable: ", path, call. = FALSE)
    })
  })
  UHSTable <- rbindlist(LIST, use.names = TRUE)
  .checkUHSProduct(DT = UHSTable)
  UHSTable[, p := .normalizeProbability(p, "UHSTable$p")]
  SiteDirs <- sub("[.]site$", "", dirname(dirname(FILES)))
  FILES.DIRECT <- file.path(SiteDirs, basename(dirname(FILES)), "UHSTable.Rds")
  LIST <- lapply(FILES.DIRECT, function(path) .readLeaf(path, cols = COLS.UHS.direct, built = built))
  for (i in seq_along(LIST)) {
    .checkUHSDirect(DT = LIST[[i]], name = paste0("Direct UHSTable: ", FILES.DIRECT[[i]]))
  }
  Direct <- rbindlist(LIST, use.names = TRUE)
  Direct[, `:=`(modelID = ID, p = .normalizeProbability(p, "Direct UHSTable$p"))]
  COMPARE.KEY <- c("modelID", "siteID", "Vs30", "TR", "Tn", "p")
  OQ <- UHSTable[branch == "oq-direct", .(modelID, siteID, Vs30, TR, Tn, p, Sa, SaF, AF, Vref, muLn, sigmaLn)]
  Reference <- Direct[, .(modelID, siteID, Vs30, TR, Tn, p, Sa, SaF, AF, Vref, muLn, sigmaLn)]
  if (nrow(fsetdiff(OQ[, ..COMPARE.KEY], Reference[, ..COMPARE.KEY])) ||
      nrow(fsetdiff(Reference[, ..COMPARE.KEY], OQ[, ..COMPARE.KEY]))) {
    stop("Composed OpenQuake branch differs from direct intermediate keys")
  }
  AUX <- merge(OQ, Reference, by = COMPARE.KEY, suffixes = c(".product", ".direct"), sort = FALSE)
  if (AUX[, any(
    abs(Sa.product - Sa.direct) > 1e-12 * pmax(1, abs(Sa.direct)) |
      abs(SaF.product - SaF.direct) > 1e-12 * pmax(1, abs(SaF.direct)) |
      Vref.product != Vref.direct |
      muLn.product != muLn.direct |
      sigmaLn.product != sigmaLn.direct |
      !is.na(AF.product) | !is.na(AF.direct)
  )]) {
    stop("Composed OpenQuake branch differs from direct intermediate values")
  }
  FILES.ROCK <- file.path(unique(SiteDirs), "UHSRock.Rds")
  UHSRock <- rbindlist(lapply(FILES.ROCK, function(path) .readLeaf(path, cols = COLS.UHS.rock, built = built)),
                       use.names = TRUE)
  .checkUHSRock(DT = UHSRock)
  Missing <- setdiff(sites, unique(UHSTable$siteID))
  if (length(Missing)) stop("No composed UHS products found for requested site(s): ", paste(Missing, collapse = ", "))
  .checkUHSReference(product = UHSTable, rock = UHSRock)
  setorder(UHSTable, modelID, siteID, Vs30, branch, TR, Tn, p)
  setorder(UHSRock, ID, siteID, TR, Tn, k)
  list(tables = list(UHSTable = UHSTable, UHSRock = UHSRock, AEPTable = .assembleAEPTable(uhsDir, built)))
}
