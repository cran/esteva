# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The mce step: every selected scenario cell (a model and a site with its
# extracted velocity cells) becomes the leaves of each velocity, the rock
# reference and mixture of its 760 m/s cell and the site-response leaves of
# each velocity, published as one group; then, when every cell was produced,
# the leaves of the selected sites become the global scenario tables. The
# velocities are those of the extracted cells; `VS30` is not read.
.planMCE <- function(contract, selection, built) {
  Cells <- list()
  for (Cell in .listCells(file.path(contract$outputDir, "scenario"), selection$modelID, selection$siteID)) {
    DIR <- list.files(Cell$path, full.names = TRUE)
    DIR <- DIR[dir.exists(DIR)]
    for (Dir in DIR) .checkCellDirectory(Dir, Cell$model, Cell$site, basename(Dir))
    Cell$values <- basename(DIR)
    if (length(Cell$values)) Cells[[length(Cells) + 1L]] <- Cell
  }
  if (!any(vapply(Cells, function(Cell) format(VREF) %in% Cell$values, logical(1L)))) {
    stop("No matching scenario output cells")
  }
  Destinations <- rbindlist(lapply(seq_along(Cells), function(i) {
    Cell <- Cells[[i]]
    DIR <- file.path(contract$mceDir, Cell$model, Cell$site)
    OUT <- lapply(Cell$values, function(Velocity) {
      Leaves <- .buildDestinations("mce", i, Cell$model, Cell$site, Velocity, MCELEAVES, file.path(DIR, Velocity),
                                   contract$root, entry = paste0(Velocity, "/", MCELEAVES))
      if (Velocity != format(VREF)) return(Leaves)
      rbind(Leaves, .buildDestinations("mce", i, Cell$model, Cell$site, NA_character_, c("UHSRock", "GmmMixture"),
                                       DIR, contract$root))
    })
    Site <- paste0(Cell$site, ".site")
    rbindlist(c(OUT, lapply(Cell$values, function(Target) {
      .buildDestinations("mce", i, Cell$model, Site, Target, c("UHSTable", "ScenarioQuantileTable"),
                         file.path(contract$mceDir, Cell$model, Site, Target), contract$root,
                         entry = paste0(".site/", Target, "/", c("UHSTable", "ScenarioQuantileTable")))
    })))
  }))
  Destinations <- rbind(Destinations, .buildDestinations(
    "mce", 0L, NA_character_, NA_character_, NA_character_,
    c("MCEBranchTable", "ScenarioTable", "MCETable", "ScenarioGMPETable"), contract$dataDir, contract$root))
  list(step = "mce", cells = Cells, destinations = Destinations,
       produce = function(cell, built) .produceMCECell(cell),
       assemble = function(built) {
         .assembleMCETables(contract$mceDir, contract$dataDir, sites = selection$siteID,
                            OQWeight = contract$oqWeight, built = built)
       })
}

# The leaves that buildScenarioTables() gives each extracted velocity cell
# under mce/<model>/<site>/<Vs30>/, in the order the group publishes them.
MCELEAVES <- c("MCEBranchTable", "UHSTable", "ScenarioTable", "GmmMixture", "ScenarioQuantileTable")

# The leaves of one scenario cell. Every velocity cell gives its leaves; the
# 760 m/s cell also the rock reference and the mixture of the site response,
# whose report and nodes at each velocity of the cell are the site-response
# leaves of the cell, with the 760 m/s reference and the identity <model>.site.
.produceMCECell <- function(cell) {
  Rock <- format(VREF)
  if (!Rock %in% cell$values) stop("MCE requires the Vs30=", Rock, " rock cell for ", cell$model, "/", cell$site)
  Tables <- list()
  Metas <- list()
  for (Velocity in cell$values) {
    Leaves <- buildScenarioTables(readScenarioExports(file.path(cell$path, Velocity)), modelID = cell$model,
                                  siteID = cell$site, VS30 = as.numeric(Velocity))
    Tables[paste0(Velocity, "/", MCELEAVES)] <- Leaves[MCELEAVES]
    Metas[[paste0(Velocity, "/ScenarioTable")]] <- .buildScenarioMetadata()
    if (Velocity == Rock) Tables[c("UHSRock", "GmmMixture")] <- Leaves[c("UHSRock", "GmmMixture")]
  }
  ID <- paste0(cell$model, ".site")
  Site <- cell$site
  for (Target in cell$values) {
    Response <- summarizeSiteMixture(Tables$GmmMixture, VS30 = as.numeric(Target), Vref = VREF, nodes = TRUE)
    Velocity <- as.numeric(Target)
    Report <- Response$report[, `:=`(Vs30 = Velocity, Vref = VREF, ID = ID, siteID = Site)]
    Nodes <- Response$nodes[, `:=`(Vs30 = Velocity, Vref = VREF, ID = ID, siteID = Site)]
    Tables[[paste0(".site/", Target, "/UHSTable")]] <- Report[, ..COLS.MCE]
    Tables[[paste0(".site/", Target, "/ScenarioQuantileTable")]] <- Nodes[, ..COLS_SCENARIO_QUANTILE]
  }
  list(tables = Tables, metas = Metas)
}

# Schemas of the scenario leaves that the global tables read, as the mce step
# of esteva reads them, in the column order of the reference products.
COLS.MCEBranch <- c(
  "TRT", "model", "weight", "variant.id", "rup.id", "rup.lon",
  "rup.lat", "rup.dep", "rup.mag", "rup.rake", "rup.strike", "rup.dip",
  "rup.msr", "rup.occurrenceRate", "rup.multiplicity", "rup.repi",
  "rup.rhypo", "rup.rrup", "rup.rjb", "rlz.id", "event.id", "site.id",
  "siteID", "lon", "lat", "Vs30", "site.vs30measured", "site.z1pt0",
  "site.z2pt5", "site.backarc", "IMT", "Tn", "Sa", "Sa.units",
  "sig.inter", "eps.inter", "modelID", "scenarioID", "Vref"
)
COLS.Scenario <- c(
  "ID", "siteID", "TRT", "Mw", "Repi", "Rrup.min", "Rrup.max",
  "zhyp.min", "zhyp.max", "dip.min", "dip.max", "variants.n", "models.n"
)

# The <mceDir>/<model>/<site>/<Vs30>/<fileName> leaves (with `composed`, also
# those of <site>.site) of the selected sites, every site without a selection,
# whose directories keep the cell name rule, on disk or among the `planned`
# files a dry run built, in the order of the full paths of their velocity
# directories, as in the reference products.
.listMCELeaves <- function(mceDir, fileName, sites, composed, planned) {
  mceDir <- .normalizeSeparators(mceDir)
  planned <- .normalizeSeparators(planned)
  SiteDirs <- unlist(lapply(list.dirs(mceDir, recursive = FALSE, full.names = TRUE), list.dirs, recursive = FALSE,
                            full.names = TRUE), use.names = FALSE)
  FILES <- file.path(unlist(lapply(SiteDirs, list.dirs, recursive = FALSE, full.names = TRUE), use.names = FALSE),
                     fileName)
  FILES <- union(FILES[file.exists(FILES)],
                 planned[basename(planned) == fileName & dirname(dirname(dirname(dirname(planned)))) == mceDir])
  Model <- basename(dirname(dirname(dirname(FILES))))
  Site <- basename(dirname(dirname(FILES)))
  Velocity <- basename(dirname(FILES))
  OK <- .isCellDirectory(Model, Site, Velocity)
  if (composed) OK <- OK | (endsWith(Site, ".site") & .isCellDirectory(Model, sub("[.]site$", "", Site), Velocity))
  if (length(sites)) OK <- OK & sub("[.]site$", "", Site) %in% sites
  FILES <- FILES[OK]
  FILES[order(dirname(FILES))]
}

# The scenario leaves of the selected sites as the global MCEBranchTable,
# ScenarioTable, MCETable and ScenarioGMPETable. Under a site selection the
# rebuilt sites replace their rows in the existing globals; every requested
# site must have been rebuilt, or the assembly stops before any write.
.assembleMCETables <- function(mceDir, dataDir, sites, OQWeight, built) {
  Planned <- as.character(names(built))
  if (!dir.exists(mceDir) && !length(Planned)) stop("MCE_DIR not found: ", mceDir)
  readLeaves <- function(fileName, cols, composed = FALSE) {
    FILES <- .listMCELeaves(mceDir, fileName, sites, composed, Planned)
    if (!length(FILES)) stop("No ", fileName, " files found")
    rbindlist(lapply(FILES, .readLeaf, cols = cols, built = built), use.names = TRUE)
  }
  coverSites <- function(x, name) {
    Sites <- sort(unique(as.character(x$siteID)))
    if (!length(Sites) || any(is.na(Sites)) || any(!nzchar(Sites))) stop(name, " has invalid siteID coverage")
    Sites
  }
  keepOtherSites <- function(x, path, cols, replaceSites) {
    if (!length(replaceSites)) return(x)
    AUX <- .readLeaf(path, cols = cols, built = built)
    if (is.null(AUX)) return(x)
    rbindlist(list(AUX[!siteID %in% replaceSites], x), use.names = TRUE)
  }
  Branch <- readLeaves("MCEBranchTable.Rds", COLS.MCEBranch)
  Scenario <- unique(readLeaves("ScenarioTable.Rds", COLS.Scenario))
  Gmm <- Scenario[, {
    FILE <- file.path(mceDir, ID, siteID, format(VREF), "GmmMixture.Rds")
    Mixture <- .readDestination(FILE, built)
    if (is.null(Mixture)) stop("Missing ", FILE)
    summarizeGMMSpectra(Mixture)
  }, by = .(ID, siteID, TRT)]
  Gmm[, `:=`(Vs30 = VREF, Vref = VREF)]
  Spectra <- readLeaves("UHSTable.Rds", COLS.MCE, composed = TRUE)
  Quantiles <- readLeaves("ScenarioQuantileTable.Rds", COLS_SCENARIO_QUANTILE, composed = TRUE)
  Coverage <- list(MCEBranchTable = coverSites(Branch, "MCEBranchTable"),
                   ScenarioTable = coverSites(Scenario, "ScenarioTable"),
                   UHSTable = coverSites(Spectra, "UHSTable"),
                   ScenarioQuantileTable = coverSites(Quantiles, "ScenarioQuantileTable"))
  RebuiltSites <- Coverage[[1L]]
  if (any(!vapply(Coverage, identical, logical(1L), y = RebuiltSites))) {
    stop("MCE product site coverage differs: ",
         paste(names(Coverage), vapply(Coverage, paste, "", collapse = ","), sep = "=", collapse = "; "))
  }
  MissingSites <- setdiff(sort(unique(sites)), RebuiltSites)
  if (length(MissingSites)) stop("Requested MCE sites were not rebuilt: ", paste(MissingSites, collapse = ","))
  ReplaceSites <- if (length(sites)) RebuiltSites else character()
  MCETable <- buildMCETable(spectra = Spectra, quantiles = Quantiles, scenario = Scenario, OQWeight = OQWeight)
  Branch <- keepOtherSites(Branch, file.path(dataDir, "MCEBranchTable.Rds"), COLS.MCEBranch, ReplaceSites)
  Scenario <- keepOtherSites(Scenario, file.path(dataDir, "ScenarioTable.Rds"), COLS.Scenario, ReplaceSites)
  Gmm <- keepOtherSites(Gmm, file.path(dataDir, "ScenarioGMPETable.Rds"), names(Gmm), ReplaceSites)
  MCETable <- keepOtherSites(MCETable, file.path(dataDir, "MCETable.Rds"), COLS.MCE, ReplaceSites)
  setorder(Branch, scenarioID, siteID, Tn, event.id)
  setorder(Scenario, ID, siteID)
  setorder(Gmm, ID, siteID, model, Tn, p)
  setorder(MCETable, ID, siteID, Vs30, Tn, p)
  if (anyDuplicated(Scenario[, .(ID, siteID)])) stop("ScenarioTable key is not unique")
  if (anyDuplicated(Gmm[, .(ID, siteID, model, Tn, p)]) ||
      !fsetequal(unique(Scenario[, .(ID, siteID, TRT)]), unique(Gmm[, .(ID, siteID, TRT)]))) {
    stop("ScenarioGMPETable keys or scenario coverage differ")
  }
  .checkScenarioGrid(scenario = Scenario, spectra = MCETable[ID != "MCE"])
  .checkMCE(MCETable)
  list(tables = list(MCEBranchTable = Branch, ScenarioTable = Scenario, MCETable = MCETable, ScenarioGMPETable = Gmm),
       metas = list(ScenarioTable = .buildScenarioMetadata(),
                    ScenarioGMPETable = .buildTableMetadata(
                      producer = "mce",
                      units = c(Tn = "s", Sa = "g", Vs30 = "m/s", Vref = "m/s"),
                      keyRule = "ID,siteID,model,Tn,p",
                      selection = list(Vs30 = VREF, model = "median over rupture variants",
                                       ensemble = "analytic weighted mixture"))))
}
