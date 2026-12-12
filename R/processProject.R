# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Run the processing steps of a project
#'
#' Reads the project contract, plans the selected steps in their canonical
#' order and publishes their products file by file, returning the record of
#' what it published.
#'
#' @section Project contract:
#' `file` is a JSON object read as data, never evaluated, whose relative
#' paths resolve against `root`. Its keys are `TR.gmdp`, the return periods
#' of the products in years (a number or an array of finite positive
#' numbers, sorted and made unique), `uhsOQWeight`, the weight of the direct
#' OpenQuake branch in the design mixture (a number in \[0, 1\]), and `path`,
#' an object of directories with the keys `run`, `output`, `uhs`, `mce`,
#' `disagg`, `data`, `calcs` and `sites`, each one by default the directory
#' of its name. `TR.gmdp` and `uhsOQWeight` have no default: a selected step
#' that reads one of them (`aep` and `rmw` read `TR.gmdp`, `mce` and `uhs`
#' read `uhsOQWeight`) requires it. Any other key, a value of another type
#' and an invalid value stop the run naming the contract and the key.
#'
#' @section Steps:
#' The steps run in the canonical order `aep`, `saep`, `srmw`, `rmw`, `mce`,
#' `gmpe`, `ssm`, `uhs`, `mcer`, `deq`, whatever the requested order, and a
#' step is planned after the steps before it have published. A failure of
#' `aep`, `saep`, `rmw`, `ssm` or `uhs` stops the run. A failure of `srmw`,
#' `mce`, `gmpe`, `mcer` or `deq` is reported with [message()] as
#' `<step> failed: <message>` and the run goes on, except that `mcer` is
#' skipped when `mce` failed in the same run. Within a step that stops the
#' run, the first cell that fails stops it; within a step that reports, every
#' cell is produced, the cells that fail are reported, the global tables are
#' not assembled and the step fails. A contract, a selection without cells,
#' a missing export that the plan of a step requires and a missing input
#' table stop the run when the step is planned, before it publishes
#' anything. SRMw discovers its requested cells from the signed packages;
#' missing exports fail those cells and allow the later steps to run. With
#' no SRMw packages or exports selected, the step reports that and skips.
#'
#' The directories of a cell follow one rule: a model and a site are
#' identifiers (a letter followed by letters, digits, `_` or `-`) and a
#' velocity is a positive whole number of m/s, as `pack` writes it. A plan
#' stops on a selected cell whose directory breaks the rule, naming it, and
#' the global tables read only the leaves under directories that keep it.
#' `modelID` and `siteID` select the cells of every step that has cells; in
#' `gmpe` and `ssm`, `modelID` selects the recipes, and in `ssm`, `siteID`
#' selects the site specifications. `VS30` selects the velocity cells of
#' `aep`, `saep` and `srmw`; the other steps, `mce` among them, do not read
#' it.
#'
#' `aep`: every selected directory `<path.output>/classical/<modelID>/<siteID>/<Vs30>`
#' must hold a `hazard_curves.*.zip` export. For each one, in the order of the
#' directories, [readHazardCurves()] and [buildAEPTables()] with `TR.gmdp` build
#' its direct leaves, published together under
#' `<path.uhs>/<modelID>/<siteID>/<Vs30>/` as `UHSTable.Rds` and
#' `AEPTable.Rds`; at the reference velocity the rock mixture is published
#' with them as `<path.uhs>/<modelID>/<siteID>/UHSRock.Rds`, with the `oqt`
#' attribute that names its producer, units and largest fit error. Then the
#' `AEPTable.Rds` leaves of the whole `path.uhs` tree, selected or not, each
#' checked against the direct `UHSTable.Rds` of its cell, become
#' `<path.data>/AEPTable.Rds`.
#'
#' `saep`: every selected classical cell that holds a
#' `hazard_curves_by_source.*.zip` export must hold
#' `hazard_curves_by_source.<modelID>.<siteID>.<Vs30>.zip` and
#' `hazard_curves.<modelID>.<siteID>.<Vs30>.zip`. For each one, the
#' investigation time of its exports, the rates of the first
#' `mean_rates_by_src*.csv` of the source-first archive and, when more than
#' 50 sources contribute, the named sources that [selectNamedSources()] finds
#' in the source-model tree that `ssmDir` and `ssmFile` of
#' `<path.calcs>/classical/<modelID>.json` point at or, failing that, in the
#' tree of the package `<path.run>/classical/<modelID>/<modelID>.<siteID>.<Vs30>.zip`,
#' give [buildAEPSTable()] the leaf
#' `<path.uhs>/<modelID>/<siteID>/<Vs30>/AEPSTable.Rds`, with its `oqt`
#' attribute. A missing or unreadable recipe, and a cell without named
#' sources, warn. Then the `AEPSTable.Rds` leaves of the whole `path.uhs`
#' tree become `<path.data>/AEPSTable.Rds`, whose `selection` holds the
#' distinct selections of the leaves.
#'
#' `srmw`: every selected classical cell whose package requests SRMw, or
#' which holds a `disagg_by_source.*.zip` export, must hold exactly one,
#' `disagg_by_source.<modelID>.<siteID>.<Vs30>.zip`. The recipe declares
#' `sourceDisagg.TR` or `sourceDisagg.poe`, IMTs and bin controls. `run`
#' submits its classical parent first; invoked after that completes, it
#' submits the source-disaggregation child using the parent's mean hazard
#' map levels. `extract` publishes the parent's curves and the completed
#' child's disaggregation together. [readSRMw()] builds its leaf
#' `<path.uhs>/<modelID>/<siteID>/<Vs30>/SRMwTable.Rds`. When every cell was
#' produced, the leaves of the cells of the run become
#' `<path.data>/SRMwTable.Rds`: with a selection, they replace their own rows
#' of the existing global table; without one, they are the global table.
#'
#' `rmw`: every selected directory `<path.output>/disaggregation/<modelID>/<siteID>`
#' must hold either the `disagg_mag_dist.*.zip` export of a whole calculation
#' or, as extract publishes the parts of a disaggregation, one directory
#' `<POE>` per part holding its own; `VS30` does not select these cells. A
#' whole export is read by [readDisaggregation()] with the investigation time
#' declared in the header line of its exports, which must be a single value.
#' The parts are read one by one and assembled as the export of the whole
#' calculation only when they cover exactly the probabilities of the recipe
#' `<path.calcs>/disaggregation/<modelID>.json`, the `poes_disagg` of the
#' `IT_*.ini` file of its source model extended by its `poesExtra`, as they
#' are written, and each one exports its own probability at the investigation
#' time of that file, carries the velocity of the recipe in the `VS30s` mark
#' of its receipt `.oqt-remote.json`, and shares the IMTs, members and export
#' header (but the date and checksum of its calculation) of the other parts;
#' otherwise the cell stops naming the part. [buildRMwTable()] with the
#' reference velocity and `TR.gmdp` then builds
#' `<path.disagg>/<modelID>/<siteID>/RMwTable.Rds`. The return periods must
#' lie within the probabilities that the disaggregation exported. Then the
#' `RMwTable.Rds` leaves of the whole
#' `path.disagg` tree, whose contributions must sum to one within each
#' model, site, period and return period (or to zero), become
#' `<path.data>/RMwTable.Rds`.
#'
#' `mce`: the cells are the selected directories
#' `<path.output>/scenario/<modelID>/<siteID>` that hold velocity
#' directories, and one of them at least must hold the reference velocity
#' 760 m/s; a cell without it fails. `VS30` is not read: the velocities of
#' the site response are those of the directories of the cell. For each
#' cell, [readScenarioExports()] and
#' [buildScenarioTables()] build the leaves of every velocity under
#' `<path.mce>/<modelID>/<siteID>/<Vs30>/`, the reference cell also
#' `<path.mce>/<modelID>/<siteID>/UHSRock.Rds` and `GmmMixture.Rds`, and
#' [summarizeSiteMixture()] of the reference mixture builds the leaves of
#' every velocity under `<path.mce>/<modelID>/<siteID>.site/<Vs30>/`; the
#' cell is published whole. When every cell was produced, the leaves of the
#' selected sites (of every site without a site selection) become
#' `MCEBranchTable.Rds`, `ScenarioTable.Rds`, `MCETable.Rds` (with
#' [buildMCETable()] and `uhsOQWeight`) and `ScenarioGMPETable.Rds` (with
#' [summarizeGMMSpectra()]) under `path.data`; with a site selection each
#' global table keeps the rows of the other sites.
#'
#' `gmpe`: for every selected recipe `<path.calcs>/gmpe/<modelID>.json`, in
#' the order of the files, [evaluateGMMGrid()] and [buildGMPETable()] build
#' its rows, which replace the rows of the same `ID` in
#' `<path.data>/GMPETable.Rds`, published after each recipe.
#'
#' `ssm`: `path.sites` must exist. For every selected recipe
#' `<path.calcs>/classical/<modelID>.json`, which must name `ssmDir` and
#' `ssmFile`, [indexSourceModel()] indexes its source model against the
#' selected sites of `path.sites` and [buildSSMTable()] builds the leaf
#' `<path.data>/ssm/<modelID>/<siteID>/SSMTable.Rds` of each site, with its
#' `oqt` attribute. Then the leaves of `<path.data>/ssm` become
#' `<path.data>/SSMTable.Rds`.
#'
#' `uhs`: for every selected `<path.uhs>/<modelID>/<siteID>` that holds a
#' `UHSRock.Rds`, [buildUHSTable()] with `uhsOQWeight` composes each of its
#' direct velocity leaves into
#' `<path.uhs>/<modelID>/<siteID>.site/<Vs30>/UHSTable.Rds`; `VS30` does not
#' select them. Then the composed leaves of the whole `path.uhs` tree, each
#' checked against its direct leaf, become `<path.data>/UHSTable.Rds`, their
#' rock mixtures `<path.data>/UHSRock.Rds`, and the AEP leaves
#' `<path.data>/AEPTable.Rds`, as in `aep`.
#'
#' `mcer`: [buildASCETable()] of the global `UHSTable.Rds`, `MCETable.Rds`
#' and `ScenarioTable.Rds` of `path.data` becomes `<path.data>/ASCETable.Rds`.
#' `deq`: [buildDEQTable()] of the global `UHSTable.Rds` becomes
#' `<path.data>/DEQTable.Rds`. Their inputs must exist when the step is
#' planned.
#'
#' @section Publication:
#' A group is the leaves of one cell, or the global tables of a step; in
#' `gmpe`, the global table published after each recipe. Every file of a
#' group is first written to a temporary file `.<name>.<suffix>` beside its
#' destination, without secondary index, and then each destination is
#' replaced by renaming its temporary file, in the order of the group. Each
#' rename is atomic; the group is not, and nothing is rolled back. The
#' temporary files left are removed when the function exits.
#'
#' An error before the first file is published reaches the caller as it was
#' signaled, without the class `estevaPartialPublication`. An error after it
#' is signaled as a condition of class `estevaPartialPublication` whose
#' message is the original one followed by the number of files already
#' published, and whose fields are `effects` (the record of those files),
#' `failed` (the steps that failed), `stopped` (`TRUE` when the run stopped,
#' `FALSE` when only steps that report failed) and `parent` (the original
#' condition of the first step that failed). A failure inside a cell is
#' signaled as a condition that names the step, the cell and its directory,
#' with the original condition in `parent`.
#'
#' @param file Path of the JSON contract, resolved against `root` when it is
#'   relative.
#' @param root Existing project root.
#' @param steps Names of the steps to run; any other name stops the function
#'   before the contract is read.
#' @param modelID,siteID,VS30 Directory names that select the cells;
#'   `character()` selects every cell.
#' @param dryRun `TRUE` plans the steps and builds in memory, as a run does,
#'   the products of every selected cell and the global tables of every step,
#'   a later step reading what an earlier step built in place of its
#'   destination, so that an input the run would stop on stops the dry run
#'   too; building runs hazardlib in `gmpe` and `ssm` and the site response in
#'   `mce`. It reports with [message()] the contract, the steps and every
#'   destination with its action, and returns without creating a directory or
#'   writing a file in the project.
#' @return Invisibly, the effects record: a data.table with one row per
#'   published file in publication order (with `dryRun`, one per
#'   destination) and the columns `step`, `modelID`, `siteID` and `Vs30` (the
#'   directory names in the path, the site of a composed leaf with its
#'   `.site` suffix, `NA` where the path has no such level), `product`,
#'   `path` (relative to `root` when it begins with the path of `root`),
#'   `action` (`"writes"` when the destination did not exist, `"replaces"`
#'   when it did or an earlier group of the dry run built it) and `rows` (the
#'   rows of the published table; `NA` in a dry run).
#' @export
#' @examples
#' \dontrun{
#' # Requires a project with the OpenQuake exports of its calculations.
#' processProject(root = "AR-M2V4D", steps = c("aep", "rmw"), dryRun = TRUE)
#' processProject(root = "AR-M2V4D", steps = "rmw", siteID = "CFD")
#' }
processProject <- function(file = "esteva.json", root, steps = c("aep", "srmw", "mce", "uhs", "mcer", "deq"),
                           modelID = character(), siteID = character(), VS30 = character(), dryRun = FALSE) {
  if (!is.logical(dryRun) || length(dryRun) != 1L || is.na(dryRun)) stop("dryRun must be TRUE or FALSE", call. = FALSE)
  Selection <- list(modelID = modelID, siteID = siteID, VS30 = VS30)
  for (Name in names(Selection)) {
    if (!is.character(Selection[[Name]]) || anyNA(Selection[[Name]])) {
      stop(Name, " must be a character vector of directory names", call. = FALSE)
    }
  }
  Steps <- .selectSteps(steps)
  Contract <- .readProcessContract(file, root, Steps)
  if (dryRun) .inform("moduleNote", "dry run: ", Contract$file, "\nsteps: ", paste(Steps, collapse = ", "),
                      operation = "process", phase = "plan", path = Contract$file)
  Ledger <- new.env(parent = emptyenv())
  Ledger$effects <- data.table(step = character(), modelID = character(), siteID = character(), Vs30 = character(),
                               product = character(), path = character(), action = character(), rows = integer())
  Ledger$built <- list()
  Failures <- list()
  tryCatch(for (Step in Steps) {
    if (Step == "mcer" && "mce" %in% names(Failures)) {
      .inform("moduleNote", "mcer: skipped because mce failed", operation = "process", phase = "mcer")
      next
    }
    Ledger$step <- Step
    Plan <- PLANS[[Step]](Contract, Selection, Ledger$built)
    if (is.null(Plan)) next
    if (STEPS[[Step]]) {
      .runPlan(Plan, Ledger, dryRun, fatal = TRUE)
      next
    }
    Failure <- tryCatch(.runPlan(Plan, Ledger, dryRun, fatal = FALSE), error = identity)
    if (inherits(Failure, "error")) {
      .inform("moduleNote", Step, " failed: ", conditionMessage(Failure), operation = "process", phase = Step)
      Failures[[Step]] <- Failure
    }
  }, error = function(e) {
    if (dryRun || !nrow(Ledger$effects)) stop(e)
    stop(.buildPartialPublication(e, effects = Ledger$effects, failed = c(names(Failures), Ledger$step),
                                  stopped = TRUE))
  })
  if (length(Failures)) {
    if (dryRun || !nrow(Ledger$effects)) stop(Failures[[1L]])
    stop(.buildPartialPublication(Failures[[1L]], effects = Ledger$effects, failed = names(Failures),
                                  stopped = FALSE))
  }
  invisible(Ledger$effects)
}

# The condition of a failure after files were published: the original message
# followed by the number of those files, their record, the steps that failed,
# whether the run stopped and the original condition.
.buildPartialPublication <- function(e, effects, failed, stopped) {
  errorCondition(paste0(conditionMessage(e), " (", nrow(effects), " file(s) already published)"),
                 class = PARTIALPUBLICATION, effects = effects, failed = failed, stopped = stopped,
                 parent = e, call = NULL)
}

# Canonical execution order of the processing steps, and whether a failed
# producer stops the run (`fatal`) or is reported while the remaining steps
# still run.
STEPS <- c(aep = TRUE, saep = TRUE, srmw = FALSE, rmw = TRUE, mce = FALSE,
           gmpe = FALSE, ssm = TRUE, uhs = TRUE, mcer = FALSE, deq = FALSE)

# The selected steps in canonical order.
.selectSteps <- function(steps) {
  if (!is.character(steps) || !length(steps) || anyNA(steps)) {
    stop("steps must name at least one processing step", call. = FALSE)
  }
  Unknown <- setdiff(steps, names(STEPS))
  if (length(Unknown)) stop("Unknown processing step: ", paste(Unknown, collapse = ", "), call. = FALSE)
  names(STEPS)[names(STEPS) %in% steps]
}

# One planned step: the products of each cell, built and published group by
# group in the order of the cells, then its global tables. A failure inside a
# cell names the step and the cell. In a step that stops the run, the first
# cell that fails stops it; in a step that reports, the other cells are still
# produced and published, the failures are reported, and the step fails
# without its global tables.
.runPlan <- function(plan, ledger, dryRun, fatal) {
  Failures <- list()
  for (i in seq_along(plan$cells)) {
    Cell <- plan$cells[[i]]
    Products <- tryCatch(plan$produce(Cell, ledger$built), error = function(e) {
      errorCondition(paste0(plan$step, " cell ", paste(c(Cell$model, Cell$site, Cell$vs30), collapse = "/"),
                            " (", Cell$path, "): ", conditionMessage(e)), parent = e, call = NULL)
    })
    if (inherits(Products, "error")) {
      if (fatal) stop(Products)
      .inform("moduleNote", conditionMessage(Products), operation = "process", phase = plan$step, unit = Cell$path)
      Failures <- c(Failures, list(Products))
      next
    }
    .publishGroup(ledger, plan$destinations[group == i], Products, dryRun)
  }
  Global <- plan$destinations[group == 0L]
  if (length(Failures)) {
    stop(errorCondition(paste0(length(Failures), " of ", length(plan$cells), " cell(s) failed",
                               if (nrow(Global)) "; the global tables were not replaced"),
                        parent = Failures[[1L]], call = NULL))
  }
  if (nrow(Global)) .publishGroup(ledger, Global, plan$assemble(ledger$built), dryRun)
  invisible(NULL)
}

# Destination rows of one group, in publication order: the directory names of
# the path, the path as the effects record spells it, the file and the entry
# of its table in the products of the group, the product unless several tables
# of the group share it. Group 0 is the global tables of the step.
.buildDestinations <- function(step, group, modelID, siteID, VS30, product, dir, root, entry = product) {
  FILE <- file.path(dir, paste0(product, ".Rds"))
  data.table(step = step, modelID = modelID, siteID = siteID, Vs30 = VS30, product = product,
             path = .formatProjectPath(FILE, root), file = FILE, group = group, entry = entry)
}

# A file as the effects record and the listing of the products spell it:
# relative to the root when it begins with the root's path.
.formatProjectPath <- function(file, root) {
  Prefix <- paste0(root, "/")
  ifelse(startsWith(file, Prefix), substring(file, nchar(Prefix) + 1L), file)
}

# One group of products. A run writes every temporary file beside its
# destination first, without secondary index and with the oqt attribute its
# producer gives, then replaces each destination by a rename in the order of
# the group; the ledger records each file as it lands, and a rename that fails
# signals no error, so its failure is raised here naming the destination. A
# dry run keeps each table, as the file would hold it, in the ledger for the
# steps after it, and records each destination with the action the run would
# take.
.publishGroup <- function(ledger, destinations, products, dryRun) {
  if (dryRun) {
    for (i in seq_len(nrow(destinations))) {
      FILE <- destinations$file[[i]]
      Action <- if (file.exists(FILE) || !is.null(ledger$built[[FILE]])) "replaces" else "writes"
      Table <- products$tables[[destinations$entry[[i]]]]
      setindex(Table, NULL)
      Meta <- products$metas[[destinations$entry[[i]]]]
      if (!is.null(Meta)) attr(Table, "oqt") <- Meta
      ledger$built[[FILE]] <- Table
      Row <- destinations[i, .(step, modelID, siteID, Vs30, product, path, action = Action, rows = NA_integer_)]
      ledger$effects <- rbind(ledger$effects, Row)
      .inform("moduleProgress", Row$step, ": ", Action, " ", Row$path, operation = "process", phase = Row$step,
              path = Row$path)
    }
    return(invisible(NULL))
  }
  Temps <- tempfile(pattern = paste0(".", basename(destinations$file), "."), tmpdir = dirname(destinations$file))
  on.exit(unlink(Temps[file.exists(Temps)]), add = TRUE)
  for (DIR in unique(dirname(destinations$file))) {
    if (!dir.exists(DIR) && !dir.create(DIR, recursive = TRUE, showWarnings = FALSE)) {
      stop("Cannot create directory: ", DIR, call. = FALSE)
    }
  }
  Rows <- integer(nrow(destinations))
  for (i in seq_len(nrow(destinations))) {
    Table <- products$tables[[destinations$entry[[i]]]]
    setindex(Table, NULL)
    .writeTable(Table, Temps[[i]], meta = products$metas[[destinations$entry[[i]]]])
    Rows[[i]] <- nrow(Table)
  }
  for (i in seq_len(nrow(destinations))) {
    Action <- if (file.exists(destinations$file[[i]])) "replaces" else "writes"
    Failure <- tryCatch(if (!file.rename(Temps[[i]], destinations$file[[i]])) "the rename failed",
                        warning = conditionMessage)
    if (!is.null(Failure)) stop("Cannot replace ", destinations$path[[i]], ": ", Failure, call. = FALSE)
    Row <- destinations[i, .(step, modelID, siteID, Vs30, product, path, action = Action, rows = Rows[[i]])]
    ledger$effects <- rbind(ledger$effects, Row)
    .inform("moduleProgress", Row$step, ": ", Action, " ", Row$path, " (", Row$rows, " rows)", operation = "process",
            phase = Row$step, path = Row$path, count = Row$rows)
  }
  invisible(NULL)
}

# The rule of the names of the directories of a cell, one owner for the plans
# and the global tables: a model and a site are identifiers (IDPATTERN) and a
# velocity is a positive whole number of m/s, as pack writes it. A plan stops
# on a selected cell that breaks it, and a global table reads only the leaves
# under directories that keep it, so it leaves out no leaf that a plan
# published.
VS30PATTERN <- "^[1-9][0-9]*$"

.isCellDirectory <- function(model, site, VS30 = NULL) {
  OK <- grepl(IDPATTERN, model) & grepl(IDPATTERN, site)
  if (is.null(VS30)) return(OK)
  OK & grepl(VS30PATTERN, VS30)
}

.checkCellDirectory <- function(path, model, site, VS30 = NULL) {
  if (!.isCellDirectory(model, site, VS30)) {
    stop("Invalid cell directory: ", path, "; a model or a site is a letter followed by letters, digits, _ or -, ",
         "and a velocity is a positive whole number", call. = FALSE)
  }
}

# Every <root>/<model>/<site> directory, optionally restricted to the selected
# identifiers; a selected one must keep the cell name rule.
.listCells <- function(root, models, sites) {
  if (!dir.exists(root)) stop("Directory not found: ", root)
  OUT <- list()
  DIR <- list.files(root, full.names = TRUE)
  for (Model in DIR[dir.exists(DIR)]) {
    if (length(models) && !basename(Model) %in% models) next
    DIR <- list.files(Model, full.names = TRUE)
    for (Site in DIR[dir.exists(DIR)]) {
      if (length(sites) && !basename(Site) %in% sites) next
      .checkCellDirectory(Site, basename(Model), basename(Site))
      OUT[[length(OUT) + 1L]] <- list(model = basename(Model), site = basename(Site), path = Site)
    }
  }
  OUT
}

# Every <root>/<model>/<site>/<Vs30> directory holding a file that matches
# `pattern`, optionally restricted to the selected identifiers; a selected one
# must keep the cell name rule. The Vs30 token is the directory name.
.listVs30Cells <- function(root, models, sites, VS30, pattern = NULL) {
  OUT <- list()
  for (Cell in .listCells(root, models, sites)) {
    DIR <- list.files(Cell$path, full.names = TRUE)
    for (Dir in DIR[dir.exists(DIR)]) {
      Token <- basename(Dir)
      if (length(VS30) && !Token %in% VS30) next
      if (!is.null(pattern) && !length(list.files(Dir, pattern = pattern))) next
      .checkCellDirectory(Dir, Cell$model, Cell$site, Token)
      OUT[[length(OUT) + 1L]] <- list(model = Cell$model, site = Cell$site, vs30 = Token, path = Dir)
    }
  }
  OUT
}

# Every selected cell holds the export its step reads, before the step
# publishes anything.
.requireExport <- function(cells, step, family, glob) {
  Missing <- Filter(function(Cell) !length(list.files(Cell$path, pattern = utils::glob2rx(glob))), cells)
  if (length(Missing)) {
    stop("Missing ", family, " export for ", step, ": ",
         paste(file.path(vapply(Missing, `[[`, "", "path"), glob), collapse = ", "), call. = FALSE)
  }
}

# The global tables that a step reads, on disk or built by an earlier step of
# a dry run, before the step publishes anything.
.requireProducts <- function(files, built) {
  for (FILE in files) if (!file.exists(FILE) && is.null(built[[FILE]])) stop("Missing ", FILE, call. = FALSE)
}

# The table at a destination as the steps after its producer read it: a copy
# of the table that a dry run built for it, which the run would have
# published there, else the file, or NULL when there is neither.
.readDestination <- function(path, built) {
  i <- match(.normalizeSeparators(path), .normalizeSeparators(names(built)))
  if (!is.na(i) && !is.null(built[[i]])) return(copy(built[[i]]))
  if (file.exists(path)) readRDS(path)
}

# A leaf with exactly the columns `cols`, read as .readDestination() reads
# it, or NULL.
.readLeaf <- function(path, cols, built) {
  DT <- .readDestination(path, built)
  if (!is.null(DT)) .conformSchema(DT, name = path, cols = cols)
}

# A table with exactly the columns `cols`, set in that order; `name` names it
# in the error.
.conformSchema <- function(DT, name, cols) {
  if (!inherits(DT, "data.table")) DT <- as.data.table(DT)
  if (!setequal(names(DT), cols)) {
    stop("Invalid table schema: ", name, "\n",
         "Expected: ", paste(cols, collapse = ","), "\n",
         "Found: ", paste(names(DT), collapse = ","))
  }
  setcolorder(DT, cols)
  DT
}

# The <root>/<model>/<site>/<fileName> leaves whose directories keep the cell
# name rule, on disk or among the `planned` files a dry run built, in the
# order of their directories.
.listSiteTables <- function(root, fileName, planned) {
  root <- .normalizeSeparators(root)
  planned <- .normalizeSeparators(planned)
  SiteDirs <- unlist(lapply(list.dirs(root, recursive = FALSE, full.names = TRUE), list.dirs, recursive = FALSE,
                            full.names = TRUE), use.names = FALSE)
  FILES <- file.path(SiteDirs, fileName)
  FILES <- union(FILES[file.exists(FILES)],
                 planned[basename(planned) == fileName & dirname(dirname(dirname(planned))) == root])
  Model <- basename(dirname(dirname(FILES)))
  Site <- basename(dirname(FILES))
  OK <- .isCellDirectory(Model, Site)
  FILES[OK][order(Model[OK], Site[OK])]
}

# The <root>/<model>/<site><suffix>/<Vs30>/<fileName> leaves whose directories
# keep the cell name rule, on disk or among the `planned` files a dry run
# built, in the order of their directories: the direct leaves with the suffix
# "", the composed ones with ".site".
.listVs30Tables <- function(root, fileName, planned, suffix = "") {
  root <- .normalizeSeparators(root)
  planned <- .normalizeSeparators(planned)
  SiteDirs <- unlist(lapply(list.dirs(root, recursive = FALSE, full.names = TRUE), list.dirs, recursive = FALSE,
                            full.names = TRUE), use.names = FALSE)
  VsDirs <- unlist(lapply(SiteDirs, list.dirs, recursive = FALSE, full.names = TRUE), use.names = FALSE)
  FILES <- file.path(VsDirs, fileName)
  FILES <- union(FILES[file.exists(FILES)],
                 planned[basename(planned) == fileName & dirname(dirname(dirname(dirname(planned)))) == root])
  Model <- basename(dirname(dirname(dirname(FILES))))
  Site <- basename(dirname(dirname(FILES)))
  Velocity <- basename(dirname(FILES))
  OK <- endsWith(Site, suffix) & .isCellDirectory(Model, substr(Site, 1L, nchar(Site) - nchar(suffix)), Velocity)
  FILES[OK][order(Model[OK], Site[OK], Velocity[OK])]
}

# The plan of each step, by step name. The plans live in the files plan*.R,
# which collate before this one.
PLANS <- list(aep = .planAEP, saep = .planSAEP, srmw = .planSRMw, rmw = .planRMw, mce = .planMCE,
              gmpe = .planGMPE, ssm = .planSSM, uhs = .planUHS, mcer = .planMCER, deq = .planDEQ)
