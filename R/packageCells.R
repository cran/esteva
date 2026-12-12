# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Package a site and a calculation for OpenQuake
#'
#' Reads a site and a calculation specification and writes one ZIP package
#' per cell under `<runDir>/<mode>/<modelID>/`: `<modelID>.<siteID>.<Vs30>.zip`
#' for each selected velocity of a classical or scenario recipe, and
#' `<modelID>.<siteID>.<POE>.zip` for each probability of a disaggregation
#' recipe, one part of the disaggregation per probability, at the recipe's
#' `vs30` or, when it declares none, at the reference velocity. `<POE>` is the
#' probability as the `poes_disagg` of the `IT_*.ini` file, then the
#' `poesExtra` of the recipe, write it, and the `job.ini` of a part is the one
#' of the whole disaggregation with that probability alone in `poes_disagg`.
#' The job description carries the identity marks `VS30s`, `OQT_MODE` and
#' `OQT_SIG`, by which the server operations identify a package. A classical
#' or disaggregation recipe takes its investigation time and probabilities
#' from the single `IT_*.ini` file of `ssmDir`; a scenario package is prepared
#' with OpenQuake hazardlib.
#' @param site,calc Paths of the site and calculation specifications,
#'   resolved against `root` when relative.
#' @param runDir Destination of the packages, resolved against `root` when
#'   relative; `path.run` of the contract `esteva.json` at `root` by default.
#' @param root Project root holding `esteva.json`.
#' @param VS30 Site velocities to pack, as directory names; `character()`
#'   packs every velocity of the site. A disaggregation recipe does not read
#'   it.
#' @param dryRun Whether only the destinations are reported, without writing
#'   anything.
#' @return Invisibly, the effects record: a data.table with one row per
#'   package in cell order and the columns `mode`, `modelID`, `siteID`, `Vs30`
#'   (the velocity token of the cell, which every part of a disaggregation
#'   shares), `path` (relative to `root` when it lies
#'   under it), `action` (`writes` or `replaces`) and `signature` (the
#'   `OQT_SIG`; `NA` in a dry run).
#' @details Each cell is prepared in
#'   `<runDir>/_staging/<mode>/<modelID>/<siteID>.<Vs30>` (`<siteID>.<POE>` for
#'   a disaggregation part), which is removed, with the staging directories it
#'   leaves empty, once its package is written; a failure keeps the staging of
#'   the cell that failed. Two probabilities of a disaggregation that are one
#'   level at the precision of the OpenQuake exports, six significant digits,
#'   stop the package before anything is written. A new ZIP
#'   written beside the destination replaces the package. A failure after a
#'   package was written is signaled as a condition of class
#'   `estevaPartialPublication` whose `effects` holds the rows of the packages
#'   written. Packing submits no calculation.
#' @examples
#' \dontrun{
#' # Requires a project with the source model and GMM trees of the recipe.
#' packOpenQuake("specs/sites/S.json", "specs/calcs/classical/M.json", root = "project", VS30 = "760")
#' }
#' @export
packOpenQuake <- function(site, calc, runDir = NULL, root, VS30 = character(), dryRun = FALSE) {
  Root <- .resolveProjectRoot(root)
  Site <- readSiteSpecification(.resolvePath(site, Root))
  Calc <- readCalculationSpecification(.resolvePath(calc, Root), siteID = Site$siteID)$spec
  RunDir <- .resolvePath(runDir %||% .readProjectDirectories(Root)[["run"]], Root)
  if (Calc$mode == "scenario") {
    return(invisible(.packScenarioCells(Site, Calc, RunDir, Root, VS30, dryRun)))
  }
  if (Calc$mode == "gmpe") stop(calc, ": a gmpe recipe is evaluated by the gmpe step, not packed", call. = FALSE)
  invisible(.packHazardCells(Site, Calc, RunDir, Root, VS30, dryRun))
}

# The cells of a classical recipe (one per selected site velocity) or of a
# disaggregation recipe (one part per probability, all at its vs30, a
# velocity of the site, or at VREF when the recipe declares none).
.packHazardCells <- function(Site, Calc, RunDir, Root, VS30, dryRun) {
  SSMDir <- .resolvePath(Calc$ssmDir, Root)
  GMMDir <- .resolvePath(Calc$gmmDir, Root)
  if (!dir.exists(SSMDir)) stop("ssmDir not found: ", SSMDir, call. = FALSE)
  if (!dir.exists(GMMDir)) stop("gmmDir not found: ", GMMDir, call. = FALSE)
  if (!file.exists(file.path(SSMDir, Calc$ssmFile))) {
    stop("ssmFile not found: ", file.path(SSMDir, Calc$ssmFile), call. = FALSE)
  }
  TRT <- setNames(vapply(Calc$TRT, as.character, ""), toupper(names(Calc$TRT)))
  Description <- Calc$description %||% Calc$modelID
  ModeOQ <- if (Calc$mode == "disaggregation") "disaggregation" else "classical"
  if (Calc$mode == "disaggregation") {
    if (!is.null(Calc$vs30) && !(length(Calc$vs30) == 1L && Calc$vs30 %in% Site$vs30)) {
      stop("vs30 (", paste(Calc$vs30, collapse = ", "), ") not in site vs30: ", paste(Site$vs30, collapse = ", "),
           call. = FALSE)
    }
  } else {
    Cells <- .selectVs30(Site, VS30)
    Velocities <- Cells
  }
  if (Calc$mode == "classical" && isTRUE(Calc$sourceDisagg$enabled)) {
    BySource <- as.integer(Calc$sourceDisagg$vs30 %||% VREF)
    if (!(BySource %in% Site$vs30)) {
      stop("sourceDisagg.vs30 (", BySource, ") not in site vs30: ", paste(Site$vs30, collapse = ", "), call. = FALSE)
    }
  }
  Policy <- .readITPolicy(Calc, SSMDir)
  if (Calc$mode == "disaggregation") {
    Cells <- .partitionPOEs(Policy)
    Velocities <- rep(.selectDisaggregationVs30(Calc), length(Cells))
  }
  .checkSourceRegions(names(TRT), file.path(SSMDir, Calc$ssmFile))
  .packCells(Cells, Velocities, Calc, Site, RunDir, Root, dryRun, function(DIR, Cell, VS30) {
    Vs30 <- as.integer(VS30)
    .copySources(SSMDir, Calc$ssmFile, DIR)
    .writeGMMTree(TRT, GMMDir, file.path(DIR, Calc$gmmFile))
    Plan <- planLogicTree(file.path(DIR, Calc$ssmFile), file.path(DIR, Calc$gmmFile), TRT = names(TRT),
                          logicTree = Calc$job$logic_tree)
    if (Plan$sampleCount > 0L && is.null(Calc[["job"]][["general"]][["random_seed"]])) {
      stop("job.general.random_seed is missing: the logic tree is sampled (", Plan$sampleCount, " of ",
           Plan$pathCount, " paths)", call. = FALSE)
    }
    Part <- if (Calc$mode == "disaggregation") utils::modifyList(Policy, list(poes = Cell)) else Policy
    Config <- .buildConfiguration(Calc, Site, Part, Calc$ssmFile, Calc$gmmFile, VS30 = Vs30)
    if (!is.null(Config$sourceDisagg)) {
      writeBin(charToRaw(paste0(jsonlite::toJSON(Config$sourceDisagg, auto_unbox = TRUE, digits = NA), "\n")),
               file.path(DIR, "sourceDisagg.json"))
    }
    .buildJobINI(Config, Description, ModeOQ, lon = Site$lon, lat = Site$lat, VS30 = Vs30, plan = Plan)
  })
}

# The velocity of a disaggregation recipe: its vs30, or VREF when it declares
# none. pack computes every part there and rmw requires it of every part.
.selectDisaggregationVs30 <- function(calc) as.character(as.integer(calc[["vs30"]] %||% VREF))

# The parts of a disaggregation: the literals of the probabilities of its IT
# channel, poes_disagg then poesExtra, as written. Two literals that are one
# level at the precision of the exports would be two parts of that level.
.partitionPOEs <- function(policy) {
  POEs <- .splitPOEs(policy$poes)
  Exported <- .formatExportedPOE(as.numeric(POEs))
  Repeated <- POEs[Exported %in% Exported[duplicated(Exported)]]
  if (length(Repeated)) {
    stop(policy$path, ": the probabilities ", paste(Repeated, collapse = ", "), " of poes_disagg and poesExtra are ",
         "one level at the precision of the exports", call. = FALSE)
  }
  POEs
}

# The temporal channel of a classical or disaggregation recipe: the single
# IT_*.ini of ssmDir declares investigation_time ([calculation]) and the
# probabilities of the mode (poes in [output], poes_disagg in
# [disaggregation]), which pass on as text with their spacing reduced. The
# recipe's poesExtra appends probabilities the file does not declare; a
# num_rlzs_disagg the file declares is not declared by the recipe. A key the
# channel does not read stops the package.
.readITPolicy <- function(calc, ssmDir) {
  FILE <- list.files(ssmDir, pattern = "^IT_.*[.]ini$", full.names = TRUE)
  if (length(FILE) != 1L) {
    stop("ssmDir ", ssmDir, " holds ", length(FILE), " IT_*.ini files; its source model needs exactly one",
         if (length(FILE)) paste0(": ", paste(basename(FILE), collapse = ", ")), call. = FALSE)
  }
  fail <- function(...) stop(FILE, ": ", ..., call. = FALSE)
  squeeze <- function(x) gsub("[[:space:]]+", " ", trimws(x))
  Values <- list()
  Section <- ""
  for (Line in trimws(readLines(FILE, warn = FALSE))) {
    if (!nzchar(Line) || grepl("^[#;]", Line)) next
    if (grepl("^\\[.*\\]$", Line)) {
      Section <- trimws(substr(Line, 2L, nchar(Line) - 1L))
      next
    }
    if (!grepl("=", Line, fixed = TRUE)) fail("'", Line, "' is not key = value")
    Key <- paste0(Section, ".", trimws(sub("=.*$", "", Line)))
    if (!is.null(Values[[Key]])) fail(Key, " is declared twice")
    Values[[Key]] <- squeeze(sub("^[^=]*=", "", Line))
  }
  Keys <- c("calculation.investigation_time", "output.poes", "disaggregation.poes_disagg",
            "disaggregation.num_rlzs_disagg")
  Unknown <- setdiff(names(Values), Keys)
  if (length(Unknown)) fail(paste(Unknown, collapse = ", "), " is not read; the file declares only ",
                            paste(Keys, collapse = ", "))
  read <- function(key) Values[[key]] %||% fail(key, " is missing")
  Te <- suppressWarnings(as.numeric(read("calculation.investigation_time")))
  if (!(length(Te) == 1L && is.finite(Te) && Te > 0)) fail("calculation.investigation_time must be one number > 0")
  Key <- if (calc[["mode"]] == "classical") "output.poes" else "disaggregation.poes_disagg"
  POEs <- read(Key)
  check <- function(ok, message) if (!isTRUE(ok)) fail(message)
  Declared <- .checkPOEs(POEs, Key, check)
  Extra <- calc[["poesExtra"]]
  if (!is.null(Extra)) {
    Extra <- squeeze(Extra)
    Repeated <- intersect(.checkPOEs(Extra, "poesExtra", check), Declared)
    if (length(Repeated)) fail("poesExtra repeats ", Key, ": ", paste(Repeated, collapse = ", "))
    POEs <- paste(POEs, Extra)
  }
  Realizations <- if (calc[["mode"]] == "disaggregation") Values[["disaggregation.num_rlzs_disagg"]]
  if (!is.null(Realizations)) {
    if (!grepl("^[0-9]+$", Realizations)) fail("disaggregation.num_rlzs_disagg must be an integer >= 0")
    if (!is.null(calc[["job"]][["disaggregation"]][["num_rlzs_disagg"]])) {
      fail("disaggregation.num_rlzs_disagg is declared here; remove job.disaggregation.num_rlzs_disagg from the recipe")
    }
    Realizations <- as.integer(Realizations)
  }
  list(path = FILE, investigation_time = Te, poes = POEs, num_rlzs_disagg = Realizations)
}

# The regions of a recipe are those of its source model: the tectonicRegion
# values of every source file the source-model tree names are, as written,
# exactly its region codes, the text the engine matches with the GMM tree.
.checkSourceRegions <- function(TRT, sourceTree) {
  Regions <- character()
  for (FILE in .listSourceFiles(sourceTree)) {
    Regions <- union(Regions, tryCatch(.readSourceRegions(FILE), error = function(e) {
      stop("Source of ", basename(sourceTree), " not readable: ", FILE, ": ", conditionMessage(e), call. = FALSE)
    }))
  }
  Missing <- setdiff(Regions, TRT)
  Extra <- setdiff(TRT, Regions)
  if (length(Missing) || length(Extra)) {
    stop("TRT of the recipe (", paste(TRT, collapse = ", "), ") differs from the tectonic regions of the sources of ",
         basename(sourceTree), " (", paste(sort(Regions), collapse = ", "), ")",
         if (length(Missing)) paste0("; missing: ", paste(Missing, collapse = ", ")),
         if (length(Extra)) paste0("; without sources: ", paste(Extra, collapse = ", ")), call. = FALSE)
  }
  invisible(Regions)
}

# The tectonicRegion attribute values of a source file, read from its bytes in
# blocks of 16 MiB, so that a source file of hundreds of megabytes is never
# held whole in memory. Each block is read after the last 4 KiB of the
# previous one, so an attribute that a block boundary cuts is read whole.
.readSourceRegions <- function(path) {
  Connection <- tryCatch(file(path, open = "rb"), warning = function(w) stop(conditionMessage(w), call. = FALSE))
  on.exit(close(Connection))
  Regions <- character()
  Tail <- raw()
  repeat {
    Block <- readBin(Connection, "raw", 16777216L)
    if (!length(Block)) return(Regions)
    Block <- c(Tail, Block)
    Text <- rawToChar(Block)
    Values <- regmatches(Text, gregexpr("\\btectonicRegion\\s*=\\s*(\"[^\"]*\"|'[^']*')", Text, perl = TRUE,
                                        useBytes = TRUE))[[1L]]
    Values <- sub("^[^=]*=\\s*.(.*).$", "\\1", unique(Values), perl = TRUE, useBytes = TRUE)
    Encoding(Values) <- "UTF-8"
    Regions <- union(Regions, Values)
    Tail <- utils::tail(Block, 4096L)
  }
}

.packScenarioCells <- function(Site, Calc, RunDir, Root, VS30, dryRun) {
  GMMDir <- .resolvePath(Calc$gmmDir, Root)
  if (!dir.exists(GMMDir)) stop("gmmDir not found: ", GMMDir, call. = FALSE)
  Tree <- .resolveScenarioTree(Calc, GMMDir)
  Cells <- .selectVs30(Site, VS30)
  Python <- if (dryRun) NULL else .resolveHazardlibPython()
  Script <- system.file("exec", "scenario_inputs.py", package = "esteva", mustWork = TRUE)
  .packCells(Cells, Cells, Calc, Site, RunDir, Root, dryRun, function(DIR, Cell, VS30) {
    Input <- file.path(DIR, "_scenario_input.json")
    writeBin(charToRaw(paste0(jsonlite::toJSON(.buildScenarioInput(Calc, Site, Tree, VS30 = as.integer(VS30)),
                                               auto_unbox = TRUE, pretty = TRUE, null = "null"), "\n")), Input)
    OUT <- .runPython(python = Python, script = Script, args = c("--scenario-json", Input, "--work-dir", DIR))
    if ((attr(OUT, "status") %||% 0L) != 0L) stop("scenario_inputs.py failed: ", paste(OUT, collapse = "\n"), call. = FALSE)
    unlink(Input)
    for (FILE in c("job.ini", "site_model.csv", "ruptures.csv", "rupture_variants.csv", "rupture_distances.csv",
                   basename(Tree))) {
      if (!file.exists(file.path(DIR, FILE))) stop("scenario pack missing ", FILE, call. = FALSE)
    }
    paste(readLines(file.path(DIR, "job.ini"), warn = FALSE), collapse = "\n")
  })
}

# The site velocities a pack selects: all of them, or those in VS30.
.selectVs30 <- function(Site, VS30) {
  Cells <- as.character(Site$vs30)
  if (length(VS30)) Cells <- intersect(Cells, as.character(VS30))
  if (!length(Cells)) stop("no vs30 selected after filter", call. = FALSE)
  Cells
}

# Each cell, computed at the velocity of the same position in VS30, is
# prepared in its own staging directory by prepare(), which returns the
# job.ini text; the package is signed on its contents, the identity marks go
# into the description, and a new ZIP replaces the cell's package. A failure
# after a package was written is a partial publication.
.packCells <- function(Cells, VS30, Calc, Site, RunDir, Root, dryRun, prepare) {
  Mode <- Calc$mode
  Token <- c(classical = "CLASSICAL", disaggregation = "DISAGG", scenario = "SCENARIO")[[Mode]]
  Effects <- data.table(mode = character(), modelID = character(), siteID = character(), Vs30 = character(),
                        path = character(), action = character(), signature = character())
  Prefix <- paste0(Root, "/")
  for (i in seq_along(Cells)) {
    Cell <- Cells[[i]]
    FILE <- file.path(RunDir, Mode, Calc$modelID, paste0(Calc$modelID, ".", Site$siteID, ".", Cell, ".zip"))
    Row <- data.table(mode = Mode, modelID = Calc$modelID, siteID = Site$siteID, Vs30 = VS30[[i]],
                      path = if (startsWith(FILE, Prefix)) substring(FILE, nchar(Prefix) + 1L) else FILE,
                      action = if (file.exists(FILE)) "replaces" else "writes",
                      signature = NA_character_)
    Unit <- paste(Mode, Calc$modelID, Site$siteID, Cell, sep = "/")
    if (dryRun) {
      .inform("moduleProgress", Mode, ": ", Row$action, " ", FILE, operation = "pack", phase = "plan", unit = Unit,
              path = FILE)
      Effects <- rbind(Effects, Row)
      next
    }
    Row$signature <- tryCatch({
      DIR <- file.path(RunDir, "_staging", Mode, Calc$modelID, paste0(Site$siteID, ".", Cell))
      if (dir.exists(DIR)) unlink(DIR, recursive = TRUE)
      dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
      .inform("moduleProgress", Mode, ": packing ", Calc$modelID, " ", Site$siteID, " ", Cell, operation = "pack",
              phase = "stage", unit = Unit, path = DIR)
      INI <- prepare(DIR, Cell, VS30[[i]])
      writeBin(charToRaw(INI), file.path(DIR, "job.ini"))
      SIG <- signPackage(DIR)
      INI <- .injectToken(INI, "VS30s", VS30[[i]])
      INI <- .injectToken(INI, "OQT_MODE", Token)
      INI <- .injectToken(INI, "OQT_SIG", SIG)
      writeBin(charToRaw(INI), file.path(DIR, "job.ini"))
      .writeZIP(DIR, FILE)
      .removeStaging(DIR)
      .inform("moduleProgress", Mode, ": ", Row$action, " ", FILE, " (OQT_SIG ", SIG, ")", operation = "pack",
              phase = "write", unit = Unit, path = FILE)
      SIG
    }, error = function(e) {
      if (nrow(Effects)) {
        stop(errorCondition(paste0(conditionMessage(e), " (", nrow(Effects), " package(s) already written)"),
                            class = PARTIALPUBLICATION, effects = Effects, parent = e, call = NULL))
      }
      stop(e)
    })
    Effects <- rbind(Effects, Row)
  }
  Effects[]
}

# The staging of a packed cell, <runDir>/_staging/<mode>/<modelID>/<cell>,
# and each of its three parents up to _staging that it leaves empty.
.removeStaging <- function(dir) {
  for (DIR in c(dir, dirname(dir), dirname(dirname(dir)), dirname(dirname(dirname(dir))))) {
    if (DIR != dir && length(list.files(DIR, all.files = TRUE, no.. = TRUE))) break
    unlink(DIR, recursive = TRUE)
  }
}

# The source tree and every source it names, copied into the staging with
# their paths under ssmDir: the first-level directory that holds a source is
# copied whole, a source at the root of ssmDir as a file. A copy that fails,
# or a source that is missing or lies outside ssmDir, stops the package.
.copySources <- function(ssmDir, ssmFile, stagingDir) {
  .copyFile(file.path(ssmDir, ssmFile), file.path(stagingDir, ssmFile))
  Sources <- .listSourceFiles(file.path(ssmDir, ssmFile))
  Missing <- Sources[!file.exists(Sources)]
  if (length(Missing)) stop("Source of ", ssmFile, " not found: ", Missing[[1L]], call. = FALSE)
  Paths <- .resolveRelativePaths(Sources, ssmDir)
  for (Name in unique(vapply(strsplit(Paths, "/", fixed = TRUE), `[[`, "", 1L))) {
    From <- file.path(ssmDir, Name)
    if (!dir.exists(From)) {
      .copyFile(From, file.path(stagingDir, Name))
      next
    }
    for (FILE in list.files(From, recursive = TRUE, full.names = TRUE)) {
      .copyFile(FILE, file.path(stagingDir, Name, .resolveRelativePaths(FILE, From)))
    }
  }
  invisible(stagingDir)
}

.copyFile <- function(from, to) {
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  Problem <- character()
  OK <- withCallingHandlers(file.copy(from, to, overwrite = TRUE), warning = function(w) {
    Problem <<- c(Problem, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  if (!isTRUE(OK)) stop("Could not copy ", from, " to ", to, if (length(Problem)) paste0(": ", Problem[[1L]]), call. = FALSE)
  invisible(to)
}

# Source files named by the uncertaintyModel tokens of a source-model tree,
# resolved against its directory.
.listSourceFiles <- function(sourceTree) {
  Document <- read_xml(sourceTree)
  Tokens <- character()
  for (Node in xml_find_all(Document, ".//*[local-name()='uncertaintyModel']")) {
    for (Token in strsplit(trimws(xml_text(Node)), "\\s+")[[1L]]) {
      Token <- trimws(gsub(",", "", Token))
      if (grepl("\\.(xml|nrml)$", Token, ignore.case = TRUE)) Tokens <- c(Tokens, Token)
    }
  }
  vapply(unique(Tokens), function(x) {
    if (.isAbsolutePath(x)) path.expand(x) else normalizePath(file.path(dirname(sourceTree), x), mustWork = FALSE)
  }, "", USE.NAMES = FALSE)
}

# The GMM logic tree of a recipe: one gmpeModel branch set per region, from
# the seed <gmmDir>/<TRT>/gmmLT_<token>.xml, in the order of TRTS.
.writeGMMTree <- function(TRT, gmmDir, path) {
  Document <- xml_new_root("nrml", xmlns = NRMLNS)
  Tree <- xml_add_child(Document, "logicTree", logicTreeID = sub("\\.xml$", "", basename(path)))
  for (Region in TRTS) {
    if (!Region %in% names(TRT)) next
    FILE <- file.path(gmmDir, Region, paste0("gmmLT_", TRT[[Region]], ".xml"))
    if (!file.exists(FILE)) stop("Seed not found: ", FILE, call. = FALSE)
    Sets <- xml_find_all(read_xml(FILE), ".//*[local-name()='logicTreeBranchSet']")
    Sets <- Filter(function(n) xml_attr(n, "uncertaintyType") == "gmpeModel", Sets)
    if (length(Sets) != 1L) stop("Expected one gmpeModel branchset in ", FILE, call. = FALSE)
    Seed <- Sets[[1L]]
    Applies <- xml_attr(Seed, "applyToTectonicRegionType")
    if (is.na(Applies) || !nzchar(Applies)) stop("Missing applyToTectonicRegionType: ", FILE, call. = FALSE)
    if (Applies != Region) stop("TRT mismatch: spec=", Region, " seed=", Applies, call. = FALSE)
    Token <- .sanitizeID(sub("^gmmLT_", "", sub("\\.xml$", "", basename(FILE))))
    Prefix <- paste0(.sanitizeID(Region), "__", Token)
    Level <- xml_add_child(Tree, "logicTreeBranchingLevel", branchingLevelID = paste0("bl_", .sanitizeID(Region)))
    Set <- xml_add_child(Level, "logicTreeBranchSet",
                         branchSetID = paste0("bs_", .sanitizeID(Region), "_", Token),
                         uncertaintyType = "gmpeModel", applyToTectonicRegionType = Applies)
    for (Branch in xml_find_all(Seed, ".//*[local-name()='logicTreeBranch']")) {
      Node <- xml_add_child(Set, "logicTreeBranch", branchID = paste0(Prefix, "__", xml_attr(Branch, "branchID")))
      for (Child in xml_children(Branch)) {
        Copy <- xml_add_child(Node, xml_name(Child))
        xml_text(Copy) <- xml_text(Child)
        Attributes <- xml_attrs(Child)
        for (Key in names(Attributes)) xml_set_attr(Copy, Key, Attributes[[Key]])
      }
    }
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write_xml(Document, path, encoding = "UTF-8")
}

.sanitizeID <- function(s) {
  s <- trimws(s %||% "")
  s <- gsub("\\s+", "_", s)
  s <- gsub("[^A-Za-z0-9_.-]+", "_", s)
  s <- gsub("^_+|_+$", "", s)
  if (!nzchar(s)) "ID" else s
}

# A new ZIP of the staging directory, written beside the destination and
# renamed over it: an archive that existed loses every old member. zip's
# exit status is checked; a failure keeps the staging for inspection.
.writeZIP <- function(stagingDir, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  Target <- file.path(normalizePath(dirname(path), winslash = "/"), basename(path))
  Members <- .resolveRelativePaths(list.files(stagingDir, recursive = TRUE, full.names = TRUE), stagingDir)
  Temporary <- tempfile(paste0(".", basename(path), "."), tmpdir = dirname(Target), fileext = ".zip")
  on.exit(unlink(Temporary), add = TRUE)
  Previous <- setwd(stagingDir)
  on.exit(setwd(Previous), add = TRUE)
  Status <- utils::zip(Temporary, Members, flags = "-r1q")
  if (!identical(as.integer(Status), 0L)) {
    stop("zip exited with status ", Status, " writing ", path, call. = FALSE)
  }
  if (!file.rename(Temporary, Target)) stop("Could not replace ", path, call. = FALSE)
  invisible(path)
}

# Scenario inputs for scenario_inputs.py: the recipe's job with its IMTs, the
# rupture and the site model of one velocity.
.buildScenarioInput <- function(calc, site, tree, VS30) {
  Job <- calc[["job"]]
  # The recipe's IMTs as readCalculationSpecification returns them, or IMTS when it declares none.
  Job$calculation$intensity_measure_types <- Job[["calculation"]][["intensity_measure_types"]] %||% IMTS
  list(description = calc[["description"]] %||% calc[["modelID"]],
       TRT = names(calc[["TRT"]])[[1L]],
       gsimLogicTreeFile = tree,
       siteModel = .buildScenarioSite(site, VS30),
       job = Job,
       ruptureBase = calc[["ruptureBase"]],
       ruptureVariants = calc[["ruptureVariants"]])
}

.resolveScenarioTree <- function(calc, gmmDir) {
  TRT <- setNames(vapply(calc[["TRT"]], as.character, ""), toupper(names(calc[["TRT"]])))
  if (length(TRT) != 1L) stop("scenario mode requires exactly one TRT", call. = FALSE)
  FILE <- file.path(gmmDir, names(TRT), paste0("gmmLT_", TRT[[1L]], ".xml"))
  if (!file.exists(FILE)) stop("Seed not found: ", FILE, call. = FALSE)
  normalizePath(FILE)
}

.buildScenarioSite <- function(site, VS30) {
  Depths <- .computeSiteDepths(site, VS30)
  Parameters <- site[["siteParams"]]
  list(
    # OpenQuake caps custom_site_id at 8 bytes; it joins rows inside the
    # package only, while the siteID travels in the cell's path.
    customSiteID = substr(gsub("[^A-Za-z0-9]", "", site[["siteID"]]), 1L, 8L),
    lon = site[["lon"]],
    lat = site[["lat"]],
    vs30 = as.numeric(VS30),
    z1pt0 = Depths$z1pt0,
    z2pt5 = Depths$z2pt5,
    vs30measured = tolower(Parameters[["reference_vs30_type"]] %||% "inferred") == "measured",
    backarc = Parameters[["backarc"]] %||% FALSE
  )
}
