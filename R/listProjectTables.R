# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' List the product tables of a project
#'
#' Reads the project contract and lists the product files that the steps of
#' [processProject()] published, reading each one to report its rows,
#' columns and key. It writes nothing.
#'
#' The products are the `.Rds` files that the steps publish: the global
#' tables in `path.data` and the leaves in `path.uhs`, `path.mce`,
#' `path.disagg` and `<path.data>/ssm`, at the directories of their cells
#' (`<model>/<site>/`, `<model>/<site>/<Vs30>/` or, for a composed leaf,
#' `<model>/<site>.site/<Vs30>/`) whose names follow the cell name rule of
#' [processProject()]. A file in another directory, or with another name,
#' is not a product, and a destination without its file is not listed. The
#' global `AEPTable` that `aep` and `uhs` both publish is attributed to
#' `aep`. The contract is read and checked, and its paths resolved against
#' `root`, as [processProject()] does, without selecting a step, so that
#' `TR.gmdp` and `uhsOQWeight` are not required. Each file is read with
#' [readRDS()]; a file that cannot be read, or that holds no table, stops the
#' listing naming it.
#'
#' @param file Path of the JSON contract, resolved against `root` when it is
#'   relative.
#' @param root Existing project root against which the contract and its
#'   paths are resolved.
#' @return A data.table with one row per product file, in the canonical
#'   order of the steps and, within a step, the leaves before the global
#'   tables, each in the order of their paths, and the columns `table` (the
#'   file name without `.Rds`), `step` (the step that publishes it),
#'   `modelID`, `siteID` and `Vs30` (the directory names in the path, the
#'   site of a composed leaf with its `.site` suffix, `NA` where the path has
#'   no such level, as in the effects record of [processProject()]), `path`
#'   (relative to `root` when it begins with the path of `root`), `bytes` (the
#'   size of the file), `rows` (the rows of its table), `columns` and `key`
#'   (list columns: the column names of the table, and its key columns,
#'   empty when it has none) and `date` (the modification time of the file).
#'   Without products, the table has these columns and no rows.
#' @export
#' @examples
#' Root <- file.path(tempdir(), "estevaProducts")
#' dir.create(Root)
#' writeLines('{"path": {"data": "data/esteva/tables"}}', file.path(Root, "esteva.json"))
#' listProjectTables("esteva.json", root = Root)
#' unlink(Root, recursive = TRUE)
listProjectTables <- function(file, root) {
  FILES <- .listProjectFiles(.readProcessContract(file, root, steps = character()))
  Info <- file.info(FILES$file, extra_cols = FALSE)
  Tables <- lapply(FILES$file, .readProjectTable)
  OUT <- data.table(table = FILES$table, step = FILES$step, modelID = FILES$modelID, siteID = FILES$siteID,
                    Vs30 = FILES$Vs30, path = FILES$path, bytes = Info$size,
                    rows = vapply(Tables, nrow, integer(1L)), columns = lapply(Tables, names),
                    KEY = lapply(Tables, function(x) as.character(key(x))), date = Info$mtime)
  # key is an argument of data.table(): the column takes its name afterwards.
  setnames(OUT, "KEY", "key")
  OUT
}

# The product files of the steps, one owner for listing and querying them:
# each product with the step that publishes it (the first in canonical order
# when two do), the tree of the contract that holds it and the level of its
# directory in that tree: the tree itself (global), <model>/<site> (site),
# <model>/<site>/<Vs30> (velocity) or <model>/<site>.site/<Vs30> (composed).
# The tree ssm is <path.data>/ssm.
PRODUCTFILES <- rbind(
  data.table(table = c("AEPTable", "AEPSTable", "SRMwTable", "RMwTable", "MCEBranchTable", "ScenarioTable",
                       "MCETable", "ScenarioGMPETable", "GMPETable", "SSMTable", "UHSTable", "UHSRock",
                       "ASCETable", "DEQTable"),
             step = c("aep", "saep", "srmw", "rmw", "mce", "mce", "mce", "mce", "gmpe", "ssm", "uhs", "uhs",
                      "mcer", "deq"),
             tree = "data", level = "global"),
  data.table(table = c("UHSTable", "AEPTable", "AEPSTable", "SRMwTable", "UHSRock", "UHSTable"),
             step = c("aep", "aep", "saep", "srmw", "aep", "uhs"), tree = "uhs",
             level = c("velocity", "velocity", "velocity", "velocity", "site", "composed")),
  data.table(table = "RMwTable", step = "rmw", tree = "disagg", level = "site"),
  data.table(table = c("MCEBranchTable", "UHSTable", "ScenarioTable", "GmmMixture", "ScenarioQuantileTable",
                       "UHSRock", "GmmMixture", "UHSTable", "ScenarioQuantileTable"),
             step = "mce", tree = "mce",
             level = c(rep("velocity", 5L), "site", "site", "composed", "composed")),
  data.table(table = "SSMTable", step = "ssm", tree = "ssm", level = "site")
)

# The product files of a project that exist, as PRODUCTFILES lays them out,
# with the directory names of their paths, in the order of the listing.
.listProjectFiles <- function(contract) {
  Trees <- c(data = contract$dataDir, uhs = contract$uhsDir, disagg = contract$disaggDir, mce = contract$mceDir,
             ssm = file.path(contract$dataDir, "ssm"))
  OUT <- rbindlist(lapply(seq_len(nrow(PRODUCTFILES)), function(i) {
    Product <- PRODUCTFILES[i]
    Root <- Trees[[Product$tree]]
    Name <- paste0(Product$table, ".Rds")
    if (Product$level == "global") {
      FILE <- file.path(Root, Name)
      FILE <- FILE[file.exists(FILE) & !dir.exists(FILE)]
      return(data.table(table = Product$table, step = Product$step, modelID = rep(NA_character_, length(FILE)),
                        siteID = NA_character_, Vs30 = NA_character_, file = FILE))
    }
    if (Product$level == "site") {
      FILES <- .listSiteTables(Root, Name, character())
      return(data.table(table = Product$table, step = Product$step, modelID = basename(dirname(dirname(FILES))),
                        siteID = basename(dirname(FILES)), Vs30 = rep(NA_character_, length(FILES)), file = FILES))
    }
    if (Product$level %in% c("velocity", "composed")) {
      FILES <- .listVs30Tables(Root, Name, character(), suffix = if (Product$level == "composed") ".site" else "")
      return(data.table(table = Product$table, step = Product$step,
                        modelID = basename(dirname(dirname(dirname(FILES)))), siteID = basename(dirname(dirname(FILES))),
                        Vs30 = basename(dirname(FILES)), file = FILES))
    }
    stop("Unknown level of a product file: ", Product$level)
  }))
  OUT[, path := .formatProjectPath(file, contract$root)]
  # The order of the session collation, as the directories are listed; data.table
  # would sort OUT[order(...)] in the C locale.
  IDX <- order(match(OUT$step, names(STEPS)), is.na(OUT$modelID), OUT$path)
  OUT[IDX]
}

# A product as its step wrote it, read with readRDS(); a file that cannot be
# read, or that holds no table, stops the caller naming the file.
.readProjectTable <- function(path) {
  Table <- tryCatch(readRDS(path), error = function(e) stop("could not read ", path, ": ", conditionMessage(e)))
  if (!is.data.frame(Table)) stop(path, " does not hold a table")
  Table
}
