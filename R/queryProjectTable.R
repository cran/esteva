# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Query a product table of a project
#'
#' Reads one product file that [processProject()] published and returns its
#' rows whose `where` columns take any of the given values, with the selected
#' `columns`. It writes nothing.
#'
#' The product is named as in the column `table` of [listProjectTables()],
#' and the selectors choose its file among those that the listing reports:
#' with `modelID`, `siteID` and `VS30` all `NULL`, the global table in
#' `path.data`; with `modelID` and `siteID`, the leaf in the directories of
#' that model and site (the site of a composed leaf with its `.site` suffix),
#' and with `VS30` also, the leaf of that velocity. A selector that is `NULL`
#' stands for a level that the path does not have. An unknown table, no file
#' that matches and several files that match stop the query naming them. The
#' contract is read and checked, and its paths resolved against `root`, as
#' [listProjectTables()] does, and the file is read with [readRDS()].
#'
#' Each element of `where` names a column and gives, as text, the values it
#' may take; a row is returned when every named column takes one of its
#' values. The text is converted to the type of the column, as the values
#' arrive from the command line: a number as JSON spells it (`"760"`,
#' `"0.16"`, `"1e-3"`) for a double column and a whole number for an integer
#' column, `"NA"` being a missing value in either; a text column compares
#' the text itself, so its levels are written as stored, `"mean"` or `"0.50"`
#' for `p`. Numbers match exactly: a decimal names its nearest double, so the
#' 17 significant digits of a stored value, as the JSON of a query writes
#' it, select that value. A column that the table does not have, a text that
#' does not convert and a value that its column never takes stop the query
#' naming them.
#'
#' @param file,root As for [listProjectTables()].
#' @param table Name of the product table.
#' @param modelID,siteID,VS30 `NULL`, or the directory name of that level
#'   of the file.
#' @param where Named list of non-empty character vectors, one per filtered
#'   column; `list()` keeps every row.
#' @param columns Names of the columns returned, in that order; `NULL`
#'   returns every column.
#' @return A data.table with the `columns` of the rows of the table that
#'   pass `where`, in their stored order and with their stored types.
#' @export
#' @examples
#' Root <- tempfile("project")
#' dir.create(file.path(Root, "data"), recursive = TRUE)
#' writeLines('{"path": {"data": "data"}}', file.path(Root, "esteva.json"))
#' # The global DEQTable that the deq step publishes, from the shipped fixture.
#' UHS <- readRDS(system.file("extdata", "deq.rds", package = "esteva"))
#' saveRDS(buildDEQTable(UHS), file.path(Root, "data", "DEQTable.Rds"))
#' queryProjectTable("esteva.json", root = Root, table = "DEQTable", modelID = NULL,
#'                   siteID = NULL, VS30 = NULL,
#'                   where = list(branch = "design-mixture", Standard = "ANCOLD", Tn = "0",
#'                                p = "mean", Bound = "upper"),
#'                   columns = c("Class", "Stage", "TR", "SaF.design"))
#' unlink(Root, recursive = TRUE)
queryProjectTable <- function(file, root, table, modelID, siteID, VS30, where, columns) {
  if (!is.character(table) || length(table) != 1L || is.na(table) || !nzchar(table)) {
    stop("table must be one table name")
  }
  if (!table %in% PRODUCTFILES$table) {
    stop("unknown table ", table, ": the tables are ", toString(unique(PRODUCTFILES$table)))
  }
  Selectors <- list(modelID = modelID, siteID = siteID, VS30 = VS30)
  for (Name in names(Selectors)) {
    Value <- Selectors[[Name]]
    if (!is.null(Value) && !(is.character(Value) && length(Value) == 1L && !is.na(Value) && nzchar(Value))) {
      stop(Name, " must be NULL or one directory name")
    }
  }
  if (!is.list(where) || is.data.frame(where) ||
      (length(where) && (is.null(names(where)) || anyNA(names(where)) || any(!nzchar(names(where))) ||
                           anyDuplicated(names(where)))) ||
      !all(vapply(where, function(x) is.character(x) && length(x) > 0L && !anyNA(x), logical(1L)))) {
    stop("where must be a list of non-empty character vectors named by distinct columns")
  }
  if (!is.null(columns) && (!is.character(columns) || !length(columns) || anyNA(columns) || anyDuplicated(columns))) {
    stop("columns must be NULL or distinct column names")
  }
  FILES <- .listProjectFiles(.readProcessContract(file, root, steps = character()))
  matchLevel <- function(level, value) if (is.null(value)) is.na(level) else !is.na(level) & level == value
  OK <- FILES$table == table & matchLevel(FILES$modelID, modelID) & matchLevel(FILES$siteID, siteID) &
    matchLevel(FILES$Vs30, VS30)
  Selection <- paste0(table, " with modelID = ", if (is.null(modelID)) "NULL" else modelID,
                      ", siteID = ", if (is.null(siteID)) "NULL" else siteID,
                      ", VS30 = ", if (is.null(VS30)) "NULL" else VS30)
  if (!any(OK)) stop("no product file of ", Selection)
  if (sum(OK) > 1L) stop("several product files of ", Selection, ": ", toString(FILES$path[OK]))
  Path <- FILES$path[OK]
  Table <- .readProjectTable(FILES$file[OK])
  if (!is.data.table(Table)) setDT(Table)
  Unknown <- setdiff(c(names(where), columns), names(Table))
  if (length(Unknown)) stop(Path, " has no column ", toString(Unknown))
  MASK <- rep_len(TRUE, nrow(Table))
  for (Name in names(where)) MASK <- MASK & .matchWhere(Table[[Name]], where[[Name]], name = Name, path = Path)
  COLS <- if (is.null(columns)) names(Table) else columns
  Table[MASK, COLS, with = FALSE]
}

# The rows of a product column that take any of the values given as text,
# converted to the type of the column; a value that the column never takes
# stops the query naming it, as the text gave it.
.matchWhere <- function(column, text, name, path) {
  Values <- if (is.character(column)) text else .convertWhere(text, column, name = name, path = path)
  MASK <- column %in% Values
  Unknown <- !Values %in% column[MASK]
  if (any(Unknown)) {
    stop("where.", name, " gives values that column ", name, " of ", path, " never takes: ", toString(text[Unknown]))
  }
  MASK
}

# Text as the numbers of a numeric column: "NA" is a missing value and any
# other text must be a number as JSON spells it, a whole number within R's
# integer range for an integer column. jsonlite parses the numbers because it
# rounds a decimal to the nearest double, which as.numeric() misses by a unit
# in the last place for some 17-digit texts where R's long double adds no
# precision.
.convertWhere <- function(text, column, name, path) {
  if (!is.numeric(column)) {
    stop("column ", name, " of ", path, " holds ", class(column)[[1L]], " values, which where does not filter")
  }
  Number <- text != "NA"
  Bad <- Number & !grepl(JSONNUMBER, text)
  OK <- Number & !Bad
  Values <- rep(NA_real_, length(text))
  if (any(OK)) {
    Values[OK] <- jsonlite::parse_json(paste0("[", paste(text[OK], collapse = ","), "]"), simplifyVector = TRUE)
  }
  if (is.integer(column)) {
    Bad <- Bad | OK & !(is.finite(Values) & Values == trunc(Values) & abs(Values) <= .Machine$integer.max)
  }
  if (any(Bad)) {
    stop("where.", name, " gives text that is not ", if (is.integer(column)) "a whole number" else "a number",
         " for column ", name, " of ", path, ": ", toString(text[Bad]))
  }
  if (is.integer(column)) as.integer(Values) else Values
}

# A number as JSON spells it.
JSONNUMBER <- "^-?(0|[1-9][0-9]*)([.][0-9]+)?([eE][+-]?[0-9]+)?$"
