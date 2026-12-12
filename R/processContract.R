# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The process contract is data, not code: esteva.json is parsed once and its
# values travel as parameters; no project file is ever evaluated. Exact JSON
# access helpers avoid `$` on JSON-derived lists because R partial matching
# can resolve missing keys.

.getJSONValue <- function(x, key, default = NULL) {
  Value <- x
  for (Part in key) {
    if (!is.list(Value) || !(Part %in% names(Value))) return(default)
    Value <- Value[[Part, exact = TRUE]]
  }
  Value
}

.isAbsolutePath <- function(path) {
  grepl("^(/|~)", path) |
    (.Platform$OS.type == "windows" &
       grepl("^([A-Za-z]:[/\\\\]|\\\\\\\\)", path))
}

# dirname() uses forward slashes on Windows, including for destinations that
# do not exist yet in a dry run. Compare those paths without requiring files.
.normalizeSeparators <- function(path) {
  if (.Platform$OS.type == "windows") return(chartr("\\", "/", path))
  path
}

.resolvePath <- function(path, root) {
  path <- as.character(path)
  if (length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("Path must be one non-empty string", call. = FALSE)
  }
  if (.isAbsolutePath(path)) return(path.expand(path))
  file.path(root, path)
}

# A missing root or contract is reported by name instead of surfacing as a
# raw path or connection error.
.resolveProjectRoot <- function(root) {
  root <- as.character(root)
  if (length(root) != 1L || is.na(root) || !nzchar(root)) {
    stop("root must be one non-empty string", call. = FALSE)
  }
  if (!dir.exists(root)) stop("Project root does not exist: ", root, call. = FALSE)
  normalizePath(root, winslash = "/", mustWork = TRUE)
}

# Directory of each key of the contract's path object that the project does
# not declare, relative to the project root. init writes the specs into
# the calcs and sites directories that process reads; pack builds its packages
# under run, and extract downloads into output, which process then reads.
PATHS <- c(run = "run", output = "output", uhs = "uhs", mce = "mce",
           disagg = "disagg", data = "data", calcs = "calcs", sites = "sites")

# The contract values that a step reads: a value is required exactly when a
# selected step reads it, and it has no default.
KEYSTEPS <- list(TR.gmdp = c("aep", "rmw"), uhsOQWeight = c("mce", "uhs"))

# Directory of every key of the path object, resolved against the project root.
# A key the project does not declare takes its PATHS directory. The file is
# named for the diagnostic only.
.resolveDirectories <- function(block, root, file) {
  Dirs <- character()
  InRoot <- identical(root, normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  for (Name in names(PATHS)) {
    Value <- .getJSONValue(block, Name, default = PATHS[[Name]])
    if (!is.character(Value) || length(Value) != 1L || is.na(Value) || !nzchar(Value)) {
      stop("path.", Name, " in ", file, " must be one non-empty string", call. = FALSE)
    }
    DIR <- .resolvePath(Value, root)
    # A path spelled relative in the contract keeps its spelling when the
    # project root is the working directory, so diagnostics and product
    # metadata carry the path as the contract spells it. Running against
    # another root absolutizes the paths.
    Dirs[[Name]] <- if (InRoot && !.isAbsolutePath(Value)) Value else DIR
  }
  Dirs
}

# The directories a project declares, for the verbs that need them without the
# rest of the contract. esteva.json is the root anchor: a root that has one is
# read exactly as processProject reads it, without selecting a step, so an
# invalid contract stops the verb instead of silently writing somewhere else,
# and a root without one accepts every PATHS directory.
.readProjectDirectories <- function(root) {
  Root <- .resolveProjectRoot(root)
  FILE <- file.path(Root, "esteva.json")
  if (!file.exists(FILE)) return(.resolveDirectories(setNames(list(), character()), Root, FILE))
  .readProcessContract("esteva.json", root = Root, steps = character())$dirs
}

# The project process contract: esteva.json at the project root, or the CONFIG
# given. Every directory of its path block is optional and takes its PATHS
# directory; TR.gmdp and uhsOQWeight have no default and are required exactly
# when one of the selected steps reads them (KEYSTEPS). Any other key, and a
# value of another JSON type, stops the run: a misspelled key never falls back
# to a default.
.readProcessContract <- function(file, root, steps) {
  Root <- .resolveProjectRoot(root)
  Path <- .resolvePath(file, Root)
  if (!file.exists(Path)) stop("Process contract not found: ", Path, call. = FALSE)
  Config <- tryCatch(jsonlite::read_json(Path, simplifyVector = FALSE),
                     error = function(e) {
                       stop("Process contract is not valid JSON: ", Path, "\n",
                            conditionMessage(e), call. = FALSE)
                     })
  if (!is.list(Config) || is.null(names(Config))) {
    stop("Process contract must be a JSON object: ", Path, call. = FALSE)
  }
  Unknown <- setdiff(names(Config), c("TR.gmdp", "uhsOQWeight", "path"))
  if (length(Unknown)) {
    stop("Unknown key in ", Path, ": ", paste(Unknown, collapse = ", "), call. = FALSE)
  }
  Block <- .getJSONValue(Config, "path", default = setNames(list(), character()))
  if (!is.list(Block) || is.null(names(Block))) {
    stop("path in ", Path, " must be a JSON object", call. = FALSE)
  }
  Unknown <- setdiff(names(Block), names(PATHS))
  if (length(Unknown)) {
    stop("Unknown key in ", Path, ": ", paste0("path.", Unknown, collapse = ", "), call. = FALSE)
  }
  Dirs <- .resolveDirectories(Block, Root, Path)
  for (Key in names(KEYSTEPS)) {
    Readers <- intersect(steps, KEYSTEPS[[Key]])
    if (length(Readers) && !Key %in% names(Config)) {
      stop(Key, " in ", Path, " is required by the step(s) ", paste(Readers, collapse = ", "), call. = FALSE)
    }
  }
  TR <- NULL
  if ("TR.gmdp" %in% names(Config)) {
    # Parsed without simplification, a JSON number is a length-one numeric and
    # an array an unnamed list.
    TR <- Config[["TR.gmdp"]]
    if (!is.list(TR)) TR <- as.list(TR)
    if (!length(TR) || !is.null(names(TR)) ||
        !all(vapply(TR, function(x) is.numeric(x) && length(x) == 1L, logical(1L)))) {
      stop("TR.gmdp in ", Path, " must be a number or a non-empty array of numbers", call. = FALSE)
    }
    TR <- as.numeric(unlist(TR))
    if (any(!is.finite(TR)) || any(TR <= 0)) {
      stop("Invalid TR.gmdp in ", Path, ": must contain only finite values > 0", call. = FALSE)
    }
    TR <- sort(unique(TR))
  }
  Weight <- NULL
  if ("uhsOQWeight" %in% names(Config)) {
    Weight <- Config[["uhsOQWeight"]]
    if (!is.numeric(Weight) || length(Weight) != 1L || !is.finite(Weight) || Weight < 0 || Weight > 1) {
      stop("uhsOQWeight in ", Path, " must be a number between 0 and 1", call. = FALSE)
    }
    Weight <- as.numeric(Weight)
  }
  list(root = Root, file = Path, dirs = Dirs,
       outputDir = Dirs[["output"]], uhsDir = Dirs[["uhs"]], mceDir = Dirs[["mce"]],
       disaggDir = Dirs[["disagg"]], dataDir = Dirs[["data"]],
       calcsDir = Dirs[["calcs"]], sitesDir = Dirs[["sites"]],
       returnPeriods = TR, oqWeight = Weight)
}
