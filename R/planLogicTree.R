# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Plan the logic-tree paths of a calculation
#'
#' Counts the paths of the source-model and GMM logic trees and decides
#' between enumerating them and sampling them, as `job.ini` declares it.
#' @param sourceTree Path of the source-model logic tree (XML).
#' @param GMMTree Path of the GMM logic tree (XML), as the packer assembles
#'   it from the recipe's seeds.
#' @param TRT Region codes of the recipe; a `gmpeModel` branch set counts when
#'   its region is one of them or is not declared.
#' @param logicTree The recipe's `job.logic_tree`, or `NULL`: it may fix
#'   `number_of_logic_tree_samples` (0 to `pathCount`) and
#'   `max_potential_paths` (at least `pathCount`).
#' @return A list with `sourcePathCount`, the number of paths of the source
#'   tree (the product of the branch counts of its branch sets);
#'   `GMMPathCount`, the same product over the included GMM branch sets;
#'   `pathCount`, their product; `TRT`, the sorted region codes; `included`,
#'   the included GMM branch sets (`type`, `id`, `applyToTRT`, `n`);
#'   `sampleCount`, the `number_of_logic_tree_samples` written to `job.ini`
#'   (0 enumerates every path); and `maxPaths`, the `max_potential_paths`
#'   bound, or `NA` without one. Counts are doubles; `sampleCount` and
#'   `maxPaths` keep the storage that `job.ini` prints. Reads the two files.
#' @details With `pathCount <= 30000` every path is enumerated and
#'   `maxPaths` is `max(30000, pathCount)`; above it `min(25000, pathCount)`
#'   paths are sampled.
#' @examples
#' Dir <- tempfile("trees")
#' dir.create(Dir)
#' branch <- function(id, model) paste0('<logicTreeBranch branchID="', id,
#'   '"><uncertaintyModel>', model,
#'   '</uncertaintyModel><uncertaintyWeight>0.5</uncertaintyWeight></logicTreeBranch>')
#' writeLines(c('<nrml xmlns="http://openquake.org/xmlns/nrml/0.5"><logicTree logicTreeID="sources">',
#'   '<logicTreeBranchSet uncertaintyType="sourceModel" branchSetID="models">',
#'   branch("a", "a.xml"), branch("b", "b.xml"),
#'   '</logicTreeBranchSet></logicTree></nrml>'), file.path(Dir, "ssmLT.xml"))
#' writeLines(c('<nrml xmlns="http://openquake.org/xmlns/nrml/0.5"><logicTree logicTreeID="gmm">',
#'   '<logicTreeBranchSet uncertaintyType="gmpeModel" branchSetID="asc"',
#'   ' applyToTectonicRegionType="Active Shallow Crust">',
#'   branch("g1", "[AbrahamsonEtAl2014]"), branch("g2", "[BooreEtAl2014]"),
#'   '</logicTreeBranchSet>',
#'   '<logicTreeBranchSet uncertaintyType="gmpeModel" branchSetID="scc"',
#'   ' applyToTectonicRegionType="Stable Shallow Crust">',
#'   branch("g3", "[Campbell2003]"), branch("g4", "[Tavakoli2005]"),
#'   '</logicTreeBranchSet></logicTree></nrml>'), file.path(Dir, "gmmLT.xml"))
#' # The SCC branch set does not count for a recipe of ASC sources only.
#' Plan <- planLogicTree(file.path(Dir, "ssmLT.xml"), file.path(Dir, "gmmLT.xml"),
#'                       TRT = "ASC")
#' Plan[c("sourcePathCount", "GMMPathCount", "pathCount", "sampleCount", "maxPaths")]
#' unlink(Dir, recursive = TRUE)
#' @export
planLogicTree <- function(sourceTree, GMMTree, TRT, logicTree = NULL) {
  Sets <- .readBranchSets(sourceTree)
  if (!length(Sets)) stop("No logicTreeBranchSet in SMLT: ", sourceTree, call. = FALSE)
  SourcePathCount <- prod(vapply(Sets, `[[`, 0L, "n"))
  Sets <- Filter(function(x) x$type == "gmpeModel", .readBranchSets(GMMTree))
  if (!length(Sets)) stop("No gmpeModel branchsets in gmmLT: ", GMMTree, call. = FALSE)
  Sets <- Filter(function(x) is.na(x$applyToTRT) || !nzchar(x$applyToTRT) || x$applyToTRT %in% TRT, Sets)
  GMMPathCount <- prod(vapply(Sets, `[[`, 0L, "n"))
  PathCount <- SourcePathCount * GMMPathCount
  # The storage of each count is the one that prints the reference job.ini bytes.
  Plan <- list(sourcePathCount = SourcePathCount, GMMPathCount = GMMPathCount, pathCount = PathCount,
               TRT = sort(TRT), included = Sets, sampleCount = 0L, maxPaths = max(MAXPATHS, PathCount))
  if (PathCount > MAXPATHS) {
    Plan$sampleCount <- min(NSAMPLES, PathCount)
    Plan$maxPaths <- NA_real_
  }
  .applyLogicTreeOverrides(Plan, logicTree)
}

# Branch sets of a logic tree: uncertainty type, identifier, region (through
# TRTMAP) and number of branches.
.readBranchSets <- function(path) {
  Document <- read_xml(path)
  lapply(xml_find_all(Document, ".//*[local-name()='logicTreeBranchSet']"), function(Node) {
    Region <- xml_attr(Node, "applyToTectonicRegionType")
    if (!is.na(Region) && !is.na(TRTMAP[Region])) Region <- unname(TRTMAP[Region])
    list(type = xml_attr(Node, "uncertaintyType") %||% "",
         id = xml_attr(Node, "branchSetID") %||% "",
         applyToTRT = Region,
         n = length(xml_find_all(Node, ".//*[local-name()='logicTreeBranch']")))
  })
}

# The keys a recipe may set in job.logic_tree.
.checkLogicTreeKeys <- function(logicTree, check) {
  Unknown <- setdiff(names(logicTree), c("number_of_logic_tree_samples", "max_potential_paths"))
  check(!length(Unknown), paste0("unsupported job.logic_tree keys: ", paste(Unknown, collapse = ", ")))
}

.applyLogicTreeOverrides <- function(plan, logicTree) {
  if (is.null(logicTree)) return(plan)
  fail <- function(message) stop("calc.json: ", message, call. = FALSE)
  .checkLogicTreeKeys(logicTree, function(ok, message) if (!ok) fail(message))
  Samples <- logicTree[["number_of_logic_tree_samples"]]
  Bound <- logicTree[["max_potential_paths"]]
  if (!is.null(Samples)) {
    n <- as.integer(Samples)
    if (is.na(n) || n < 0L) fail("job.logic_tree.number_of_logic_tree_samples must be >= 0")
    if (n > plan$pathCount) {
      fail(paste0("job.logic_tree.number_of_logic_tree_samples (", n, ") exceeds potential paths (",
                  plan$pathCount, ")"))
    }
    plan$sampleCount <- n
    if (n > 0L) plan$maxPaths <- NA_real_
  }
  if (!is.null(Bound)) {
    n <- as.integer(Bound)
    if (is.na(n) || n < plan$pathCount) {
      fail(paste0("job.logic_tree.max_potential_paths must be >= potential paths (", plan$pathCount, ")"))
    }
    plan$maxPaths <- n
  }
  if (is.null(Bound) && !is.null(Samples) && plan$sampleCount == 0L) {
    plan$maxPaths <- max(MAXPATHS, plan$pathCount)
  }
  plan
}
