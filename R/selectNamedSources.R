# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Source-first tables keep at most this many named sources; the remainder is
# collapsed to Background or, without a source model to read, truncated.
MAXSOURCES <- 50L

# The model files a source-model tree names: the tokens of every
# uncertaintyModel of a branch that names an .xml file, split on white space
# and kept when they end in .xml or .nrml. A source model may be split into
# several files named in one branch, and the paths are relative to the tree's
# own directory.
.listTreeModels <- function(sourceTree) {
  Tree <- xml2::read_xml(sourceTree)
  NS <- xml2::xml_ns(Tree)
  Branches <- xml2::xml_find_all(
    Tree, ".//d1:logicTreeBranch[d1:uncertaintyModel[contains(text(),'.xml')]]", NS
  )
  FILES <- unlist(lapply(Branches, function(b) {
    trimws(strsplit(xml2::xml_text(
      xml2::xml_find_first(b, "d1:uncertaintyModel", NS)), "[[:space:]]+")[[1L]])
  }))
  unique(FILES[grepl("[.](xml|nrml)$", FILES)])
}

#' Select the named sources of a source-model tree
#'
#' A model file of the tree names its contributing sources when it holds
#' between one and fifty of them; with more, its sources are collapsed into
#' Background by the caller. Each file of a split source model is counted
#' on its own.
#' @param sourceTree Path of the source-model logic tree (XML), on disk or in
#'   a copy extracted from a run package; the model files are resolved
#'   against its directory.
#' @param sourceIDs Character vector of the identifiers of the contributing
#'   sources.
#' @return Character vector of the named source identifiers, unique, in the
#'   order of the tree's files and of their first appearance in each file;
#'   `character()` when no file qualifies. Messages list the named and bulk files.
#' @details Reads the tree and its model files. Stops when the tree does not
#'   exist.
#' @examples
#' Dir <- tempfile()
#' dir.create(Dir)
#' writeLines(c('<nrml xmlns="http://openquake.org/xmlns/nrml/0.5"><logicTree>',
#'   '<logicTreeBranchSet uncertaintyType="sourceModel"><logicTreeBranch>',
#'   '<uncertaintyModel>faults.xml</uncertaintyModel>',
#'   '<uncertaintyWeight>1</uncertaintyWeight></logicTreeBranch>',
#'   '</logicTreeBranchSet></logicTree></nrml>'), file.path(Dir, "ssmLT.xml"))
#' writeLines('<pointSource id="F1" name="F1"/>', file.path(Dir, "faults.xml"))
#' selectNamedSources(file.path(Dir, "ssmLT.xml"), c("F1", "G1"))
#' unlink(Dir, recursive = TRUE)
#' @export
selectNamedSources <- function(sourceTree, sourceIDs) {
  Tree <- path.expand(sourceTree)
  if (!file.exists(Tree)) stop("Source model tree not found: ", sourceTree)
  FILES <- file.path(dirname(Tree), .listTreeModels(Tree))
  FILES <- FILES[file.exists(FILES)]
  OUT <- character()
  for (FILE in FILES) {
    Lines <- readLines(FILE, warn = FALSE)
    IDs <- unlist(regmatches(Lines, gregexpr('id="[^"]*"', Lines)))
    IDs <- unique(sub('^id="', '', sub('"$', '', IDs)))
    IDs <- IDs[IDs %in% sourceIDs]
    if (length(IDs) > MAXSOURCES) {
      .inform("moduleDetail", "Bulk source model: ", basename(FILE), " (", length(IDs),
              " contributing sources -> collapse)", operation = "selectNamedSources", path = FILE, count = length(IDs))
      next
    }
    if (!length(IDs)) next
    OUT <- c(OUT, IDs)
    .inform("moduleDetail", "Named source model: ", basename(FILE), " (", length(IDs), " contributing sources)",
            operation = "selectNamedSources", path = FILE, count = length(IDs))
  }
  unique(OUT)
}
