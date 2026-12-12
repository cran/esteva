# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Sign a prepared OpenQuake package
#'
#' Computes `OQT_SIG`, the signature by which the server's calculations
#' identify a package: equal inputs give one signature, whatever the time
#' stamps of the files or the description of the calculation.
#' @param dir Directory of a prepared package (the staging of one cell).
#' @return The signature, 16 hexadecimal characters: the start of the SHA-256
#'   of, for each file in sorted order, its path relative to `dir`, a NUL
#'   byte, the text of `job.ini` with every `description` line neutralized or
#'   the hexadecimal SHA-256 of any other file, and a NUL byte. Reads `dir`;
#'   writes nothing.
#' @examples
#' Dir <- tempfile("package")
#' dir.create(Dir)
#' writeLines("<nrml/>", file.path(Dir, "ssmLT.xml"))
#' writeLines(c("[general]", "description = first run"), file.path(Dir, "job.ini"))
#' signPackage(Dir)
#' # The description of the calculation does not enter the signature.
#' writeLines(c("[general]", "description = second run"), file.path(Dir, "job.ini"))
#' signPackage(Dir)
#' unlink(Dir, recursive = TRUE)
#' @export
signPackage <- function(dir) {
  substr(.digestPackage(dir), 1L, 16L)
}

# The full SHA-256 that OQT_SIG abbreviates.
.digestPackage <- function(dir) {
  if (!dir.exists(dir)) stop("Package directory not found: ", dir, call. = FALSE)
  FILES <- sort(list.files(dir, recursive = TRUE, full.names = TRUE))
  if (!length(FILES)) stop("Package directory is empty: ", dir, call. = FALSE)
  Paths <- .resolveRelativePaths(FILES, dir)
  AUX <- raw(0L)
  for (i in seq_along(FILES)) {
    AUX <- c(AUX, charToRaw(Paths[[i]]), as.raw(0x00))
    if (Paths[[i]] == "job.ini") {
      Text <- paste(readLines(FILES[[i]], warn = FALSE), collapse = "\n")
      Text <- gsub("(?im)^\\s*description\\s*=\\s*.*$", "description = <IGNORED_FOR_SIGNATURE>", Text, perl = TRUE)
      AUX <- c(AUX, charToRaw(Text))
    } else {
      AUX <- c(AUX, charToRaw(digest(file = FILES[[i]], algo = "sha256", serialize = FALSE)))
    }
    AUX <- c(AUX, as.raw(0x00))
  }
  digest(AUX, algo = "sha256", serialize = FALSE)
}

# Paths of files under a root, relative to it with "/" separators. The root
# is a fixed prefix, never a pattern, so metacharacters in a path are text.
.resolveRelativePaths <- function(files, root) {
  Prefix <- paste0(normalizePath(root, winslash = "/", mustWork = TRUE), "/")
  Files <- normalizePath(files, winslash = "/", mustWork = TRUE)
  Outside <- Files[!startsWith(Files, Prefix)]
  if (length(Outside)) stop("Path outside ", root, ": ", Outside[[1L]], call. = FALSE)
  substring(Files, nchar(Prefix) + 1L)
}
