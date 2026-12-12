# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Helpers shared by the packer and the specification readers.

`%||%` <- function(a, b) if (!is.null(a)) a else b

.readJSON <- function(path) {
  # fromJSON would parse a missing path as JSON text.
  if (!file.exists(path)) stop("Specification file not found: ", path)
  fromJSON(path, simplifyVector=TRUE, simplifyDataFrame=FALSE, simplifyMatrix=FALSE)
}

.injectToken <- function(iniText, key, value) {
  m <- regexpr("(?ms)^\\[general\\].*?(?=^\\[|\\Z)", iniText, perl=TRUE)
  if (m == -1L) stop("job.ini missing [general] section")
  block <- substr(iniText, m, m + attr(m,"match.length") - 1L)
  dm    <- regexpr("(?m)^\\s*description\\s*=\\s*(.*)$", block, perl=TRUE)
  if (dm == -1L) stop("job.ini missing description in [general]")
  cs  <- attr(dm, "capture.start"); cl <- attr(dm, "capture.length")
  desc <- trimws(substr(block, cs, cs + cl - 1L))
  AUX  <- paste0("(?i)\\b", key, "\\s*=\\s*[^\\s\\.]+")
  AUX  <- if (grepl(AUX, desc, perl=TRUE))
             gsub(AUX, paste0(key, "=", value), desc, perl=TRUE)
           else
             paste0(sub("\\.$","", trimws(desc)), " ", key, "=", value, ".")
  AUX  <- sub("(?m)^\\s*description\\s*=\\s*.*$",
              paste0("description = ", AUX), block, perl=TRUE)
  paste0(substr(iniText, 1L, m-1L), AUX,
         substr(iniText, m + attr(m,"match.length"), nchar(iniText)))
}
