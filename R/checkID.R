# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# One identifier that follows IDPATTERN, or an error that names it.
.checkID <- function(x, label) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !grepl(IDPATTERN, x)) {
    stop("Invalid ", label, ": ", paste(x, collapse = ", "), call. = FALSE)
  }
  invisible(x)
}
