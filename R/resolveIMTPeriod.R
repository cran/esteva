# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The single rule from an intensity measure to its period Tn, in s: 0 for
# PGA, T for SA(T); any other measure is rejected by name, so a reader never
# assigns a period it cannot justify. Its Python twin is _resolveIMTPeriod of
# lib/exec/scenario_inputs.py, with the same conformance table.
.resolveIMTPeriod <- function(IMT) {
  IMT <- as.character(IMT)
  Period <- rep(NA_real_, length(IMT))
  Period[IMT == "PGA"] <- 0
  OK <- grepl("^SA\\(([0-9]*\\.)?[0-9]+\\)$", IMT)
  Period[OK] <- as.numeric(sub("^SA\\((.*)\\)$", "\\1", IMT[OK]))
  Bad <- IMT[is.na(Period)]
  if (length(Bad)) stop("unsupported IMT '", Bad[[1L]], "'; only PGA and SA(T) are admitted", call. = FALSE)
  Period
}
