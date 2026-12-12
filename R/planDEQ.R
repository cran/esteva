# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The deq step: buildDEQTable() of the global UHSTable, which must exist when
# the step is planned, on disk or built by an earlier step of a dry run,
# becomes the global DEQTable.
.planDEQ <- function(contract, selection, built) {
  Input <- file.path(contract$dataDir, "UHSTable.Rds")
  .requireProducts(Input, built)
  list(step = "deq", cells = list(),
       destinations = .buildDestinations("deq", 0L, NA_character_, NA_character_, NA_character_, "DEQTable",
                                         contract$dataDir, contract$root),
       produce = NULL,
       assemble = function(built) list(tables = list(DEQTable = buildDEQTable(UHS = .readDestination(Input, built)))))
}
