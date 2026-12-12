# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The mcer step: buildASCETable() of the global UHSTable, MCETable and
# ScenarioTable, which must exist when the step is planned, on disk or built
# by an earlier step of a dry run, becomes the global ASCETable.
.planMCER <- function(contract, selection, built) {
  Inputs <- file.path(contract$dataDir, c("UHSTable.Rds", "MCETable.Rds", "ScenarioTable.Rds"))
  .requireProducts(Inputs, built)
  list(step = "mcer", cells = list(),
       destinations = .buildDestinations("mcer", 0L, NA_character_, NA_character_, NA_character_, "ASCETable",
                                         contract$dataDir, contract$root),
       produce = NULL,
       assemble = function(built) {
         list(tables = list(ASCETable = buildASCETable(UHS = .readDestination(Inputs[[1L]], built),
                                                       MCE = .readDestination(Inputs[[2L]], built),
                                                       scenario = .readDestination(Inputs[[3L]], built))))
       })
}
