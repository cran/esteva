# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The scenario coverage of a site's spectral grid: the scenario and site
# pairs of the spectra (the ID without .oq or .site) are those declared, and
# every declared pair has every (Vs30, Tn, p) of its site. Invisible TRUE, or
# an error naming the first missing coordinate; the inputs are not modified.
# buildMCETable and the mce step call it.
.checkScenarioGrid <- function(scenario, spectra) {
  scenario <- as.data.table(scenario)
  spectra <- as.data.table(spectra)
  Declared <- unique(scenario[, .(
    scenarioID = as.character(ID),
    siteID = as.character(siteID)
  )])
  Actual <- unique(spectra[, .(
    scenarioID = sub("[.](oq|site)$", "", as.character(ID)),
    siteID = as.character(siteID),
    Vs30, Tn, p
  )])
  ActualPairs <- unique(Actual[, .(scenarioID, siteID)])
  if (!fsetequal(Declared, ActualPairs)) {
    stop("ScenarioTable and MCE spectrum scenario coverage differ")
  }
  Cells <- unique(Actual[, .(siteID, Vs30, Tn, p)])
  Expected <- merge(Declared, Cells, by = "siteID", allow.cartesian = TRUE, sort = FALSE)
  setcolorder(Expected, names(Actual))
  Missing <- fsetdiff(Expected, Actual)
  if (nrow(Missing)) {
    First <- Missing[1L]
    stop(
      "MCE scenario spectrum grid is incomplete: ",
      "scenarioID=", First$scenarioID,
      ", siteID=", First$siteID,
      ", Vs30=", First$Vs30,
      ", Tn=", First$Tn,
      ", p=", First$p
    )
  }
  invisible(TRUE)
}
