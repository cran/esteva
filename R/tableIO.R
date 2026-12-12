# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# A product that does not declare its own semantics forces every consumer to
# read the producer's source. That has already cost us: AEPSTable's `AEP` column
# is a rate and not a probability, its providerID normalization has to be
# mirrored character by character or rows silently fail to join, and the top-50
# truncation is invisible in the table. `meta` travels with the object as an
# attribute, so a consumer sees it by reading the product.
#
# `attr` does not alter the data.table, so a consumer that ignores it is
# unaffected and every existing product keeps loading unchanged.
.writeTable <- function(DT, path, meta = NULL) {
  if (!is.null(meta)) attr(DT, "oqt") <- meta
  saveRDS(DT, path)
  invisible(path)
}

# `producer` and `units` are the two that are never derivable from the table
# itself; the rest are filled where they apply.
.buildTableMetadata <- function(producer, units = NULL, keyRule = NULL,
                       selection = NULL, engine = NULL, inputs = NULL) {
  OUT <- list(
    producer = producer,
    esteva = as.character(utils::packageVersion("esteva")),
    written = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
  for (N in c("units", "keyRule", "selection", "engine", "inputs")) {
    V <- get(N)
    if (!is.null(V)) OUT[[N]] <- V
  }
  OUT
}

.buildScenarioMetadata <- function() {
  .buildTableMetadata(
    producer = "mce / runMCE.R",
    units = c(
      Mw = "moment magnitude (fixed per scenario)",
      Repi = "km; median over scenario variants",
      Rrup.min = "km; min over scenario variants",
      Rrup.max = "km; max over scenario variants",
      zhyp.min = "km; hypocentral depth (spec zhyp), min over variants",
      zhyp.max = "km; hypocentral depth (spec zhyp), max over variants",
      dip.min = "degrees; min over variants",
      dip.max = "degrees; max over variants",
      variants.n = "count of rupture geometry variants",
      models.n = "count of GMM branches of the scenario TRT tree"
    ),
    keyRule = "one row per (ID, siteID); TRT is an attribute, not identity"
  )
}
