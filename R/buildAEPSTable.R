# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Build the annual exceedance rates by source of one classical cell
#'
#' Reproduces, with the name of the product, the leaf
#' `uhs/<modelID>/<siteID>/<Vs30>/AEPSTable.Rds` that the `saep` step of
#' esteva publishes from the engine's `mean_rates_by_src` export
#' (chapter "Source-resolved products"): the rates of the sources of each
#' provider are summed, and more than `MAXSOURCES` (50) contributing sources
#' keep the named sources and collapse the rest into `Background`, or, without
#' named sources, keep the 50 sources with the largest summed `|afoe|`.
#' @param rates Table of the export: `source_id` (or `src_id`), `imt`, `iml`
#'   (g) and `afoe` (or `rate`), the annual exceedance rate. Other columns are
#'   ignored.
#' @param IT Investigation time in years, from the cell's total hazard
#'   curves.
#' @param modelID,siteID Model and site identifiers of the cell.
#' @param VS30 Velocity of the cell in m/s.
#' @param lon,lat Site coordinates in degrees; a non-finite value becomes
#'   `NA`.
#' @param namedSources The named source identifiers of the source model
#'   ([selectNamedSources()]), or `NULL` when they are unknown.
#' @return A list. `AEPSTable`: a new data.table with `ID`, `siteID`,
#'   `providerID` (the identifier before `!`, `:` or `;`, or `Background`),
#'   `lon`, `lat`, `depth` (0), `imt`, `Tn` (s), `Sa` (g), `POE` (probability
#'   over `ITo`), `AEP` (1/year, an annual rate, not a probability), `TR`
#'   (`1 / AEP`, years), `p` (`"mean"`), `ITo`, `Vref` and `Vs30`, one row per
#'   provider, IMT and level with finite positive `Sa` and `AEP`, ordered by
#'   `imt`, `providerID` and `Sa`. `selection`: the text that the product
#'   metadata carries, as in the reference products, except that a truncation
#'   says that no named sources were given and names no cause.
#' @details Stops when a column is missing and when an IMT is neither PGA
#'   nor SA(T). Reads and writes nothing; `rates` is not modified.
#' @examples
#' Rates <- data.frame(source_id = c("A:1", "A:2"), imt = "PGA", iml = .1, afoe = c(.01, .02))
#' buildAEPSTable(Rates, IT = 50, modelID = "M", siteID = "S", VS30 = 760, lon = -70, lat = -30)
#' @export
buildAEPSTable <- function(rates, IT, modelID, siteID, VS30, lon, lat, namedSources = NULL) {
  DT <- as.data.table(rates)
  ModelID <- modelID
  SiteID <- siteID
  Velocity <- VS30
  ITo <- IT
  if ("src_id" %in% names(DT) && !"source_id" %in% names(DT)) setnames(DT, "src_id", "source_id")
  if ("rate"   %in% names(DT) && !"afoe"      %in% names(DT)) setnames(DT, "rate",   "afoe")
  # Only the columns of the export enter the expressions below, where any
  # other column would hide the local value of the same name.
  Required <- c("source_id", "imt", "iml", "afoe")
  if (!all(Required %in% names(DT))) {
    stop("rates is missing columns: ", paste(setdiff(Required, names(DT)), collapse = ", "))
  }
  DT <- DT[, Required, with = FALSE]
  DT[, afoe := as.numeric(afoe)]

  SourceCount <- uniqueN(DT$source_id)

  Selection <- "complete (no source-count threshold crossed)"

  if (SourceCount > MAXSOURCES) {
    AUX <- namedSources

    if (!is.null(AUX)) {
      DT[!source_id %in% AUX, source_id := "Background"]
      .inform("moduleDetail", "Named sources kept, remainder collapsed to Background: ", SourceCount, " -> ",
              uniqueN(DT$source_id), " providerIDs", operation = "buildAEPSTable", count = uniqueN(DT$source_id))
      Selection <- sprintf(
        "named sources kept, remainder collapsed to Background (%d -> %d providerIDs); mass preserved",
        SourceCount, uniqueN(DT$source_id))
    } else {
      AUX <- DT[, .(Total = sum(abs(afoe))), by = source_id]
      setorder(AUX, -Total)
      AUX <- AUX$source_id[seq_len(min(MAXSOURCES, nrow(AUX)))]
      DT <- DT[source_id %in% AUX]
      .inform("moduleDetail", "Filtered: ", SourceCount, " -> ", length(AUX), " (top-N fallback)",
              operation = "buildAEPSTable", count = length(AUX))
      # The table is a truncated ranking, not the source set. Say so in the
      # product: a consumer asking "which sources are near the site" gets a
      # wrong answer from it, and nothing else in the table reveals the cut.
      Selection <- sprintf(
        "TRUNCATED: top-%d of %d by sum(abs(afoe)); no named sources were given; discarded mass NOT represented",
        length(AUX), SourceCount)
    }
  }

  DT[, providerID := .extractProviderID(source_id)]
  DT[, Tn := .resolveIMTPeriod(imt)]
  DT[, Sa := as.numeric(iml)]
  DT[, AEP := afoe]
  DT[, POE := 1 - exp(-AEP * ITo)]
  DT[, TR := 1 / AEP]
  DT[, p := "mean"]
  DT[, ID := ModelID]
  DT[, siteID := SiteID]
  DT[, Vref := Velocity]
  DT[, Vs30 := Velocity]
  DT[, ITo := ITo]

  DT <- DT[is.finite(Sa) & Sa > 0 & is.finite(AEP) & AEP > 0 & is.finite(TR) & TR > 0]

  DT <- DT[, .(AEP = sum(AEP)), by = .(ID, siteID, providerID, imt, Tn, Sa, p, ITo, Vref, Vs30)]
  DT[, POE := 1 - exp(-AEP * ITo)]
  DT[, TR := 1 / AEP]

  DT[, lon := if (is.finite(lon)) lon else NA_real_]
  DT[, lat := if (is.finite(lat)) lat else NA_real_]
  DT[, depth := 0]

  setcolorder(DT, c(
    "ID", "siteID", "providerID", "lon", "lat", "depth",
    "imt", "Tn", "Sa", "POE", "AEP", "TR",
    "p", "ITo", "Vref", "Vs30"
  ))
  setorder(DT, imt, providerID, Sa)

  list(AEPSTable = DT, selection = Selection)
}
