# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Read a site specification
#'
#' Reads and validates `site.json`: the site identity, its coordinates and the
#' velocities of its cells.
#' @param path Path of the site specification; its file name is
#'   `<siteID>.json`.
#' @return A list with `siteID` (text, equal to the file name), `lon` and
#'   `lat` (degrees), `vs30` (the cell velocities in m/s, as distinct positive
#'   integers), and `siteParamsModel` and `siteParams` as the file declares
#'   them (`NULL` when absent). Reads `path`; writes nothing.
#' @details Stops with the file name and the datum when `siteID` is missing,
#'   is not an identifier or differs from the file name; when `lon` or `lat`
#'   is missing, not numeric or out of range; when `vs30` is empty or holds a
#'   value that is not a positive integer, or repeats one; and when
#'   `siteParamsModel` names no supported model.
#' @examples
#' Dir <- tempfile("sites")
#' dir.create(Dir)
#' FILE <- file.path(Dir, "openpit.json")
#' writeLines('{"siteID": "openpit", "lon": -67.728, "lat": -24.582,
#'   "vs30": [180, 270, 360, 560, 760, 1250], "siteParamsModel": "hybrid",
#'   "siteParams": {"reference_vs30_type": "inferred"}}', FILE)
#' str(readSiteSpecification(FILE))
#' unlink(Dir, recursive = TRUE)
#' @export
readSiteSpecification <- function(path) {
  Site <- .readJSON(path)
  check <- function(ok, message) if (!isTRUE(ok)) stop(path, ": ", message, call. = FALSE)
  ID <- Site[["siteID"]]
  check(!is.null(ID), "missing siteID")
  tryCatch(.checkID(ID, "siteID"), error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
  Name <- sub("\\.json$", "", basename(path))
  check(identical(ID, Name), paste0("siteID '", ID, "' != filename basename '", Name, "'"))
  Lon <- Site[["lon"]]
  Lat <- Site[["lat"]]
  check(!is.null(Lon), "missing lon")
  check(!is.null(Lat), "missing lat")
  check(is.numeric(Lon) && length(Lon) == 1L && abs(Lon) <= 180, "lon out of range")
  check(is.numeric(Lat) && length(Lat) == 1L && abs(Lat) <= 90, "lat out of range")
  Vs30 <- Site[["vs30"]]
  check(length(Vs30) > 0L, "missing/empty vs30")
  check(is.numeric(Vs30) &&
          all(is.finite(Vs30) & Vs30 > 0 & Vs30 <= .Machine$integer.max & Vs30 == trunc(Vs30)),
        "vs30 entries must be positive integers")
  check(!anyDuplicated(Vs30), "vs30 has duplicates")
  Model <- Site[["siteParamsModel"]]
  if (!is.null(Model)) {
    check(Model %in% c("hybrid", "japan", "california", "china", "italy", "turkey"),
          paste0("invalid siteParamsModel: '", Model, "'"))
  }
  list(siteID = ID, lon = Lon, lat = Lat, vs30 = as.integer(Vs30),
       siteParamsModel = Model, siteParams = Site[["siteParams"]])
}
