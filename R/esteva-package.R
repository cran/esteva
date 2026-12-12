# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Seismic hazard processing
#'
#' Functions for constructing and checking hazard products from explicit
#' tables and engine exports.
#' Site-response calculations use the `newmark` package.
#'
#' @keywords internal
#' @import data.table
#' @importFrom stats approx median pnorm qnorm setNames uniroot
#' @importFrom utils read.csv read.table unzip zip
#' @importFrom jsonlite fromJSON write_json
#' @importFrom digest digest
#' @import xml2
"_PACKAGE"
