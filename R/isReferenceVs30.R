# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The single test "this velocity is the reference condition", with one
# tolerance: the one of the UHS reference test that built the reference products.
VREFTOL <- 1e-12

.isReferenceVs30 <- function(VS30, Vref) abs(VS30 - Vref) <= VREFTOL
