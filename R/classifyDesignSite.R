# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Lower bounds in m/s of the design site classes above class E (ASCE/SEI
# 7-22 Table 20.2-1, its ft/s bounds rounded to m/s as in the reference products):
# a class holds the velocities above its bound up to the next one, and class
# E those at or below 152 m/s. The one table of these bounds: the reading of
# Table 21.2-1 and the T* window of Section 21.4 (lower bound of class C)
# both read it (AN6 (e)).
DESIGNCLASSES <- c(DE = 152, D = 213, CD = 305, C = 442, BC = 640, B = 914, A = 1524)

.classifyDesignSite <- function(VS30) {
  c("E", names(DESIGNCLASSES))[1L + findInterval(VS30, DESIGNCLASSES, left.open = TRUE)]
}
