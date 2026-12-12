# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Package constants of the OpenQuake interface, one owner each.

# Canonical tectonic-region codes of a recipe, in the order the GMM tree is
# assembled.
TRTS <- c("ASC", "SCC", "SIF", "SIS", "SIS30", "SIS55")

# Region names of logic-tree branch sets, mapped before they are compared
# with the regions of a recipe.
TRTMAP <- c(
  "Active Shallow Crust"                      = "ASC",
  "Active Shallow Crust EMME"                 = "ASC",
  "TECTONIC_REGION_TYPE_ACTIVE_SHALLOW_CRUST" = "ASC",
  "Active Shallow Crust (EMME)"               = "ASC",
  "Stable Shallow Crust"                      = "SCC",
  "Stable Continental Crust"                  = "SCC",
  "Stable Continental Region"                 = "SCC",
  "TECTONIC_REGION_TYPE_STABLE_CONTINENTAL"   = "SCC",
  "TECTONIC_REGION_TYPE_STABLE_SHALLOW_CRUST" = "SCC",
  "TECTONIC_REGION_TYPE_SUBDUCTION_INTERFACE" = "Subduction Interface",
  "TECTONIC_REGION_TYPE_SUBDUCTION_INTRASLAB" = "Subduction IntraSlab",
  "Subduction Intraslab"                      = "Subduction IntraSlab",
  "Subduction IntraSlab"                      = "Subduction IntraSlab",
  "Subduction Interface"                      = "Subduction Interface",
  "Subduction IntraSlab30"                    = "Subduction IntraSlab30",
  "Subduction IntraSlab55"                    = "Subduction IntraSlab55"
)

# Logic trees with at most MAXPATHS potential paths are enumerated; larger
# ones are sampled with NSAMPLES samples.
MAXPATHS <- 30000L
NSAMPLES <- 25000L

# Reference rock velocity in m/s; its directory token is format(VREF).
VREF <- 760

# The [erf] discretization, in the order job.ini writes it: a key the
# recipe's job.erf does not declare takes its value here.
ERF <- list(rupture_mesh_spacing = 2.0, complex_fault_mesh_spacing = 10.0, width_of_mfd_bin = 0.1,
            area_source_discretization = 5.0)

# truncation_level of a classical or disaggregation recipe that declares none.
TRUNCATION <- 3

NRMLNS <- "http://openquake.org/xmlns/nrml/0.4"

# The classical IMT grid: the names come from here and imtl
# supplies the levels. The padding is part of the job.ini bytes hashed into
# OQT_SIG, so it must not change.
IMTLINES <- c(
  "    \"PGA\"      : logscale(1e-5, 5, 40),",
  "    \"SA(0.05)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.075)\": logscale(1e-5, 5, 40),",
  "    \"SA(0.10)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.12)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.15)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.18)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.20)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.22)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.25)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.28)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.30)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.35)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.40)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.45)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.50)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.60)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.70)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.75)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.85)\" : logscale(1e-5, 5, 40),",
  "    \"SA(0.90)\" : logscale(1e-5, 5, 40),",
  "    \"SA(1.00)\" : logscale(1e-5, 5, 40),",
  "    \"SA(1.25)\" : logscale(1e-5, 5, 40),",
  "    \"SA(1.50)\" : logscale(1e-5, 5, 40),",
  "    \"SA(1.75)\" : logscale(1e-5, 5, 40),",
  "    \"SA(2.00)\" : logscale(1e-5, 5, 40),",
  "    \"SA(2.50)\" : logscale(1e-5, 5, 40),",
  "    \"SA(3.00)\" : logscale(1e-5, 5, 40),",
  "    \"SA(3.50)\" : logscale(1e-5, 5, 40),",
  "    \"SA(4.00)\" : logscale(1e-5, 5, 40),",
  "    \"SA(4.50)\" : logscale(1e-5, 5, 40),",
  "    \"SA(5.00)\" : logscale(1e-5, 5, 40)}"
)

# The names of the IMTLINES measures, in their order: the IMTs of a recipe
# that declares none.
IMTS <- sub('.*"([^"]+)".*', "\\1", IMTLINES)

# The single identifier rule of sites, models and scenarios: a letter followed
# by letters, digits, `_` or `-`.
IDPATTERN <- "^[A-Za-z][A-Za-z0-9_-]*$"
