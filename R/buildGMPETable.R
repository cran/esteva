# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Build the GMPETable rows of one gmpe recipe
#'
#' Turns the grid of [evaluateGMMGrid()] into model quantiles and the
#' analytic weighted ensemble of the branches.
#' @param grid Grid table with `Mw`, `Repi`, `dep`, `gsim`, `w`, `IMT`, `muLn`
#'   and `sigmaLn` (natural-log parameters of the acceleration in g).
#' @param modelID Recipe identifier.
#' @param TRT Tectonic region type label.
#' @param VS30 Site velocity of the recipe (m/s).
#' @return data.table with `ID`, `TRT`, `model`, `Mw`, `Repi` (km), `dep`
#'   (km), `Tn` (s; 0 for PGA), `p`, `Sa` (g), `Vs30` and `Vref` (m/s, both the
#'   recipe velocity), ordered by `ID`, `model`, `dep`, `Mw`, `Repi`, `Tn` and
#'   `p`. Each branch has the quantiles `p` 0.16, 0.50 and 0.84 of its
#'   lognormal; the `ensemble` rows have the seven quantiles of the weighted
#'   mixture of the branches and its analytic mean. The input is not
#'   modified and no files are used.
#' @details `sigmaLn` is floored at 1e-12 before use. Stops on an IMT other
#'   than PGA and SA(T).
#' @examples
#' Grid <- data.frame(Mw = 6, Repi = 1, dep = 10, gsim = "G", w = 1,
#'                    IMT = "PGA", muLn = log(.2), sigmaLn = .4)
#' buildGMPETable(Grid, modelID = "M", TRT = "SCC", VS30 = 760)
#' @export
buildGMPETable <- function(grid, modelID, TRT, VS30) {
  .buildGMPERows(DT = as.data.table(grid), modelID = modelID, TRT = TRT, VS30 = VS30)
}

# The rows of buildGMPETable() from a grid copy that the caller owns: `:=`
# adds Tn and floors sigmaLn on DT itself.
.buildGMPERows <- function(DT, modelID, TRT, VS30) {
  ModelID <- modelID
  Trt <- TRT
  Velocity <- VS30
  DT[, `:=`(Tn = .resolveIMTPeriod(IMT), sigmaLn = pmax(sigmaLn, 1e-12))]
  # Each branch reports its median and its one-sigma band.
  LIST <- lapply(PTARGET[.formatP(PTARGET) %in% c("0.16", "0.50", "0.84")], function(q) DT[, .(
    model = gsim, Mw, Repi, dep, Tn,
    p = .formatP(q), Sa = exp(muLn + sigmaLn * qnorm(q))
  )])
  OUT <- DT[, {
    Weight <- w / sum(w)
    data.table(
      p = c(.formatP(PTARGET), "mean"),
      Sa = c(vapply(PTARGET, function(q) .solveMixtureQuantile(muLn, sigmaLn, Weight, q), numeric(1L)),
             sum(Weight * exp(muLn + sigmaLn^2 / 2)))
    )
  }, by = .(Mw, Repi, dep, Tn)]
  OUT[, model := "ensemble"]
  OUT <- rbindlist(c(LIST, list(OUT)), use.names = TRUE)
  OUT[, `:=`(ID = ModelID, TRT = Trt, Vs30 = Velocity, Vref = Velocity)]
  setcolorder(OUT, c("ID", "TRT", "model", "Mw", "Repi", "dep", "Tn", "p", "Sa", "Vs30", "Vref"))
  setorder(OUT, ID, model, dep, Mw, Repi, Tn, p)
  OUT[]
}
