#!/usr/bin/env python3
"""GMM statistics over an (Mw, Repi) grid for one TRT logic tree.

Called by esteva::evaluateGMMGrid(), which reads the gmpe recipe (see the
calculation-spec vignette), requires its vs30 and rupture mechanism, and
passes the IMT list and the site depths z1pt0 (m) and z2pt5 (km); the script
has no default of its own. Builds one hazardlib planar rupture per (Mw, dep)
at a fixed reference point with the site row placed due east at each exact
Repi, and evaluates every GMPE branch of the TRT logic tree in one vectorized
`get_mean_stds` call per rupture. Output CSV rows: Mw, Repi, dep, gsim, w
(branch weight), IMT, muLn (ln median), sigmaLn (total sigma), tau, phi.

No OpenQuake engine run is involved: the grid is pure hazardlib, the
same code path that computes the scenario `gmm_stats.csv` sidecar.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

from openquake.hazardlib import site as oq_site
from openquake.hazardlib.contexts import simple_cmaker
from openquake.hazardlib.geo.point import Point
from openquake.hazardlib.gsim_lt import GsimLogicTree
from openquake.hazardlib.source.rupture import build_planar_rupture_from_dict

REARTH = 6371.0088


def _buildMwAxis(grid):
    n = int(round((grid["max"] - grid["min"]) / grid["step"])) + 1
    return [round(grid["min"] + i * grid["step"], 6) for i in range(n)]


def _buildRepiAxis(grid):
    n = int(grid["n"])
    if n == 1:
        return [float(grid["min"])]
    ratio = (grid["max"] / grid["min"]) ** (1 / (n - 1))
    return [round(grid["min"] * ratio**i, 6) for i in range(n)]


def _buildSiteCollection(repis, VS30, z1pt0, z2pt5):
    SITES = [oq_site.Site(
        Point(math.degrees(r / REARTH), 0.0),
        vs30=VS30, z1pt0=z1pt0, z2pt5=z2pt5, vs30measured=False, backarc=False,
    ) for r in repis]
    return oq_site.SiteCollection(SITES)


def evaluateGMMGrid(calcJSON, outputCSV, imts, z1pt0, z2pt5):
    Config = json.loads(Path(calcJSON).expanduser().read_text())
    TRT = list(Config["TRT"])[0]
    Seed = Config["TRT"][TRT]
    # The seed lives under its TRT and is named by its token, the same rule
    # pack applies: <gmmDir>/<TRT>/gmmLT_<token>.xml.
    TreePath = (Path(Config["gmmDir"]).expanduser() / TRT /
                f"gmmLT_{Seed}.xml")
    if not TreePath.exists():
        raise FileNotFoundError(f"GMPE logic-tree file not found: {TreePath}")

    Rupture = dict(Config.get("rupture", {}))
    Missing = [k for k, OK in (("vs30", "vs30" in Config),
                               ("rupture.rake", "rake" in Rupture),
                               ("rupture.strike", "strike" in Rupture),
                               ("rupture.dip", "dip" in Rupture),
                               ("rupture.msr", "msr" in Rupture)) if not OK]
    if Missing:
        raise SystemExit("GMPE recipe %s does not declare %s" % (calcJSON, ", ".join(Missing)))
    DEPS = Config["dep"] if isinstance(Config["dep"], list) else [Config["dep"]]
    MWS = _buildMwAxis(Config["grid"]["Mw"])
    REPIS = _buildRepiAxis(Config["grid"]["Repi"])
    Vs = float(Config["vs30"])
    IMTS = list(imts)

    Tree = GsimLogicTree(str(TreePath))
    # Every branch is reported in the geometric-mean horizontal component,
    # unconditionally: a grid that kept each branch in its native component
    # would compare different physical quantities, which is the whole point
    # of the table. The gmpe spec is self-contained and carries no job block
    # (calculation-spec vignette, section on gmpe), so this is stated here rather than read from a
    # calculation declaration that this mode cannot carry.
    #
    # This is the grid's own contract, not an echo of the engine's. A project
    # whose classical job.ini omits horiz_comp_to_geom_mean gets engine curves
    # in native components while this table is in geometric mean; that gap is
    # in the project spec, and closing it there is the fix.
    Cmaker = simple_cmaker([b.gsim for b in Tree.branches], IMTS,
                           horiz_comp_to_geom_mean=True)
    SiteCol = _buildSiteCollection(REPIS, Vs, float(z1pt0), float(z2pt5))

    Rows = []
    Skipped = []
    for dep in DEPS:
        for mw in MWS:
            RupDict = {
                "lon": 0.0, "lat": 0.0, "dep": float(dep), "mag": float(mw),
                "rake": float(Rupture["rake"]),
                "strike": float(Rupture["strike"]),
                "dip": float(Rupture["dip"]),
                "trt": TRT,
                "msr": Rupture["msr"],
            }
            if "aspectRatio" in Rupture:
                RupDict["aspect_ratio"] = float(Rupture["aspectRatio"])
            try:
                Rup = build_planar_rupture_from_dict(RupDict)
            except ValueError:
                # hazardlib centers the plane at the hypocenter; large
                # ruptures at shallow depth cannot be constructed
                Skipped.append((mw, dep))
                continue
            Rup.occurrence_rate = 1.0
            CTXS = list(Cmaker.genctxs([Rup], SiteCol, src_id=0))
            AUX = Cmaker.get_mean_stds(CTXS, split_by_mag=False)
            SIDS = [sid for ctx in CTXS for sid in ctx.sids]
            for g, Branch in enumerate(Tree.branches):
                for m, Imt in enumerate(Cmaker.imts):
                    for n, sid in enumerate(SIDS):
                        Rows.append({
                            "Mw": mw,
                            "Repi": REPIS[int(sid)],
                            "dep": dep,
                            "gsim": " ".join(str(Branch.gsim).split()),
                            "w": float(Branch.weight["weight"]),
                            "IMT": str(Imt),
                            "muLn": repr(float(AUX[0, g, m, n])),
                            "sigmaLn": repr(float(AUX[1, g, m, n])),
                            "tau": repr(float(AUX[2, g, m, n])),
                            "phi": repr(float(AUX[3, g, m, n])),
                        })

    if not Rows:
        raise ValueError("gmpe grid produced no rows (all cells skipped?)")
    FILE = Path(outputCSV).expanduser()
    with FILE.open("w", newline="") as f:
        Writer = csv.DictWriter(f, fieldnames=list(Rows[0]))
        Writer.writeheader()
        Writer.writerows(Rows)
    if Skipped:
        print(f"WARNING: {len(Skipped)} (Mw, dep) cells skipped — rupture "
              f"plane does not fit above the surface at that depth: "
              f"Mw {min(s[0] for s in Skipped)}-{max(s[0] for s in Skipped)}")
    print(f"gmpe grid rows={len(Rows)} -> {FILE}")
    return 0


def main():
    Parser = argparse.ArgumentParser()
    Parser.add_argument("--calc-json", dest="calcJSON", required=True)
    Parser.add_argument("--output", dest="output", required=True)
    Parser.add_argument("--imts", dest="imts", required=True,
                        help="comma-separated IMT list")
    Parser.add_argument("--z1pt0", dest="z1pt0", type=float, required=True)
    Parser.add_argument("--z2pt5", dest="z2pt5", type=float, required=True)
    Args = Parser.parse_args()
    return evaluateGMMGrid(calcJSON=Args.calcJSON, outputCSV=Args.output,
                           imts=[x for x in Args.imts.split(",") if x],
                           z1pt0=Args.z1pt0, z2pt5=Args.z2pt5)


if __name__ == "__main__":
    raise SystemExit(main())
