#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import io
import json
import re
import shutil
from pathlib import Path

import numpy
from openquake.baselib import writers
from openquake.hazardlib import site as oq_site
from openquake.hazardlib.calc.filters import get_distances
from openquake.hazardlib.contexts import simple_cmaker
from openquake.hazardlib.geo.mesh import Mesh
from openquake.hazardlib.geo.point import Point
from openquake.hazardlib.gsim_lt import GsimLogicTree
from openquake.hazardlib.source.rupture import (
    EBRupture,
    build_planar_rupture_from_dict,
    to_csv_array,
)


def _readJSON(filePath):
    return json.loads(Path(filePath).expanduser().read_text())


def _formatOQBoolean(x):
    return "1" if bool(x) else "0"


def _formatScalar(x):
    if isinstance(x, bool):
        return "true" if x else "false"
    if isinstance(x, (int, float)):
        return f"{x:.15g}"
    if isinstance(x, (dict, list)):
        return json.dumps(x)
    return str(x)


def _formatIMTs(x):
    if isinstance(x, str):
        return x
    return ", ".join(str(v) for v in x)


def _copyTree(Config, WorkDir):
    TreePath = Path(Config["gsimLogicTreeFile"]).expanduser()
    if not TreePath.exists():
        raise FileNotFoundError(f"GMPE logic-tree file not found: {TreePath}")
    Target = WorkDir / TreePath.name
    if TreePath.resolve() != Target.resolve():
        shutil.copy2(TreePath, Target)
    return Target


def _writeSiteModel(Config, WorkDir):
    Site = dict(Config["siteModel"])
    Row = {
        "custom_site_id": Site["customSiteID"],
        "lon": Site["lon"],
        "lat": Site["lat"],
        "vs30": Site["vs30"],
        "z1pt0": Site["z1pt0"],
        "z2pt5": Site["z2pt5"],
        "vs30measured": _formatOQBoolean(Site.get("vs30measured", False)),
        "backarc": _formatOQBoolean(Site.get("backarc", False)),
    }
    FILE = WorkDir / "site_model.csv"
    with FILE.open("w", newline="") as f:
        Writer = csv.DictWriter(f, fieldnames=list(Row))
        Writer.writeheader()
        Writer.writerow(Row)
    return FILE


def _buildRuptureParameters(Config, Variant):
    Base = dict(Config["ruptureBase"])
    Base.update(Variant)
    OUT = {
        "lon": float(Base["lon"]),
        "lat": float(Base["lat"]),
        "dep": float(Base["dep"]),
        "mag": float(Base["mag"]),
        "rake": float(Base["rake"]),
        "strike": float(Base["strike"]),
        "dip": float(Base["dip"]),
        "trt": str(Config["TRT"]).strip().upper(),
        "msr": Base["msr"],
    }
    if "aspectRatio" in Base:
        OUT["aspect_ratio"] = float(Base["aspectRatio"])
    return OUT


def _writeRuptures(Config, WorkDir):
    EBRuptures = []
    Rows = []
    Seed = int(Config["job"]["calculation"]["random_seed"])
    TRT = str(Config["TRT"]).strip().upper()
    for i, Variant in enumerate(Config["ruptureVariants"]):
        RupDict = _buildRuptureParameters(Config, Variant)
        Rup = build_planar_rupture_from_dict(RupDict)
        Rup.occurrence_rate = float(Config["ruptureBase"].get("occurrenceRate", 1.0))
        Rup.multiplicity = int(Config["ruptureBase"].get("multiplicity", 1))
        EBRuptures.append(
            EBRupture(Rup, source_id=0, trt_smr=0, n_occ=1, id=i, seed=Seed + i)
        )
        Row = {
            "rup.id": i,
            "variant.id": Variant.get("variantID") or f"v{i + 1:06d}",
            "TRT": TRT,
            "rup.lon": RupDict["lon"],
            "rup.lat": RupDict["lat"],
            "rup.dep": RupDict["dep"],
            "rup.mag": RupDict["mag"],
            "rup.rake": RupDict["rake"],
            "rup.strike": RupDict["strike"],
            "rup.dip": RupDict["dip"],
            "rup.msr": RupDict["msr"],
            "rup.aspectRatio": RupDict.get("aspect_ratio", ""),
            "rup.occurrenceRate": Rup.occurrence_rate,
            "rup.multiplicity": Rup.multiplicity,
        }
        Rows.append(Row)

    if not Rows:
        raise ValueError("ruptureVariants is empty")

    FILE = WorkDir / "ruptures.csv"
    AUX = io.StringIO()
    writers.write_csv(AUX, to_csv_array(EBRuptures), comment={"trts": [TRT]})
    FILE.write_text(AUX.getvalue())

    VariantFile = WorkDir / "rupture_variants.csv"
    COLS = list(Rows[0])
    with VariantFile.open("w", newline="") as f:
        Writer = csv.DictWriter(f, fieldnames=COLS)
        Writer.writeheader()
        Writer.writerows(Rows)
    return FILE, VariantFile


def _readRows(filePath):
    with Path(filePath).expanduser().open(newline="") as f:
        return list(csv.DictReader(x for x in f if not x.startswith("#")))


def _readSiteID(x):
    return x.get("custom_site_id") or x.get("site.id") or x.get("site_id") or ""


def _buildSiteMesh(row):
    return Mesh(
        numpy.array([float(row["lon"])]),
        numpy.array([float(row["lat"])]),
    )


def _writeDistances(siteModel, variantFile, outputCsv):
    Sites = _readRows(siteModel)
    Variants = _readRows(variantFile)
    Rows = []
    for RupRow in Variants:
        Rup = _buildRupture(RupRow)
        for SiteRow in Sites:
            MeshSite = _buildSiteMesh(SiteRow)
            Rows.append({
                "rup.id": RupRow["rup.id"],
                "site.id": _readSiteID(SiteRow),
                "rup.repi": get_distances(Rup, MeshSite, "repi")[0],
                "rup.rhypo": get_distances(Rup, MeshSite, "rhypo")[0],
                "rup.rrup": get_distances(Rup, MeshSite, "rrup")[0],
                "rup.rjb": get_distances(Rup, MeshSite, "rjb")[0],
            })

    if not Rows:
        raise ValueError("no rupture distances generated")

    FILE = Path(outputCsv).expanduser()
    with FILE.open("w", newline="") as f:
        Writer = csv.DictWriter(f, fieldnames=list(Rows[0]))
        Writer.writeheader()
        Writer.writerows(Rows)
    return FILE


def _buildRupture(RupRow):
    RupDict = {
        "lon": float(RupRow["rup.lon"]),
        "lat": float(RupRow["rup.lat"]),
        "dep": float(RupRow["rup.dep"]),
        "mag": float(RupRow["rup.mag"]),
        "rake": float(RupRow["rup.rake"]),
        "strike": float(RupRow["rup.strike"]),
        "dip": float(RupRow["rup.dip"]),
        "trt": RupRow.get("TRT", "*"),
        "msr": RupRow["rup.msr"],
    }
    if RupRow.get("rup.aspectRatio", ""):
        RupDict["aspect_ratio"] = float(RupRow["rup.aspectRatio"])
    return build_planar_rupture_from_dict(RupDict)


# Sidecar-only long-period extension. The analytic MCE engine (runMCE.R)
# renormalizes branch weights per Tn, so a branch whose coefficient tables
# stop short simply contributes no rows beyond its ceiling. The OpenQuake
# job IMT list is NOT extended: GMFs, MCEBranchTable audit rows, and the
# MC cross-check keep the full tree in its own band.
EXTRAIMTS = ["SA(6.0)", "SA(7.0)", "SA(8.0)", "SA(9.0)", "SA(10.0)"]


def _resolveIMTPeriod(imt):
    """Period in s of an IMT: 0 for PGA, T for SA(T); any other is rejected.
    The boundary twin of .resolveIMTPeriod in R, with the same table of
    conformance cases."""
    if imt == "PGA":
        return 0.0
    Match = re.fullmatch(r"SA\(((?:[0-9]*\.)?[0-9]+)\)", imt)
    if Match is None:
        raise ValueError(f"unsupported IMT '{imt}'; only PGA and SA(T) are admitted")
    return float(Match[1])


def _selectBranchIMTs(gsim, imts, rup, siteCol):
    """IMTs this branch can evaluate: probe SA periods descending until one
    evaluates finite (GMM coefficient ranges are contiguous, so everything
    at or below that ceiling is usable). PGA is never probed."""
    PERS = sorted({_resolveIMTPeriod(x) for x in imts if x != "PGA"}, reverse=True)
    for T in PERS:
        try:
            CM = simple_cmaker([gsim], [f"SA({T})"])
            CTXS = list(CM.genctxs([rup], siteCol, src_id=0))
            AUX = CM.get_mean_stds(CTXS, split_by_mag=False)
            if numpy.isfinite(float(AUX[0, 0, 0, 0])):
                return [x for x in imts if _resolveIMTPeriod(x) <= T]
        except Exception:
            continue
    return [x for x in imts if x == "PGA"]


def _writeGMMStatistics(Config, TreePath, variantFile, outputCsv):
    """GMM statistics per (rupture, gsim, IMT) computed with hazardlib at
    pack time: ln-median `mea` and TOTAL sigma `sig` (plus tau/phi when the
    GMM separates them; zero otherwise). This is the sidecar the analytic
    quantile engine in runMCE.R consumes; the engine datastore cannot
    provide it because total-sigma-only GMMs store tau = phi = 0.

    The sidecar grid is the job IMT list plus EXTRAIMTS; each branch
    contributes rows only up to its own empirical period ceiling."""
    Site = dict(Config["siteModel"])
    SiteCol = oq_site.SiteCollection([oq_site.Site(
        Point(float(Site["lon"]), float(Site["lat"])),
        vs30=float(Site["vs30"]),
        z1pt0=float(Site["z1pt0"]),
        z2pt5=float(Site["z2pt5"]),
        vs30measured=bool(Site.get("vs30measured", False)),
        backarc=bool(Site.get("backarc", False)),
    )])
    IMTS = Config["job"]["calculation"]["intensity_measure_types"]
    if isinstance(IMTS, str):
        IMTS = [x.strip() for x in IMTS.split(",") if x.strip()]
    IMTS = list(IMTS) + [x for x in EXTRAIMTS if x not in IMTS]
    Tree = GsimLogicTree(str(TreePath))
    RupRows = list(_readRows(variantFile))
    Probe = _buildRupture(RupRows[0])
    Probe.occurrence_rate = 1.0
    BranchIMTs = [_selectBranchIMTs(b.gsim, IMTS, Probe, SiteCol)
                  for b in Tree.branches]
    for Branch, OK in zip(Tree.branches, BranchIMTs):
        if len(OK) < len(IMTS):
            CAP = max(_resolveIMTPeriod(x) for x in OK)
            NAME = " ".join(str(Branch.gsim).split())
            print(f"gmm_stats: {NAME} capped at SA({CAP:g}); rows beyond "
                  "omitted (weights renormalize per Tn downstream)")
    # The sidecar feeds the analytic MCE mixture, so its branches must carry
    # the same horizontal component as the engine curves. The value comes from
    # the block that is written verbatim to job.ini, never from a second
    # default: the two cannot drift apart.
    HorizComp = bool(
        Config["job"]["calculation"].get("horiz_comp_to_geom_mean", False)
    )
    GROUPS = {}
    for g, OK in enumerate(BranchIMTs):
        GROUPS.setdefault(tuple(OK), []).append(g)
    MAKERS = [
        (IDXS, simple_cmaker([Tree.branches[g].gsim for g in IDXS], list(K),
                             horiz_comp_to_geom_mean=HorizComp))
        for K, IDXS in GROUPS.items()
    ]
    Rows = []
    for RupRow in RupRows:
        Rup = _buildRupture(RupRow)
        Rup.occurrence_rate = 1.0
        for IDXS, Cmaker in MAKERS:
            CTXS = list(Cmaker.genctxs([Rup], SiteCol, src_id=0))
            AUX = Cmaker.get_mean_stds(CTXS, split_by_mag=False)
            for j, g in enumerate(IDXS):
                Branch = Tree.branches[g]
                NAME = " ".join(str(Branch.gsim).split())
                for m, Imt in enumerate(Cmaker.imts):
                    Mea = float(AUX[0, j, m, 0])
                    Sig = float(AUX[1, j, m, 0])
                    # The component conversion takes a square root that turns
                    # negative when a branch sigma falls below the conversion
                    # residual. Publishing that NaN would surface much later,
                    # inside the mixture, as an unexplained validation failure.
                    if not (numpy.isfinite(Mea) and numpy.isfinite(Sig)):
                        raise ValueError(
                            f"gmm_stats: {NAME} produced non-finite "
                            f"mea/sig at {Imt}"
                            + (" after horizontal-component conversion"
                               if HorizComp else "")
                        )
                    Rows.append({
                        "rup.id": RupRow["rup.id"],
                        "gsim": NAME,
                        "weight": float(Branch.weight["weight"]),
                        "IMT": str(Imt),
                        "mea": repr(Mea),
                        "sig": repr(Sig),
                        "tau": repr(float(AUX[2, j, m, 0])),
                        "phi": repr(float(AUX[3, j, m, 0])),
                    })
    FILE = Path(outputCsv).expanduser()
    with FILE.open("w", newline="") as f:
        Writer = csv.DictWriter(f, fieldnames=list(Rows[0]))
        Writer.writeheader()
        Writer.writerows(Rows)
    return FILE


def _writeSection(Lines, name, values, skip=None):
    skip = set(skip or ())
    Lines.append(f"[{name}]")
    for k in sorted(values):
        if k in skip or values[k] is None:
            continue
        Lines.append(f"{k} = {_formatScalar(values[k])}")
    Lines.append("")


# Sections of job that _writeJob composes itself; any other section of the
# recipe is written after them, in the recipe's order.
JOBSECTIONS = ("general", "erf", "rupture", "calculation", "output")


def _writeJob(Config, WorkDir, TreePath):
    Job = Config["job"]
    General = dict(Job.get("general", {}))
    Calculation = dict(Job.get("calculation", {}))
    Rupture = dict(Job.get("rupture", {}))
    Output = dict(Job.get("output", {}))
    Erf = dict(Job.get("erf", {}))

    Calculation["intensity_measure_types"] = _formatIMTs(Calculation["intensity_measure_types"])
    Calculation["gsim_logic_tree_file"] = TreePath.name
    Calculation.pop("gsim", None)

    if "rupture_mesh_spacing" not in Rupture:
        Rupture["rupture_mesh_spacing"] = Erf.get("rupture_mesh_spacing", 2.0)
    Erf.pop("rupture_mesh_spacing", None)
    Rupture["rupture_model_file"] = "ruptures.csv"

    Lines = [
        "[general]",
        f"description = {Config['description']}",
        "calculation_mode = scenario",
    ]
    for k in sorted(General):
        if k not in {"description", "calculation_mode"}:
            Lines.append(f"{k} = {_formatScalar(General[k])}")
    Lines.append("")
    Lines.extend(["[site_params]", "site_model_file = site_model.csv", ""])
    _writeSection(Lines, "rupture", Rupture)
    if Erf:
        Lines.append("[erf]")
        Lines.extend(f"{k} = {_formatScalar(v)}" for k, v in Erf.items())
        Lines.append("")
    _writeSection(Lines, "calculation", Calculation)
    if Output:
        _writeSection(Lines, "output", Output)
    for Section, Values in Job.items():
        if Section in JOBSECTIONS or not isinstance(Values, dict):
            continue
        Lines.append(f"[{Section}]")
        Lines.extend(f"{k} = {_formatScalar(v)}" for k, v in Values.items())
        Lines.append("")

    FILE = WorkDir / "job.ini"
    FILE.write_text("\n".join(Lines))
    return FILE


def buildScenarioInputs(scenarioJson, workDir):
    Config = _readJSON(scenarioJson)
    WorkDir = Path(workDir).expanduser()
    WorkDir.mkdir(parents=True, exist_ok=True)

    TreePath = _copyTree(Config, WorkDir)
    SiteFile = _writeSiteModel(Config, WorkDir)
    _, VariantFile = _writeRuptures(Config, WorkDir)
    DistanceFile = _writeDistances(
        siteModel=SiteFile,
        variantFile=VariantFile,
        outputCsv=WorkDir / "rupture_distances.csv",
    )
    GMMStatsFile = _writeGMMStatistics(
        Config,
        TreePath=TreePath,
        variantFile=VariantFile,
        outputCsv=WorkDir / "gmm_stats.csv",
    )
    JobFile = _writeJob(Config, WorkDir, TreePath)
    return {
        "job": str(JobFile),
        "siteModel": str(SiteFile),
        "variants": str(VariantFile),
        "distances": str(DistanceFile),
        "gmmStats": str(GMMStatsFile),
        "gsimLogicTree": str(TreePath),
    }


def main():
    Parser = argparse.ArgumentParser()
    Parser.add_argument("--scenario-json", dest="scenarioJson", required=True)
    Parser.add_argument("--work-dir", dest="workDir", required=True)
    Args = Parser.parse_args()

    OUT = buildScenarioInputs(scenarioJson=Args.scenarioJson, workDir=Args.workDir)
    for k, v in OUT.items():
        print(f"{k}={v}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
