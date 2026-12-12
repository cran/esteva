#!/usr/bin/env python3
# ssm_index.py
# ----------------------------------------------------------------------
# Usage:
#   python3 ssm_index.py --ssm-dir DIR --ssm-file NAME --sites-json FILE
#                        --output CSV --output-dist CSV
#
# Reads the source model a calc JSON already points at (ssmDir + ssmFile)
# and emits the per-source parameters a deterministic-scenario table needs:
# identity, TRT, MFD, Mmax and a/b with their logic-tree branches and
# weights, depths, geometry, and — per site — Rjb/Rrup and how the site
# relates to the source.
#
# Nothing is hand-parsed. Source files go through hazardlib.nrml.to_python
# with a SourceConverter and the tree through SourceModelLogicTree, so what
# this reports is what the engine reads. Any generated CSV shipped beside a
# source model is ignored: only the NRML is authoritative.
#
# Two outputs, because the model parse is expensive and site-independent
# while the distances are cheap and per site:
#   --output       one row per source
#   --output-dist  one row per (source, site)
#
# Every file the tree names is admitted (present and, with ESTEVA_SSM_MAX_MB,
# within the bound) before anything is written, and a file that cannot be
# parsed stops the index: the table declares that it covers the whole model.
# Written through temporaries and renamed, so a partial or concurrent write
# is never readable as a complete table.

from __future__ import annotations

import argparse
import csv
import json
import os
from collections import defaultdict
from pathlib import Path

import numpy
from openquake.hazardlib import nrml
from openquake.hazardlib.geo.geodetic import geodetic_distance
from openquake.hazardlib.geo.mesh import Mesh
from openquake.hazardlib.geo.surface import ComplexFaultSurface, SimpleFaultSurface
from openquake.hazardlib.logictree import SourceModelLogicTree
from openquake.hazardlib.sourceconverter import SourceConverter

# Reporting geometry, deliberately coarser than a hazard run. The value is
# written into every distance row so the number is never mistaken for the
# spacing the engine used.
MESH_SPACING = float(os.environ.get("ESTEVA_SSM_MESH_SPACING_KM", "5.0"))
# An explicit caller limit rejects large files; the default admits the full model.
MAX_MB = float(os.environ.get("ESTEVA_SSM_MAX_MB", "inf"))
# For distance a sample gives an upper bound on the true minimum, which is a
# silent error rather than a conservative one. Every rupture is used unless
# the count is unreasonable, and the count used is declared per row.
RUP_DIST_MAX = int(os.environ.get("ESTEVA_SSM_RUP_DIST_MAX", "5000"))
# Depth of a NonParametricSeismicSource comes from a bounded rupture sample;
# the row declares it (hypoDepths = "sample n=...").
SAMPLE = 200

COLS = [
    "sourceID", "sourceName", "sourceType", "trt", "file",
    "mfdType", "aValue", "bValue", "minMag", "maxMag",
    "nMagBins", "totalRate", "nSubMfd", "subMfdType", "maxMagRange",
    "usd", "lsd", "hypoDepths", "meanHypoDepth", "midSeismoDepth",
    "dip", "rake", "traceLength", "seismoThickness", "downDipWidth",
    "magScaleRel", "ruptAspectRatio",
    "mmaxLTType", "mmaxLTValues", "mmaxLTWeights",
    "abLTType", "abLTValues", "abLTWeights",
    "lonMin", "lonMax", "latMin", "latMax",
]
DISTCOLS = ["sourceID", "siteID", "hostKind", "Rjb", "Rrup",
             "distMethod", "meshSpacing", "nodeSpacing"]


def _formatValue(value):
    if isinstance(value, (list, tuple)):
        return "|".join(_formatValue(v) for v in value)
    # repr keeps full round-trip precision; str/format would drop bits.
    return repr(float(value)) if isinstance(value, float) else str(value)


def _summarizeMFD(mfd):
    """Scalar MFD summary. A MultiMFD is a vector of MFDs, one per grid node:
    report the envelope over its components, never one arbitrary member."""
    OUT = {"mfdType": type(mfd).__name__}
    for Key in ("a_val", "b_val", "min_mag", "max_mag"):
        Value = getattr(mfd, Key, None)
        if Value is not None:
            OUT[{"a_val": "aValue", "b_val": "bValue",
                 "min_mag": "minMag", "max_mag": "maxMag"}[Key]] = Value
    if type(mfd).__name__ == "MultiMFD":
        Subs = list(mfd)
        OUT["nSubMfd"] = len(Subs)
        OUT["subMfdType"] = type(Subs[0]).__name__ if Subs else ""
        Range = [s.get_min_max_mag() for s in Subs]
        if Range:
            OUT["minMag"] = min(a for a, _ in Range)
            OUT["maxMag"] = max(b for _, b in Range)
            OUT["maxMagRange"] = "%g..%g" % (min(b for _, b in Range),
                                             max(b for _, b in Range))
        AVal = [v for v in (getattr(s, "a_val", None) for s in Subs) if v is not None]
        BVal = [v for v in (getattr(s, "b_val", None) for s in Subs) if v is not None]
        # ".." is a within-source range; "|" is reserved for the set of
        # branch values, so a MultiMFD envelope can never read as a
        # logic-tree signal downstream.
        if AVal:
            OUT["aValue"] = ("%g..%g" % (min(AVal), max(AVal))
                             if min(AVal) != max(AVal) else AVal[0])
        if BVal:
            OUT["bValue"] = ("%g..%g" % (min(BVal), max(BVal))
                             if min(BVal) != max(BVal) else BVal[0])
    try:
        # MultiMFD yields a generator rather than a list, so len() raises and
        # used to take nMagBins and totalRate down with it, silently, for every
        # gridded source in the model. Materialise before measuring.
        Rates = list(mfd.get_annual_occurrence_rates())
        # A MultiMFD yields one (mag, rate) pair PER NODE, so len() counts
        # nodes x bins -- 68178 for a 3099-node grid, which is not what the
        # column name says. Count distinct magnitudes; the rate stays a sum,
        # because the total over the whole source is what it means.
        OUT["nMagBins"] = len(set(round(m, 6) for m, _ in Rates))
        OUT["totalRate"] = sum(r for _, r in Rates)
        if "maxMag" not in OUT and Rates:
            OUT["maxMag"] = max(m for m, _ in Rates)
        if "minMag" not in OUT and Rates:
            OUT["minMag"] = min(m for m, _ in Rates)
    except Exception as e:
        # nMagBins and totalRate are published columns, so a silent failure
        # here leaves two fields empty with no way to tell why.
        print("  MFD-FAIL %s: %s: %s"
              % (getattr(mfd, "__class__", type(mfd)).__name__,
                 type(e).__name__, str(e)[:120]))
    return OUT


def _fillSourceMagnitude(src, row):
    """A NonParametricSeismicSource carries no MFD object: magnitude comes
    from the source itself and depth from a bounded rupture sample, which is
    declared as a sample in hypoDepths."""
    if not row.get("maxMag"):
        try:
            Low, High = src.get_min_max_mag()
            row["minMag"], row["maxMag"] = Low, High
        except Exception:
            pass
    if not row.get("nMagBins"):
        try:
            row["nMagBins"] = len(set(src.get_mags()))
        except Exception:
            pass
    if not row.get("usd") and not row.get("meanHypoDepth"):
        try:
            Depths = [rup.hypocenter.depth
                      for i, (rup, _p) in enumerate(src.data) if i < SAMPLE]
            if Depths:
                row["usd"], row["lsd"] = min(Depths), max(Depths)
                row["meanHypoDepth"] = sum(Depths) / len(Depths)
                row["hypoDepths"] = "sample n=%d" % len(Depths)
        except Exception:
            pass
    return row


def _readDepthFields(src):
    OUT = {}
    for Key, Attr in (("usd", "upper_seismogenic_depth"),
                      ("lsd", "lower_seismogenic_depth"),
                      ("dip", "dip"), ("rake", "rake")):
        Value = getattr(src, Attr, None)
        if Value is not None:
            OUT[Key] = Value
    Hypo = getattr(src, "hypocenter_distribution", None)
    if Hypo is not None:
        OUT["hypoDepths"] = ";".join("%s:%s" % (d, w) for w, d in Hypo.data)
        OUT["meanHypoDepth"] = sum(w * d for w, d in Hypo.data)
    Planes = getattr(src, "nodal_plane_distribution", None)
    if Planes is not None and "dip" not in OUT:
        OUT["dip"] = ";".join("%s" % p.dip for _, p in Planes.data)
        OUT["rake"] = ";".join("%s" % p.rake for _, p in Planes.data)
    return OUT


def _measureGeometry(src):
    """Trace length measured on the NRML geometry itself, so a magnitude
    derived from it comes from the same place as the rest of the row.
    magScaleRel is what the MODEL declares — the internally consistent
    choice — not what a report happens to use."""
    OUT = {}
    Trace = getattr(src, "fault_trace", None)
    Edges = getattr(src, "edges", None)
    try:
        if Trace is not None:
            OUT["traceLength"] = float(Trace.get_length())
        elif Edges:
            OUT["traceLength"] = float(Edges[0].get_length())
    except Exception:
        pass
    Usd = getattr(src, "upper_seismogenic_depth", None)
    Lsd = getattr(src, "lower_seismogenic_depth", None)
    Dip = getattr(src, "dip", None)
    if Usd is not None and Lsd is not None:
        OUT["seismoThickness"] = float(Lsd) - float(Usd)
        # A fault carries no hypocentre distribution in NRML, so a scenario
        # hypocentre is a DECISION. This column makes that decision explicit
        # instead of leaving it implicit in usd.
        OUT["midSeismoDepth"] = (float(Lsd) + float(Usd)) / 2.0
        if Dip:
            try:
                OUT["downDipWidth"] = OUT["seismoThickness"] / float(
                    numpy.sin(numpy.radians(float(Dip))))
            except Exception:
                pass
    Msr = getattr(src, "magnitude_scaling_relationship", None)
    if Msr is not None:
        OUT["magScaleRel"] = type(Msr).__name__
    Aspect = getattr(src, "rupture_aspect_ratio", None)
    if Aspect is not None:
        OUT["ruptAspectRatio"] = Aspect
    return OUT


def _measureBoundingBox(src):
    Lons = Lats = None
    for Attr in ("polygon", "fault_trace", "edges", "mesh"):
        Obj = getattr(src, Attr, None)
        if Obj is None:
            continue
        if Attr == "edges":
            Lons = [x for e in Obj for x in e.lons]
            Lats = [y for e in Obj for y in e.lats]
        else:
            Lons, Lats = list(Obj.lons), list(Obj.lats)
        break
    Location = getattr(src, "location", None)
    if Lons is None and Location is not None:
        Lons, Lats = [Location.longitude], [Location.latitude]
    if not Lons:
        return {}
    return dict(lonMin=min(Lons), lonMax=max(Lons),
                latMin=min(Lats), latMax=max(Lats))


def _capMeshSpacing(src):
    """Reporting mesh capped by the fault's two finite dimensions.

    Hazardlib needs at least two nodes along strike and down dip.  A fixed
    spacing larger than a short, valid trace can resample it to one point and
    reject the surface.  Capping the requested spacing by both dimensions
    preserves the 5 km reporting mesh for ordinary faults and refines faults
    whose trace or down-dip width is shorter than that cap.
    """
    SourceID = getattr(src, "source_id", "UNKNOWN")
    TraceLength = float(src.fault_trace.get_length())
    Usd = float(src.upper_seismogenic_depth)
    Lsd = float(src.lower_seismogenic_depth)
    Dip = float(src.dip)
    Values = (MESH_SPACING, TraceLength, Usd, Lsd, Dip)
    if not all(numpy.isfinite(Values)) or MESH_SPACING <= 0 or \
            TraceLength <= 0 or Lsd <= Usd or Dip <= 0 or Dip > 90:
        raise ValueError(
            "source %s has invalid simple-fault dimensions "
            "(trace=%g km, usd=%g km, lsd=%g km, dip=%g deg)"
            % (SourceID, TraceLength, Usd, Lsd, Dip))
    DownDipWidth = (Lsd - Usd) / float(numpy.sin(numpy.radians(Dip)))
    return min(MESH_SPACING, TraceLength, DownDipWidth)


def _buildSurface(src):
    Kind = type(src).__name__
    if Kind in ("SimpleFaultSource", "CharacteristicFaultSource") and \
            getattr(src, "fault_trace", None) is not None:
        Spacing = _capMeshSpacing(src)
        try:
            Surface = SimpleFaultSurface.from_fault_data(
                src.fault_trace, src.upper_seismogenic_depth,
                src.lower_seismogenic_depth, src.dip, Spacing)
        except (ValueError, AssertionError) as e:
            raise ValueError(
                "source %s SimpleFaultSurface failed at mesh %g km: %s"
                % (getattr(src, "source_id", "UNKNOWN"), Spacing, e)) from e
        return Surface, "SimpleFaultSurface", Spacing
    if Kind == "ComplexFaultSource" and getattr(src, "edges", None):
        return ComplexFaultSurface.from_fault_data(
            src.edges, MESH_SPACING), "ComplexFaultSurface", MESH_SPACING
    return None, "", ""


def _measureDistances(src, mesh, lon, lat):
    """Rjb and Rrup from the site to the whole source. Exact where the source
    defines a finite surface; otherwise the method used is named in the row so
    the number is never taken for something it is not."""
    OUT = {"hostKind": "", "Rjb": "", "Rrup": "",
           "distMethod": "", "meshSpacing": "", "nodeSpacing": ""}

    Polygon = getattr(src, "polygon", None)
    # `None` means indeterminate, which is NOT the same as outside. Swallowing
    # the failure into False used to corrupt a number rather than drop a field:
    # a zone that contains the site would fall through to the distributed
    # branch below and publish the distance to the nearest polygon vertex
    # instead of zero, under a distMethod that looks like a valid method.
    Inside = False if Polygon is None else None
    if Polygon is not None:
        try:
            Inside = bool(Polygon.intersects(mesh)[0])
        except Exception as e:
            print("  HOST-FAIL %s: %s: %s"
                  % (src.source_id, type(e).__name__, str(e)[:120]))
    if Inside is None:
        OUT["hostKind"] = "UNKNOWN"
    if Inside:
        # hazardlib gives EVERY source a `.polygon` (its rupture-enclosing
        # polygon), so containment means different things per source type:
        #   zone  - AreaSource: the site is inside a declared seismic zone
        #   under - fault/slab: the site is above or within the source volume
        # The grid case is decided below, on node distance.
        Kind = type(src).__name__
        OUT["hostKind"] = "zone" if Kind == "AreaSource" else \
                          "" if Kind == "MultiPointSource" else "under"

    # A MultiPointSource is a set of nodes, not a filled area. Its enclosing
    # polygon can span tens of degrees and contain a site with no node
    # anywhere near it, so measure to the nearest node and separate
    # `grid` (on the populated mesh) from `hull` (inside the polygon only).
    Nodes = getattr(src, "mesh", None)
    if Nodes is not None and type(src).__name__ == "MultiPointSource":
        try:
            # hazardlib >= 3.26 compiles geodetic_distance with numba, which
            # refuses a float64 scalar against the mesh's float32 arrays.
            # Cast explicitly rather than relying on broadcasting.
            Dist = geodetic_distance(float(lon), float(lat),
                                     numpy.asarray(Nodes.lons, dtype=float),
                                     numpy.asarray(Nodes.lats, dtype=float))
            Rjb = float(numpy.min(Dist))
            Depth = getattr(src, "upper_seismogenic_depth", 0.0) or 0.0
            OUT["Rjb"] = Rjb
            OUT["Rrup"] = float(numpy.hypot(Rjb, Depth))
            OUT["distMethod"] = "nearest-node of %d (usd for Rrup)" % len(Dist)
            if Inside:
                Self = geodetic_distance(
                    float(Nodes.lons[0]), float(Nodes.lats[0]),
                    numpy.asarray(Nodes.lons, dtype=float),
                    numpy.asarray(Nodes.lats, dtype=float))
                NonZero = Self[Self > 0]
                Spacing = float(numpy.min(NonZero)) if len(NonZero) else 0.0
                OUT["nodeSpacing"] = Spacing
                OUT["hostKind"] = ("grid" if Spacing and Rjb <= 1.5 * Spacing
                                   else "hull")
            return OUT
        except Exception as e:
            OUT["distMethod"] = "FAILED nearest-node: %s: %s" % (
                type(e).__name__, str(e)[:80])
            print("  DIST-FAIL %s: %s: %s"
                  % (src.source_id, type(e).__name__, str(e)[:120]))
            return OUT

    Surface, Kind, Spacing = _buildSurface(src)
    if Surface is not None:
        try:
            OUT["Rjb"] = float(Surface.get_joyner_boore_distance(mesh)[0])
            OUT["Rrup"] = float(Surface.get_min_distance(mesh)[0])
            OUT["distMethod"] = Kind
            OUT["meshSpacing"] = Spacing
            return OUT
        except Exception as e:
            OUT["distMethod"] = "FAILED %s: %s" % (Kind, type(e).__name__)
            print("  DIST-FAIL %s (%s): %s: %s"
                  % (src.source_id, Kind, type(e).__name__, str(e)[:120]))
            return OUT

    if type(src).__name__ == "NonParametricSeismicSource":
        try:
            Total = len(src.data)
            Used = min(Total, RUP_DIST_MAX)
            Rjb, Rrup = numpy.inf, numpy.inf
            for i, (rup, _p) in enumerate(src.data):
                if i >= Used:
                    break
                Rjb = min(Rjb, float(rup.surface.get_joyner_boore_distance(mesh)[0]))
                Rrup = min(Rrup, float(rup.surface.get_min_distance(mesh)[0]))
            if numpy.isfinite(Rrup):
                OUT["Rjb"], OUT["Rrup"] = Rjb, Rrup
                OUT["distMethod"] = ("all-ruptures n=%d" % Total if Used == Total
                                     else "rupture-sample n=%d/%d" % (Used, Total))
                return OUT
        except Exception as e:
            OUT["distMethod"] = "FAILED rupture-scan: %s" % type(e).__name__
            print("  DIST-FAIL %s (ruptures): %s: %s"
                  % (src.source_id, type(e).__name__, str(e)[:120]))
            return OUT

    # Distributed sources: Rjb from the polygon footprint, Rrup approximated
    # with the shallowest seismogenic depth. Declared as approximate.
    Box = _measureBoundingBox(src)
    if Box:
        if Inside is None:
            # This branch is the one where containment decides the number:
            # inside means Rjb = 0, outside means the distance to the nearest
            # polygon vertex. With containment indeterminate there is no
            # defensible answer, and a wrong distance is worse than none.
            OUT["distMethod"] = "FAILED containment (see HOST-FAIL above)"
            return OUT
        if Inside:
            Rjb = 0.0
        else:
            Lons = list(Polygon.lons) if Polygon is not None else []
            Lats = list(Polygon.lats) if Polygon is not None else []
            if not Lons:
                Lons = [Box["lonMin"], Box["lonMax"]]
                Lats = [Box["latMin"], Box["latMax"]]
            Rjb = float(min(geodetic_distance(lon, lat, a, b)
                            for a, b in zip(Lons, Lats)))
        Depth = getattr(src, "upper_seismogenic_depth", None)
        if Depth is None:
            Hypo = getattr(src, "hypocenter_distribution", None)
            Depth = min(d for _w, d in Hypo.data) if Hypo is not None else 0.0
        OUT["Rjb"] = Rjb
        OUT["Rrup"] = float(numpy.hypot(Rjb, Depth or 0.0))
        OUT["distMethod"] = "polygon-footprint + usd (approximate)"
    return OUT


def _readTreeUncertainties(treePath):
    """sourceID -> {uncertaintyType: (values, weights)} from the SSM tree."""
    PerSource = defaultdict(dict)
    Tree = SourceModelLogicTree(str(treePath))
    for BranchSet in Tree.branchsets:
        if BranchSet.uncertainty_type == "sourceModel":
            continue
        Targets = (BranchSet.filters or {}).get("applyToSources") or ["*"]
        Values = [b.value for b in BranchSet.branches]
        Weights = [float(b.weight) for b in BranchSet.branches]
        for SourceID in Targets:
            PerSource[SourceID][BranchSet.uncertainty_type] = (Values, Weights)
    return PerSource, Tree


def indexSourceModel(ssmDir, ssmFile, sites, outputCSV, outputDistCSV):
    SsmDir = Path(ssmDir).expanduser()
    TreePath = SsmDir / ssmFile
    if not TreePath.is_file():
        raise SystemExit("ssmFile not found: %s" % TreePath)

    PerSource, Tree = _readTreeUncertainties(TreePath)
    print("logic tree: %d branchsets, %d paths"
          % (len(Tree.branchsets), Tree.num_paths))

    Converter = SourceConverter(
        investigation_time=1.0, rupture_mesh_spacing=2.0,
        complex_fault_mesh_spacing=10.0, width_of_mfd_bin=0.1,
        area_source_discretization=5.0)

    Files = []
    for BranchSet in Tree.branchsets:
        if BranchSet.uncertainty_type in ("sourceModel", "extendModel"):
            for Branch in BranchSet.branches:
                Files += [t for t in str(Branch.value).split()
                          if t.endswith((".xml", ".nrml"))]
    Files = list(dict.fromkeys(Files))
    print("source files referenced by the tree: %d" % len(Files))
    for Rel in Files:
        FILE = SsmDir / Rel
        if not FILE.is_file():
            raise SystemExit("source file %s named by %s is missing" % (Rel, ssmFile))
        x = FILE.stat().st_size / 1e6
        if x > MAX_MB:
            raise SystemExit(
                "source file %s is %.0f MB > ESTEVA_SSM_MAX_MB=%.0f; "
                "raise the bound or exclude the model" % (Rel, x, MAX_MB))

    Meshes = [(s["siteID"], float(s["lon"]), float(s["lat"]),
               Mesh(numpy.array([float(s["lon"])]), numpy.array([float(s["lat"])])))
              for s in sites]

    OutPath = Path(outputCSV)
    DistPath = Path(outputDistCSV)
    TmpOut = OutPath.with_suffix(".csv.tmp%d" % os.getpid())
    TmpDist = DistPath.with_suffix(".csv.tmp%d" % os.getpid())
    Count = 0

    try:
        with TmpOut.open("w", newline="") as Fh, TmpDist.open("w", newline="") as Dh:
            Writer = csv.DictWriter(Fh, fieldnames=COLS, extrasaction="ignore")
            Writer.writeheader()
            DistWriter = csv.DictWriter(Dh, fieldnames=DISTCOLS, extrasaction="ignore")
            DistWriter.writeheader()
            for Rel in Files:
                try:
                    Model = nrml.to_python(str(SsmDir / Rel), Converter)
                except Exception as e:
                    raise SystemExit("source file %s could not be parsed: %s: %s"
                                     % (Rel, type(e).__name__, str(e)[:120])) from e
                for Group in Model:
                    for Source in Group:
                        Row = {"sourceID": Source.source_id,
                               "sourceName": Source.name,
                               "sourceType": type(Source).__name__,
                               "trt": getattr(Group, "trt", ""), "file": Rel}
                        Mfd = getattr(Source, "mfd", None)
                        if Mfd is not None:
                            Row.update(_summarizeMFD(Mfd))
                        Row.update(_readDepthFields(Source))
                        Row.update(_measureGeometry(Source))
                        Row = _fillSourceMagnitude(Source, Row)
                        Row.update(_measureBoundingBox(Source))
                        Unc = PerSource.get(Source.source_id) or PerSource.get("*") or {}
                        for Type, (Values, Weights) in Unc.items():
                            Slot = ("mmax" if "maxMag" in Type else
                                    "ab" if ("abGR" in Type or "bGR" in Type) else None)
                            if Slot:
                                Row["%sLTType" % Slot] = Type
                                Row["%sLTValues" % Slot] = _formatValue(Values)
                                Row["%sLTWeights" % Slot] = _formatValue(Weights)
                        Writer.writerow({k: (v if isinstance(v, str) else _formatValue(v))
                                         for k, v in Row.items()})
                        for SiteID, Lon, Lat, SiteMesh in Meshes:
                            Dist = _measureDistances(Source, SiteMesh, Lon, Lat)
                            Dist["sourceID"] = Source.source_id
                            Dist["siteID"] = SiteID
                            DistWriter.writerow(
                                {k: (v if isinstance(v, str) else _formatValue(v))
                                 for k, v in Dist.items()})
                        Count += 1

        TmpOut.replace(OutPath)
        TmpDist.replace(DistPath)
    finally:
        # A failure inside the loop leaves no partial output beside the outputs.
        for FILE in (TmpOut, TmpDist):
            FILE.unlink(missing_ok=True)
    print("ssm index sources=%d sites=%d -> %s" % (Count, len(sites), OutPath))
    return Count


if __name__ == "__main__":
    Parser = argparse.ArgumentParser(description="Index an SSM from its NRML")
    Parser.add_argument("--ssm-dir", required=True)
    Parser.add_argument("--ssm-file", required=True)
    Parser.add_argument("--sites-json", required=True,
                        help="JSON array of {siteID, lon, lat}")
    Parser.add_argument("--output", required=True)
    Parser.add_argument("--output-dist", required=True)
    Args = Parser.parse_args()
    with open(Args.sites_json) as Fh:
        Sites = json.load(Fh)
    indexSourceModel(ssmDir=Args.ssm_dir, ssmFile=Args.ssm_file, sites=Sites,
                     outputCSV=Args.output, outputDistCSV=Args.output_dist)
