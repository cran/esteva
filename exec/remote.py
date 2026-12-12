#!/usr/bin/env python3
"""HTTP client for the OpenQuake 3.26 calculation API; no Engine imports.

The server is named by --server URL or by --ssh HOST, an alias of the SSH
configuration whose openquake-webui.service serves the engine; the client
then opens its own temporary tunnel. With --json every result is a JSON line
on stdout, one per row of the caller's table, with {"warning": ...} and
{"error": ...} records for anomalies and failures, which are then not written
to stderr; stderr keeps the progress lines (Server:, SSH tunnel:). Without
--json the results are text lines and failures are ERROR: and FAILED: lines
on stderr."""

import argparse
import configparser
import contextlib
import csv
import datetime
import email.message
import errno
import fnmatch
import hashlib
import json
import io
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import time
from urllib.parse import urlsplit, urlunsplit
import webbrowser
import zipfile

if os.name == "nt":
    import msvcrt
else:
    import fcntl

# Engine 3.26 job states that make a cell done or in progress; any other state
# (failed, aborted, or no calculation at all) leaves the cell not done. A
# calculation in a DONE state makes its cell done only when the server offers
# the export family the cell needs (REQUIRED).
DONE = ("complete", "shared")
ACTIVE = ("created", "submitted", "executing")
# The export families esteva process reads: the result types the server
# offers for each, the CSV patterns it requires and the optional ones; CSV
# values pass through unchanged.
FAMILIES = {
    "hazard_curves": (("hcurves",), ("hazard_curve*.csv",), ("quantile_curve*.csv",)),
    "hazard_curves_by_source": (("mean_rates_by_src",), ("mean_rates_by_src*.csv",), ("source_metadata.csv",)),
    "disagg_mag_dist": (("disagg-rlzs", "disagg-stats"), ("Mag_Dist*.csv",), ()),
    "disagg_by_source": (("mean_disagg_by_src",), ("mean_disagg_by_src*.csv",), ("source_metadata.csv",))}
SCENARIOFAMILIES = {
    "scenario": (("gmf_data", "events", "realizations", "site_model", "avg_gmf"),
                 ("gmf-data_*.csv", "events_*.csv", "realizations_*.csv", "site_model_*.csv", "sigma_epsilon_*.csv"),
                 ("sitemesh_*.csv", "avg_gmf_*.csv"))}
REQUIRED = {"classical": "hazard_curves", "disaggregation": "disagg_mag_dist", "scenario": "scenario"}
# The OQT_MODE mark that a package of each mode carries in its description.
MODES = {"classical": "CLASSICAL", "disaggregation": "DISAGG", "scenario": "SCENARIO"}
PAGE = 100
# The unit and default endpoint of the Engine 3.26 web interface
# (openquake/commands/webui.py: `oq webui start [hostport]`).
UNIT = "openquake-webui.service"
HOSTPORT = "127.0.0.1:8800"


class ServerError(Exception):
    """An incomplete server operation, never a successful partial result."""


def _writeJSON(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    PathTemporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         delete=False) as FILE:
            PathTemporary = Path(FILE.name)
            json.dump(data, FILE, indent=2)
            FILE.write("\n")
            FILE.flush()
            os.fsync(FILE.fileno())
        # Windows cannot replace a file while its temporary handle is open.
        os.replace(PathTemporary, path)
    finally:
        if PathTemporary is not None:
            PathTemporary.unlink(missing_ok=True)


@contextlib.contextmanager
def _lockCell(path, key):
    with path.open("a+b") as Lock:
        Lock.seek(0)
        try:
            if os.name == "nt":
                msvcrt.locking(Lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                fcntl.flock(Lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as e:
            if e.errno in (errno.EACCES, errno.EAGAIN):
                raise ServerError("Another server operation owns cell " + key) from e
            raise
        try:
            yield
        finally:
            if os.name == "nt":
                Lock.seek(0)
                msvcrt.locking(Lock.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(Lock, fcntl.LOCK_UN)


def _createCellLockPath(root, key):
    Cell = root / "cells" / hashlib.sha256(key.encode()).hexdigest()
    Cell.mkdir(parents=True, exist_ok=True)
    return Cell / ".lock"


def _digestFile(path):
    Digest = hashlib.sha256()
    with path.open("rb") as FILE:
        for DATA in iter(lambda: FILE.read(1024 * 1024), b""):
            Digest.update(DATA)
    return Digest.hexdigest()


def _parseURL(value):
    URL = urlsplit(value)
    if (URL.scheme not in ("http", "https") or not URL.netloc or URL.username
            or URL.password or URL.query or URL.fragment):
        raise ServerError("--server requires an HTTP(S) base URL without credentials, query or fragment")
    return urlunsplit((URL.scheme.lower(), URL.netloc.lower(), URL.path.rstrip("/"), "", ""))


def _resolveSSH(host):
    """The server an SSH alias names: its resolved user, host and port, and
    the endpoint that openquake-webui.service starts the web interface on."""
    if shutil.which("ssh") is None:
        raise ServerError("--ssh requires ssh on PATH")
    OUT = subprocess.run(["ssh", "-G", host], capture_output=True, text=True)
    if OUT.returncode:
        raise ServerError("ssh -G " + host + " failed: " + OUT.stderr.strip())
    Config = {}
    for Line in OUT.stdout.splitlines():
        Key, _, Value = Line.strip().partition(" ")
        Config.setdefault(Key.lower(), Value.strip())
    for Key in ("localforward", "remoteforward", "dynamicforward"):
        if Key in Config:
            raise ServerError("SSH alias " + host + " declares " + Key + "; name the server with --server URL")
    OUT = subprocess.run(["ssh", "-o", "BatchMode=yes", host, "systemctl", "show", UNIT,
                          "--property=ActiveState", "--property=ExecStart"], capture_output=True, text=True)
    if OUT.returncode:
        raise ServerError("Cannot read " + UNIT + " on " + host + ": " + OUT.stderr.strip())
    Show = dict(Line.partition("=")[::2] for Line in OUT.stdout.splitlines() if "=" in Line)
    if Show.get("ActiveState") != "active":
        raise ServerError(UNIT + " is not active on " + host + " (ActiveState=" + Show.get("ActiveState", "") + ")")
    Match = re.search(r"argv\[\]=([^;]*)", Show.get("ExecStart", ""))
    Argv = shlex.split(Match[1]) if Match else []
    if "webui" not in Argv:
        raise ServerError(UNIT + " on " + host + " does not start `oq webui`")
    Rest = [v for v in Argv[Argv.index("webui") + 1:] if not v.startswith("-")]
    if not Rest or Rest[0] != "start":
        raise ServerError(UNIT + " on " + host + " does not run `oq webui start`")
    Endpoint = Rest[1] if len(Rest) > 1 else HOSTPORT
    RemoteHost, _, RemotePort = Endpoint.rpartition(":")
    if RemoteHost in ("", "0.0.0.0"):
        RemoteHost = "127.0.0.1"
    Identity = ("ssh://" + Config.get("user", "") + "@" + Config.get("hostname", host) + ":"
                + Config.get("port", "22") + "/" + RemoteHost + ":" + RemotePort)
    return {"host": host, "identity": Identity, "remoteHost": RemoteHost, "remotePort": int(RemotePort),
            "source": "ssh " + host + ": " + UNIT + " (oq webui start " + Endpoint + ")"}


@contextlib.contextmanager
def _openTunnel(target):
    """A temporary local forward to the server endpoint, closed on exit,
    failure or interruption; the local port never names the server."""
    with socket.socket() as Probe:
        Probe.bind(("127.0.0.1", 0))
        Port = Probe.getsockname()[1]
    Forward = "127.0.0.1:" + str(Port) + ":" + target["remoteHost"] + ":" + str(target["remotePort"])
    Process = subprocess.Popen(["ssh", "-N", "-o", "BatchMode=yes", "-o", "ExitOnForwardFailure=yes",
                                "-L", Forward, target["host"]],
                               stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    try:
        for _ in range(150):
            if Process.poll() is not None:
                raise ServerError("SSH tunnel to " + target["host"] + " failed: "
                                  + Process.stderr.read().decode(errors="replace").strip())
            with socket.socket() as Client:
                if Client.connect_ex(("127.0.0.1", Port)) == 0:
                    break
            time.sleep(0.1)
        else:
            raise ServerError("SSH tunnel to " + target["host"] + " did not open")
        yield "http://127.0.0.1:" + str(Port), Port
    finally:
        Process.terminate()
        try:
            Process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            Process.kill()
            Process.wait()


@contextlib.contextmanager
def _connectServer(args):
    """The HTTP base URL to use, with the server identity and its source."""
    if args.server is not None:
        URL = _parseURL(args.server)
        yield URL, URL, "--server"
        return
    Target = _resolveSSH(args.ssh)
    with _openTunnel(Target) as (URL, Port):
        print("SSH tunnel: 127.0.0.1:" + str(Port) + " -> " + Target["remoteHost"] + ":"
              + str(Target["remotePort"]) + " on " + args.ssh, file=sys.stderr, flush=True)
        yield URL, Target["identity"], Target["source"]


def _requestServer(server, route, target, archive=None, parentID=None):
    Headers = target.with_suffix(".headers")
    ARGS = ["curl", "--disable", "--silent", "--show-error", "--proto", "=http,https",
            "--output", str(target), "--dump-header", str(Headers),
            "--write-out", "%{http_code}", "--connect-timeout", "10"]
    if archive is not None:
        # Quote curl's multipart filename grammar, independently of shell quoting.
        s = str(archive).replace("\\", "\\\\").replace('"', '\\"')
        ARGS += ["--form", 'archive=@"' + s + '"', "--form-string", "job_ini=job.ini"]
        if parentID is not None:
            ARGS += ["--form-string", "hazard_job_id=" + str(parentID)]
    ARGS += [server + route]
    OUT = subprocess.run(ARGS, capture_output=True, text=True)
    if OUT.returncode:
        raise ServerError("HTTP transport failed: " + OUT.stderr.strip())
    try:
        return int(OUT.stdout)
    except ValueError as e:
        raise ServerError("curl returned no HTTP status") from e


def _readJSON(path):
    # Bound metadata/logs separately from calculation artifacts streamed to disk.
    if path.stat().st_size > 1024 * 1024:
        raise ServerError("API metadata exceeds 1 MiB: " + str(path))
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (ValueError, UnicodeError) as e:
        raise ServerError("API returned invalid JSON; check access/authentication: " + str(path)) from e


def _getJSON(server, route):
    with tempfile.TemporaryDirectory(prefix="esteva-http-") as DIR:
        Target = Path(DIR) / "response"
        Status = _requestServer(server=server, route=route, target=Target)
        if Status != 200:
            raise ServerError("GET " + route + " returned HTTP " + str(Status))
        return _readJSON(Target)


def _readSignature(description):
    Match = re.search(r"\bOQT_SIG=([0-9a-f]{16})\b", description or "")
    return None if Match is None else Match[1]


def _readPackage(path, mode):
    with zipfile.ZipFile(path) as Archive:
        Names = Archive.namelist()
        if len(Names) != len(set(Names)) or [s for s in Names if s.endswith("job.ini")] != ["job.ini"]:
            raise ServerError("Package must contain exactly one unambiguous root job.ini: " + str(path))
        if any(Path(s).is_absolute() or ".." in Path(s).parts for s in Names):
            raise ServerError("Unsafe package member: " + str(path))
        if Archive.testzip() is not None:
            raise ServerError("Corrupt ZIP: " + str(path))
        Ini = configparser.ConfigParser(interpolation=None)
        Ini.read_string(Archive.read("job.ini").decode("utf-8"))
        DATA = {k: v for s in Ini.sections() for k, v in Ini.items(s)}
        Source = json.loads(Archive.read("sourceDisagg.json")) if "sourceDisagg.json" in Names else None
    Signature = _readSignature(DATA.get("description"))
    if Signature is None or DATA.get("calculation_mode") != mode:
        raise ServerError("Package has no valid OQT_SIG or its calculation_mode differs from its cell: " + str(path))
    return {"oqt_sig": Signature, "description": DATA["description"], "vs30": DATA.get("reference_vs30_value"),
            "poes_disagg": DATA.get("poes_disagg"), "sourceDisagg": Source}


def _isPart(key):
    """A cell of one part of a disaggregation, disaggregation/MODEL/SITE/POE:
    its last token is a probability in (0, 1), never the positive integer
    velocity that names the cell of a whole disaggregation."""
    Mode, _, _, Token = key.split("/")
    return Mode == "disaggregation" and re.fullmatch(r"[1-9][0-9]*", Token) is None


def _matchesSelection(args, mode, model, site, VS30):
    return (args.mode in ("all", mode) and (not args.model or model in args.model)
            and (not args.site or site in args.site)
            and (mode == "disaggregation" or not args.vs30 or VS30 in args.vs30))


def _listPackages(args):
    for Mode in ("classical", "scenario", "disaggregation"):
        if args.mode not in ("all", Mode):
            continue
        for PathPackage in sorted(args.run_dir.glob(Mode + "/*/*.zip")):
            Model = PathPackage.parent.name
            if args.model and Model not in args.model:
                continue
            if not PathPackage.name.startswith(Model + "."):
                raise ServerError("Package name disagrees with model directory: " + str(PathPackage))
            s = PathPackage.stem[len(Model) + 1:]
            if Mode == "disaggregation":
                # A part names its probability, <model>.<site>.<POE>; the
                # package of a whole disaggregation names no token.
                Site, Dot, Vs30 = s.partition(".")
                if not Dot:
                    Vs30 = None
            else:
                Site, Vs30 = s.rsplit(".", 1)
            if not Site or Vs30 == "" or any(v in (".", "..") for v in (Model, Site, Vs30)):
                raise ServerError("Invalid cell filename: " + str(PathPackage))
            if not _matchesSelection(args, Mode, Model, Site, Vs30):
                continue
            if Vs30 is None:
                # The cell of a whole disaggregation takes the velocity its job.ini computes with.
                Vs30 = _readPackage(path=PathPackage, mode=Mode)["vs30"]
                if not re.fullmatch(r"[1-9][0-9]*", Vs30 or ""):
                    raise ServerError("Disaggregation package declares no integer reference_vs30_value: "
                                      + str(PathPackage))
            elif Mode == "disaggregation" and _readPackage(path=PathPackage, mode=Mode)["poes_disagg"] != Vs30:
                raise ServerError("Disaggregation part declares a poes_disagg other than the probability of its name: "
                                  + str(PathPackage))
            yield "/".join((Mode, Model, Site, Vs30)), PathPackage


def _readCalculationIdentity(data):
    try:
        return {"calc_id": int(data.get("job_id", data.get("id"))),
                "start_time": datetime.datetime.fromisoformat(data["start_time"]).isoformat(),
                "description": data["description"], "user_name": data["user_name"],
                "calculation_mode": data["calculation_mode"]}
    except (KeyError, TypeError, ValueError) as e:
        raise ServerError("Server did not return a complete calculation identity") from e


def _listCalculations(server):
    """Server calculations carrying a package signature, indexed by OQT_SIG in ID order."""
    OUT = {}
    n = 0
    while True:
        LIST = _getJSON(server=server, route="/v1/calc/list?order_by=id&order_dir=ASC&limit="
                        + str(PAGE) + "&offset=" + str(n))
        if not isinstance(LIST, list):
            raise ServerError("Invalid calculation list")
        for DATA in LIST:
            Signature = _readSignature(DATA.get("description"))
            if Signature is not None:
                OUT.setdefault(Signature, []).append({"id": int(DATA["id"]), "status": DATA["status"]})
        if len(LIST) < PAGE:
            return OUT
        n += len(LIST)


def _listExportFamilies(mode):
    return SCENARIOFAMILIES if mode == "scenario" else FAMILIES


def _listCalculationResults(server, calcID):
    Results = _getJSON(server=server, route="/v1/calc/" + str(calcID) + "/results")
    if not isinstance(Results, list):
        raise ServerError("Expected a result list")
    return Results


def _listCompletedCalculations(server, calcs, mode, family=None):
    """The calculations that make a cell of `mode` done: in a DONE state, with
    the server offering the export family the cell needs."""
    Types = _listExportFamilies(mode)[family or REQUIRED[mode]][0]
    return [v["id"] for v in calcs
            if v["status"] in DONE and any(r["type"] in Types for r in _listCalculationResults(server, v["id"]))]


def _isCompletedCalculation(data, signature, mode):
    """A DONE calculation of the package signature or, for a manual selection
    (no signature), of the cell's calculation mode."""
    if data["status"] not in DONE:
        return False
    if signature is None:
        return data.get("calculation_mode") == mode
    return _readSignature(data.get("description")) == signature


def _resolveRelativePath(path, root):
    """A path relative to the project root when it lies under it."""
    if root is None:
        return str(path)
    try:
        return Path(path).resolve().relative_to(root).as_posix()
    except ValueError:
        return str(path)


def _readCellFields(key):
    Mode, Model, Site, Vs30 = key.split("/")
    return {"mode": Mode, "modelID": Model, "siteID": Site, "Vs30": Vs30}


def _writeResult(args, record, text=None):
    """One result: a JSON line with --json, the text line of the reference products otherwise."""
    if args.json:
        print(json.dumps(record), flush=True)
    elif text is not None:
        print(text, flush=True)


def _buildSourceIdentity(package, parent):
    """A child belongs to this package and this exact server parent generation."""
    Signature = hashlib.sha256(json.dumps(
        {"package": package["oqt_sig"], "parent": _readCalculationIdentity(parent)},
        sort_keys=True).encode()).hexdigest()[:16]
    return {"oqt_sig": Signature,
            "description": re.sub(r"OQT_SIG=[0-9a-f]{16}", "OQT_SIG=" + Signature, package["description"])
            + " OQT_PARENT=" + str(parent["id"]) + " OQT_PRODUCT=SRMW"}


def _matchCalculation(server, package, data):
    """The parent ID when a calculation is this package or its SRMw child."""
    Signature = _readSignature(data.get("description"))
    if Signature == package["oqt_sig"]:
        return int(data["id"])
    Match = re.search(r"\bOQT_PARENT=(\d+)\b", data.get("description") or "")
    if package["sourceDisagg"] is not None and Match is not None:
        Parent = _getJSON(server, "/v1/calc/" + Match[1])
        if (_readSignature(Parent.get("description")) == package["oqt_sig"]
                and _buildSourceIdentity(package, Parent)["oqt_sig"] == Signature):
            return int(Match[1])
    return None


def _buildSourceDisagg(server, path, package, parentID, child, directory):
    """Read mean IMLs from the parent's maps and package its SRMw postprocessor.

    pack adds the requested PoE to the parent. The Engine therefore owns the
    curve interpolation; this client never estimates or substitutes levels.
    Every package holds one site, whose Engine site ID is zero.
    """
    Results = _listCalculationResults(server, parentID)
    if not any(v["type"] == "mean_rates_by_src" for v in Results):
        raise ServerError("SRMw parent has no mean_rates_by_src: " + str(parentID))
    Names = []
    for Result in Results:
        if Result["type"] == "hmaps":
            Names += _downloadResult(server, Result, directory, parentID)
    Names = [s for s in Names if s == "hazard_map-mean_" + str(parentID) + ".csv"]
    if len(Names) != 1:
        raise ServerError("SRMw requires exactly one mean hazard map from parent " + str(parentID))
    with (directory / Names[0]).open(encoding="utf-8", newline="") as FILE:
        Reader = csv.DictReader(s for s in FILE if not s.startswith("#"))
        DATA = list(Reader)
    if len(DATA) != 1:
        raise ServerError("SRMw parent must contain exactly one site")
    Source = package["sourceDisagg"]
    IMTs = [s if s == "PGA" else "SA(" + str(float(s[3:-1])) + ")" for s in Source["imts"]]
    IMLs = []
    for IMT in IMTs:
        COLS = [s for s in Reader.fieldnames if s.startswith(IMT + "-")
                and float(s[len(IMT) + 1:]) == float(Source["poe"])]
        if len(COLS) != 1:
            raise ServerError("SRMw parent map lacks an unambiguous " + IMT + " at PoE " + Source["poe"])
        x = float(DATA[0][COLS[0]])
        if not math.isfinite(x) or x <= 0:
            raise ServerError("SRMw parent map has no positive finite IML for " + IMT)
        IMLs.append(x)
    Target = directory / "sourceDisagg.zip"
    with zipfile.ZipFile(path) as Archive, zipfile.ZipFile(Target, "w", compression=zipfile.ZIP_DEFLATED) as OUT:
        Ini = configparser.ConfigParser(interpolation=None)
        Ini.read_string(Archive.read("job.ini").decode("utf-8"))
        Ini["general"]["description"] = child["description"]
        Ini["general"]["postproc_func"] = "disagg_by_rel_sources.main"
        Ini["general"]["postproc_args"] = repr({"imts": IMTs, "imls_by_sid": {0: IMLs}})
        for k, v in Source["bins"].items():
            Ini["general"][k] = str(v)
        Text = io.StringIO()
        Ini.write(Text)
        OUT.writestr("job.ini", Text.getvalue())
        for Member in Archive.infolist():
            if Member.filename not in ("job.ini", "sourceDisagg.json"):
                OUT.writestr(Member, Archive.read(Member))
    return Target


def _submitCalculation(args, package, identity, mode, directory, parentID=None):
    Response = directory / "response"
    Status = _requestServer(server=args.server_url, route="/v1/calc/run", target=Response,
                            archive=package, parentID=parentID)
    DATA = _readJSON(Response)
    if Status != 200:
        raise ServerError("Submission returned HTTP " + str(Status) + "; server response: " + json.dumps(DATA))
    Identity = _readCalculationIdentity(DATA)
    if Identity["description"] != identity["description"] or Identity["calculation_mode"] != mode:
        raise ServerError("Submission response does not identify the submitted package")
    return Identity["calc_id"], DATA["status"]


def _runSourceDisagg(args, key, path, package, parentID, listing, row):
    Parent = _getJSON(args.server_url, "/v1/calc/" + str(parentID))
    if not _isCompletedCalculation(Parent, package["oqt_sig"], "classical"):
        raise ServerError("SRMw parent changed before submission: " + str(parentID))
    Child = _buildSourceIdentity(package, Parent)
    Calcs = listing.get(Child["oqt_sig"], [])
    Done = _listCompletedCalculations(args.server_url, Calcs, "classical", family="disagg_by_source")
    Active = [v for v in Calcs if v["status"] in ACTIVE]
    Row = dict(row, signature=Child["oqt_sig"])
    if Active:
        for v in Active:
            _writeResult(args, dict(Row, calcID=v["id"], status=v["status"]),
                         "SRMw calculation " + str(v["id"]) + " " + v["status"] + " " + key)
        return
    if Done:
        _writeResult(args, dict(Row, calcID=max(Done), status="skipped"), "SKIP: SRMw complete: " + key)
        return
    with tempfile.TemporaryDirectory(prefix="esteva-srmw-") as DIR:
        Package = _buildSourceDisagg(args.server_url, path, package, parentID, Child, Path(DIR))
        CalcID, Status = _submitCalculation(args, Package, Child, "classical", Path(DIR), parentID=parentID)
    _writeResult(args, dict(Row, calcID=CalcID, status=Status),
                 "SRMw calculation " + str(CalcID) + " " + Status + " " + key + " parent " + str(parentID))


def _runCell(args, key, package, root, partners):
    """Submits the cell's package unless a calculation of its signature is
    complete or unfinished; a disaggregation part waits while a calculation
    of one of its partners, the signatures of the other parts of its
    disaggregation, is unfinished."""
    with _lockCell(path=_createCellLockPath(root, key), key=key):
        Package = _readPackage(path=package, mode=key.split("/")[0])
        Listing = _listCalculations(args.server_url)
        Calcs = Listing.get(Package["oqt_sig"], [])
        Done = _listCompletedCalculations(args.server_url, Calcs, key.split("/")[0])
        Active = [v for v in Calcs if v["status"] in ACTIVE]
        if args.force and Done and Package["sourceDisagg"] is not None:
            Parent = _getJSON(args.server_url, "/v1/calc/" + str(max(Done)))
            Child = _buildSourceIdentity(Package, Parent)
            Active += [v for v in Listing.get(Child["oqt_sig"], []) if v["status"] in ACTIVE]
        Row = dict(_readCellFields(key), path=_resolveRelativePath(package, args.root), signature=Package["oqt_sig"],
                   server=args.server_identity, serverSource=args.server_source)
        # An unfinished calculation is never duplicated, whether or not a
        # complete one exists for the same signature.
        if Active and args.force:
            raise ServerError("Existing calculation is unfinished; wait for it or remove it on the server: "
                              + " ".join(str(v["id"]) for v in Active))
        if Done and not args.force:
            if Package["sourceDisagg"] is not None:
                _runSourceDisagg(args, key, package, Package, max(Done), Listing, Row)
                return
            _writeResult(args, dict(Row, calcID=max(Done), status="skipped"),
                         " ".join(["SKIP: server calculation complete:", key] + [str(v) for v in Done]))
            return
        if Active:
            for v in Active:
                _writeResult(args, dict(Row, calcID=v["id"], status=v["status"]),
                             "Server calculation " + str(v["id"]) + " " + v["status"] + " " + key)
            return
        # The parts of a disaggregation run one at a time, and a whole
        # disaggregation of several probabilities is never submitted.
        Unfinished = [str(v["id"]) for s in partners for v in Listing.get(s, []) if v["status"] in ACTIVE]
        if Unfinished:
            _writeResult(args, dict(Row, calcID=None, status="waiting"),
                         "WAIT: " + key + " until the unfinished part calculation " + " ".join(Unfinished) + " ends")
            return
        if key.split("/")[0] == "disaggregation" and not _isPart(key) \
                and len((Package["poes_disagg"] or "").replace(",", " ").split()) > 1:
            raise ServerError("The package holds several probabilities in poes_disagg; esteva pack writes one "
                              "package per probability: " + str(package))
        with tempfile.TemporaryDirectory(prefix="esteva-submit-") as DIR:
            CalcID, Status = _submitCalculation(args, package, Package, key.split("/")[0], Path(DIR))
        _writeResult(args, dict(Row, calcID=CalcID, status=Status),
                     "Server calculation " + str(CalcID) + " " + Status + " " + key)
        Active = [v["id"] for v in _listCalculations(args.server_url).get(Package["oqt_sig"], [])
                  if v["status"] in ACTIVE]
        if len(Active) > 1:
            Text = ("unfinished calculations share OQT_SIG " + Package["oqt_sig"] + ": "
                    + " ".join(str(v) for v in Active))
            if args.json:
                _writeResult(args, {"warning": Text})
            else:
                print("WARNING:", Text, file=sys.stderr)


def _downloadResult(server, result, directory, calcID):
    if "csv" not in result["outtypes"]:
        raise ServerError("CSV export unavailable for " + result["type"])
    ResultID = int(result["id"])
    Target = directory / (str(ResultID) + ".download")
    Status = _requestServer(server=server, route="/v1/calc/result/" + str(ResultID) + "?export_type=csv", target=Target)
    if Status != 200:
        raise ServerError("Result " + str(ResultID) + " returned HTTP " + str(Status))
    Names = []
    if zipfile.is_zipfile(Target):
        with zipfile.ZipFile(Target) as Archive:
            if Archive.testzip() is not None:
                raise ServerError("Corrupt download for result " + str(ResultID))
            for Member in Archive.infolist():
                s = Member.filename
                if Path(s).name != s or not s.endswith(".csv") or s in Names:
                    raise ServerError("Unexpected or duplicate CSV archive member: " + s)
                Names.append(s)
                PathMember = directory / s
                if PathMember.exists():
                    raise ServerError("Overlapping server exports: " + s)
                with Archive.open(Member) as FILE, PathMember.open("wb") as OUT:
                    shutil.copyfileobj(FILE, OUT)
    else:
        Headers = Target.with_suffix(".headers").read_text(encoding="iso-8859-1")
        LIST = re.findall(r"(?im)^Content-Disposition:\s*(.+)$", Headers)
        if len(LIST) != 1:
            raise ServerError("Missing or ambiguous download filename")
        DATA = email.message.Message()
        DATA["Content-Disposition"] = LIST[0].strip()
        s = DATA.get_filename() or ""
        Prefix = "output-" + str(ResultID) + "-"
        if not s.startswith(Prefix):
            raise ServerError("Download filename does not identify its result")
        s = s[len(Prefix):]
        if Path(s).name != s or not s.endswith(".csv") or (directory / s).exists():
            raise ServerError("Unexpected download filename: " + s)
        os.replace(Target, directory / s)
        Names.append(s)
    for s in Names:
        Match = re.search(r"_(\d+)\.csv$", s)
        if (Match is None and s != "source_metadata.csv") or (Match and int(Match[1]) != calcID):
            raise ServerError("CSV does not belong to the selected calculation: " + s)
        if (directory / s).stat().st_size == 0:
            raise ServerError("Empty downloaded CSV: " + s)
        with (directory / s).open("rb") as FILE:
            if FILE.read(256).lstrip().lower().startswith((b"<html", b"<!doctype", b"{")):
                raise ServerError("Result is not a CSV: " + s)
    Target.unlink(missing_ok=True)
    Target.with_suffix(".headers").unlink(missing_ok=True)
    if not Names:
        raise ServerError("Empty result archive")
    return Names


def _sameProducer(proof, producer):
    """A published output is recognized by its server, cell and calculation ID, not by the whole proof."""
    Recorded = proof.get("producer") if isinstance(proof, dict) else None
    if not isinstance(Recorded, dict) or not isinstance(Recorded.get("identity"), dict):
        return False
    return (Recorded.get("server") == producer["server"] and Recorded.get("key") == producer["key"]
            and Recorded["identity"].get("calc_id") == producer["identity"]["calc_id"]
            and Recorded.get("sourceDisagg") == producer.get("sourceDisagg"))


def _sameFiles(proof, destination):
    Files = proof.get("files")
    return (isinstance(Files, dict)
            and set(Files) == {v.name for v in destination.iterdir() if v.name != ".oqt-remote.json"}
            and all(_digestFile(destination / s) == v for s, v in Files.items()))


def _planLegacyMoves(args, destination):
    """Where each file of a previous generation goes under <root>/legacy/:
    its path relative to the root, never over an existing file."""
    if args.root is None:
        raise ServerError("--replace requires --root, the project root that holds legacy/")
    try:
        Relative = destination.resolve().relative_to(args.root)
    except ValueError as e:
        raise ServerError("--replace requires the output directory under the project root: " + str(destination)) from e
    Moves = [(v, args.root / "legacy" / Relative / v.name) for v in sorted(destination.iterdir())]
    Taken = [str(t) for _, t in Moves if t.exists()]
    if Taken:
        raise ServerError("A legacy destination already exists; nothing was moved: " + Taken[0])
    return Moves


def _readManualCell(args):
    """The one cell that a manual selection names: --mode classical or
    disaggregation and one --model, --site and --vs30."""
    if not (args.mode in ("classical", "disaggregation")
            and all(getattr(args, s) is not None and len(getattr(args, s)) == 1 for s in ("model", "site", "vs30"))):
        raise ServerError("--calc-id " + str(args.calc_id) + " carries the OQT_SIG of no selected package; name its "
                          "cell with --mode classical or disaggregation and one --model, --site and --vs30 to "
                          "publish it as a manual selection")
    Model, Site, Vs30 = (next(iter(getattr(args, s))) for s in ("model", "site", "vs30"))
    if not re.fullmatch(r"[1-9][0-9]*", Vs30):
        raise ServerError("--vs30 of a manual selection must be a positive integer: " + Vs30)
    if any(v in (".", "..") or "/" in v or "\\" in v for v in (Model, Site)):
        raise ServerError("Invalid cell of a manual selection: " + Model + "/" + Site)
    return "/".join((args.mode, Model, Site, Vs30))


def _checkManualCell(data, key, calcID):
    """A manual selection publishes a calculation only in the cell its own
    identity marks name: the VS30s and OQT_MODE marks of its description,
    when present, must be the velocity and the mode of the cell."""
    Mode, _, _, Vs30 = key.split("/")
    for Mark, Value in (("VS30s", Vs30), ("OQT_MODE", MODES[Mode])):
        Declared = re.findall(r"(?i)\b" + Mark + r"\s*=\s*([^\s.]+)", data.get("description") or "")
        if any(v != Value for v in Declared):
            raise ServerError("Calculation " + str(calcID) + " declares " + Mark + "=" + ", ".join(Declared)
                              + "; it is not a calculation of cell " + key)


def _extractCell(args, key, package, calcID, root, childID=None):
    """Publishes the cell's calculation; without a package, the calculation
    calcID is a manual selection, recorded as such in the receipt."""
    with _lockCell(path=_createCellLockPath(root, key), key=key):
        Mode = key.split("/")[0]
        Package = None if package is None else _readPackage(path=package, mode=Mode)
        Signature = None if Package is None else Package["oqt_sig"]
        if calcID is None:
            Done = _listCompletedCalculations(args.server_url, _listCalculations(args.server_url).get(Signature, []), Mode)
            if not Done:
                if args.json:
                    _writeResult(args, {"warning": "No complete server calculation: " + key})
                else:
                    print("No complete server calculation:", key)
                return
            calcID = max(Done)
        DATA = _getJSON(server=args.server_url, route="/v1/calc/" + str(calcID))
        if not _isCompletedCalculation(DATA, Signature, Mode):
            raise ServerError("Calculation " + str(calcID) + " is not a complete calculation of " + key)
        if package is None:
            _checkManualCell(DATA, key, calcID)
        Producer = {"server": args.server_identity, "key": key,
                    "sha256": None if package is None else _digestFile(package), "identity": _readCalculationIdentity(DATA)}
        Child = None
        if Package is not None and Package["sourceDisagg"] is not None:
            Child = _buildSourceIdentity(Package, DATA)
            Done = _listCompletedCalculations(args.server_url,
                _listCalculations(args.server_url).get(Child["oqt_sig"], []), Mode, family="disagg_by_source")
            if childID is not None and childID not in Done:
                raise ServerError("Selected SRMw child is not complete for parent " + str(calcID))
            if not Done:
                _writeResult(args, {"warning": "SRMw is not complete for parent " + str(calcID) + ": " + key
                                   + "; run again after the parent completes, then extract"},
                             "WAIT: SRMw is not complete for parent " + str(calcID) + ": " + key)
                return
            Child["calc_id"] = max(Done) if childID is None else childID
            AUX = _getJSON(args.server_url, "/v1/calc/" + str(Child["calc_id"]))
            if not _isCompletedCalculation(AUX, Child["oqt_sig"], Mode):
                raise ServerError("SRMw child changed before extraction: " + key)
            Producer["sourceDisagg"] = _readCalculationIdentity(AUX)
        _, Model, Site, Vs30 = key.split("/")
        Parts = (Mode, Model, Site) if Mode == "disaggregation" and not _isPart(key) else (Mode, Model, Site, Vs30)
        Destination = args.output_dir.joinpath(*Parts)
        Suffix = ".".join(Parts[1:])
        Row = dict(_readCellFields(key), calcID=calcID, server=args.server_identity, serverSource=args.server_source)
        Moves = []
        if Destination.exists() and any(Destination.iterdir()):
            PathProof = Destination / ".oqt-remote.json"
            Proof = _readJSON(PathProof) if PathProof.is_file() else {}
            Same = _sameProducer(Proof, Producer)
            if Same and _sameFiles(Proof, Destination):
                for v in sorted(Destination.iterdir()):
                    _writeResult(args, dict(Row, path=_resolveRelativePath(v, args.root), action="skipped"))
                if not args.json:
                    print("SKIP: verified published server products:", Destination)
                return
            if not args.replace:
                if not Same:
                    raise ServerError("Output belongs to another or unrecorded producer; choose a separate "
                                      "--output-dir or extract with --replace to move it to legacy/: "
                                      + str(Destination))
                raise ServerError("Published output differs from its recorded hashes: " + str(Destination))
            Moves = _planLegacyMoves(args, Destination)
        Results = _listCalculationResults(args.server_url, calcID)
        ResultsChild = [] if Child is None else _listCalculationResults(args.server_url, Child["calc_id"])
        Required = REQUIRED[Mode]
        Destination.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".tmp.remote.", dir=Destination.parent) as DIR:
            Staging = Path(DIR)
            Published = Staging / "products"
            Published.mkdir()
            HasRequired = False
            for Family, (Types, Patterns, Optional) in _listExportFamilies(Mode).items():
                IsChild = Child is not None and Family == "disagg_by_source"
                LIST = [v for v in (ResultsChild if IsChild else Results) if v["type"] in Types]
                if not LIST:
                    continue
                Download = Staging / Family
                Download.mkdir()
                Names = []
                for Result in LIST:
                    Names += _downloadResult(args.server_url, Result, Download, Child["calc_id"] if IsChild else calcID)
                for s in Patterns:
                    if not any(fnmatch.fnmatch(v, s) for v in Names):
                        raise ServerError("Server family " + Family + " is missing " + s)
                Members = sorted(s for s in Names if any(fnmatch.fnmatch(s, v) for v in Patterns + Optional))
                if Mode == "scenario":
                    for s in Members:
                        shutil.move(Download / s, Published / s)
                    with zipfile.ZipFile(package) as Archive:
                        for s in ("rupture_variants.csv", "rupture_distances.csv", "gmm_stats.csv"):
                            if s == "gmm_stats.csv" and s not in Archive.namelist():
                                continue
                            if s not in Archive.namelist():
                                raise ServerError("Scenario package lacks required sidecar " + s)
                            (Published / s).write_bytes(Archive.read(s))
                else:
                    with zipfile.ZipFile(Published / (Family + "." + Suffix + ".zip"), "w",
                                         compression=zipfile.ZIP_DEFLATED) as Archive:
                        for s in Members:
                            Archive.write(Download / s, arcname=s)
                HasRequired |= Family == Required
            if not HasRequired:
                raise ServerError("No complete " + Required + " export family was offered by the server")
            # A server could be rebuilt while exporting; check again before publication.
            AUX = _getJSON(server=args.server_url, route="/v1/calc/" + str(calcID))
            if (not _isCompletedCalculation(AUX, Signature, Mode)
                    or Child is not None and _readCalculationIdentity(AUX) != Producer["identity"]):
                raise ServerError("Calculation " + str(calcID) + " changed while exporting " + key)
            if Child is not None:
                AUX = _getJSON(args.server_url, "/v1/calc/" + str(Child["calc_id"]))
                if (not _isCompletedCalculation(AUX, Child["oqt_sig"], Mode)
                        or _readCalculationIdentity(AUX) != Producer["sourceDisagg"]):
                    raise ServerError("SRMw child changed while exporting " + key)
            Proof = {"producer": Producer, "oqt_sig": Signature or _readSignature(DATA.get("description")),
                     "files": {v.name: _digestFile(v) for v in Published.iterdir()}}
            if package is None:
                Proof["selection"] = "manual"
            _writeJSON(Published / ".oqt-remote.json", Proof)
            for Source, Target in Moves:
                Target.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(Source), str(Target))
                _writeResult(args, dict(Row, path=_resolveRelativePath(Target, args.root), action="archives"))
            if Destination.exists():
                Destination.rmdir()  # only an empty destination is replaceable
            os.replace(Published, Destination)
            for v in sorted(Destination.iterdir()):
                _writeResult(args, dict(Row, path=_resolveRelativePath(v, args.root), action="writes"))
            if not args.json:
                print("SUCCESS: complete server export family published:", Destination)


def _listCell(args, key, package, listing):
    Package = _readPackage(path=package, mode=key.split("/")[0])
    Calcs = listing.get(Package["oqt_sig"], [])
    if Package["sourceDisagg"] is not None:
        Done = _listCompletedCalculations(args.server_url, Calcs, "classical")
        if Done:
            Parent = _getJSON(args.server_url, "/v1/calc/" + str(max(Done)))
            Package.update(_buildSourceIdentity(Package, Parent))
            Calcs = listing.get(Package["oqt_sig"], [])
    if not args.json:
        State = "none"
        if _listCompletedCalculations(args.server_url, Calcs, key.split("/")[0],
                                      family="disagg_by_source" if Package["sourceDisagg"] is not None else None):
            State = "done"
        elif any(v["status"] in ACTIVE for v in Calcs):
            State = "active"
        print(json.dumps({"cell": key, "server": args.server_identity, "oqt_sig": Package["oqt_sig"], "state": State,
                          "calculations": Calcs}))
        return
    Row = dict(_readCellFields(key), path=_resolveRelativePath(package, args.root), signature=Package["oqt_sig"],
               server=args.server_identity, serverSource=args.server_source)
    for v in Calcs or [{"id": None, "status": "none"}]:
        _writeResult(args, dict(Row, calcID=v["id"], status=v["status"]))


def _checkServer(server):
    with tempfile.TemporaryDirectory(prefix="esteva-version-") as DIR:
        Target = Path(DIR) / "version"
        if _requestServer(server=server, route="/v1/engine_version", target=Target) != 200:
            raise ServerError("Cannot read Engine version from " + server)
        if Target.stat().st_size > 1024:
            raise ServerError("Invalid Engine version response")
        Version = Target.read_text(encoding="utf-8").strip()
    if not re.fullmatch(r"\d+\.\d+\.\d+(?:[-+][\w.-]+)?", Version):
        raise ServerError("Endpoint did not return an Engine version; check service and authentication")
    if not isinstance(_getJSON(server=server, route="/v1/calc/list?limit=1"), list):
        raise ServerError("Endpoint did not return the calculation API list")
    return Version


def _readParameters(server, calcID):
    try:
        import numpy
    except ImportError as e:
        raise ServerError("esteva info requires NumPy to read the API's NPZ parameters; OpenQuake is not required on the client") from e
    with tempfile.TemporaryDirectory(prefix="esteva-params-") as DIR:
        Target = Path(DIR) / "oqparam.npz"
        Status = _requestServer(server=server, route="/v1/calc/" + str(calcID) + "/extract/oqparam", target=Target)
        if Status != 200:
            raise ServerError("Stored parameters unavailable: HTTP " + str(Status))
        with zipfile.ZipFile(Target) as Archive:
            if sum(v.file_size for v in Archive.infolist()) > 1024 * 1024:
                raise ServerError("Stored parameter metadata exceeds 1 MiB")
        with numpy.load(Target, allow_pickle=False) as DATA:
            return json.loads(DATA["json"].item())


def _parseArguments(argv):
    Operation = argv[0] if argv else ""
    if Operation not in ("run", "extract", "info", "doctor", "check", "webui"):
        raise ServerError("Unknown or removed mode: " + Operation)
    Parser = argparse.ArgumentParser(prog="esteva " + Operation, description="OpenQuake Server API client; the server's calculations decide each cell by its package signature, never a local record")
    Target = Parser.add_mutually_exclusive_group(required=True)
    Target.add_argument("--server", metavar="URL", help="HTTP(S) base URL for this computer or another reachable server")
    Target.add_argument("--ssh", metavar="HOST", help="Alias of the SSH configuration whose " + UNIT + " serves the engine")
    Parser.add_argument("--json", action="store_true", help="Print every result as a JSON line")
    Parser.set_defaults(mode="all", model=None, site=None, vs30=None, calc_id=None, force=False, list=False,
                        replace=False, root=None)
    if Operation in ("run", "extract", "info"):
        Parser.add_argument("--run-dir", type=Path, default=Path("run"))
        Parser.add_argument("--root", type=Path, help="Project root; result paths are relative to it")
    if Operation == "info":
        Parser.add_argument("calc_id", type=int)
    if Operation in ("run", "extract"):
        Parser.add_argument("--mode", choices=("all", "classical", "scenario", "disaggregation", "disagg"), default="all")
        for s in ("model", "site", "vs30"):
            Parser.add_argument("--" + s)
    if Operation == "run":
        Parser.description = "Submit every selected package whose OQT_SIG has no complete or unfinished calculation on the server, without waiting; a disaggregation part waits while another part of its disaggregation is unfinished, and run submits it on a later call. Use extract --list or info to inspect progress."
        Parser.add_argument("--force", action="store_true", help="Repeat a completed calculation; an unfinished calculation is never duplicated")
    if Operation == "extract":
        Parser.add_argument("--output-dir", type=Path, default=Path("output"))
        Parser.add_argument("--list", action="store_true", help="Print each selected package's cell state and server calculations")
        Parser.add_argument("--calc-id", type=int, help="Publish this calculation: the one of the selected package whose OQT_SIG it carries or, when no selected package carries it, the cell that --mode classical or disaggregation and one --model, --site and --vs30 name, recorded as a manual selection; its VS30s and OQT_MODE marks, when present, must name that cell")
        Parser.add_argument("--replace", action="store_true", help="Move the previous generation of a cell to <root>/legacy/ before publishing")
    if Operation == "webui":
        Parser.add_argument("--skip-browser", "-s", action="store_true", help="Only check and print the server URL")
    ARGS = Parser.parse_args(argv[1:])
    ARGS.operation = Operation
    for s in ("model", "site", "vs30"):
        if getattr(ARGS, s) is not None:
            LIST = {v.strip() for v in getattr(ARGS, s).split(",") if v.strip()}
            if not LIST:
                Parser.error("--" + s + " requires at least one selector")
            setattr(ARGS, s, LIST)
    if ARGS.mode == "disagg":
        ARGS.mode = "disaggregation"
    if ARGS.root is not None:
        ARGS.root = ARGS.root.resolve()
    return ARGS


def _runOperation(ARGS):
    Operation = ARGS.operation
    if shutil.which("curl") is None:
        raise ServerError("Server operation requires curl on PATH")
    with _connectServer(ARGS) as (URL, Identity, Source):
        ARGS.server_url, ARGS.server_identity, ARGS.server_source = URL, Identity, Source
        Version = _checkServer(URL)
        print("Server: " + Identity + " (" + Source + ") Engine: " + Version, file=sys.stderr, flush=True)
        if Operation in ("doctor", "check"):
            import importlib.util
            DATA = {"server": Identity, "serverSource": Source, "engine": Version,
                    "api": "reachable", "submission": "not tested",
                    "client": {"python": sys.executable, "curl": shutil.which("curl"),
                               "numpy_for_info": importlib.util.find_spec("numpy") is not None}}
            if Operation == "doctor":
                DATA = {"server": Identity, "engine_version": Version, "api": "reachable",
                        "submission": "not tested by doctor", "client": dict(DATA["client"], Rscript_for_processing=shutil.which("Rscript"), hazardlib="GMPE/SSM/scenario preparation still requires the configured local library environment")}
            print(json.dumps(DATA) if ARGS.json else json.dumps(DATA, indent=2), flush=True)
            return
        if Operation == "webui":
            _writeResult(ARGS, {"server": Identity, "serverSource": Source, "url": URL}, URL)
            if not ARGS.skip_browser and not webbrowser.open(URL):
                raise ServerError("Could not open browser; use the URL above")
            if ARGS.ssh is not None:
                print("Tunnel open until Ctrl-C", file=sys.stderr, flush=True)
                while True:
                    time.sleep(1)
            return
        if Operation == "info":
            DATA = _getJSON(server=URL, route="/v1/calc/" + str(ARGS.calc_id))
            Signature = _readSignature(DATA.get("description"))
            Packages = []
            if Signature is not None:
                for Key, Package in _listPackages(ARGS):
                    if _matchCalculation(URL, _readPackage(path=Package, mode=Key.split("/")[0]), DATA) is not None:
                        Packages.append({"cell": Key, "package": _resolveRelativePath(Package, ARGS.root)})
            Params = _readParameters(URL, ARGS.calc_id) if DATA["status"] in DONE else None
            OUT = {"server": Identity, "serverSource": Source, "calculation": DATA, "oqparam": Params,
                   "packages": Packages}
            print(json.dumps(OUT) if ARGS.json else json.dumps(OUT, indent=2), flush=True)
            return
        Root = ARGS.run_dir.resolve() / "_remote" / hashlib.sha256(Identity.encode()).hexdigest()
        Selected = list(_listPackages(ARGS))
        if Operation == "extract" and ARGS.calc_id is not None and not ARGS.list:
            DATA = _getJSON(server=URL, route="/v1/calc/" + str(ARGS.calc_id))
            Selected = [(k, p, _matchCalculation(URL, _readPackage(path=p, mode=k.split("/")[0]), DATA))
                        for k, p in Selected]
            Selected = [(k, p, n) for k, p, n in Selected if n is not None]
            if len(Selected) > 1:
                raise ServerError("--calc-id " + str(ARGS.calc_id) + " must carry the OQT_SIG of exactly one selected package; matched " + str(len(Selected)))
            if Selected:
                Key, Package, ParentID = Selected[0]
                _extractCell(ARGS, key=Key, package=Package, calcID=ParentID, root=Root,
                             childID=ARGS.calc_id if ParentID != ARGS.calc_id else None)
                return
            # A calculation that carries the signature of a package the filters
            # hide belongs to that package; it is never a manual selection.
            Everything = argparse.Namespace(**dict(vars(ARGS), mode="all", model=None, site=None, vs30=None))
            Hidden = [p for k, p in _listPackages(Everything)
                      if _matchCalculation(URL, _readPackage(path=p, mode=k.split("/")[0]), DATA) is not None]
            if Hidden:
                raise ServerError("--calc-id " + str(ARGS.calc_id) + " carries the OQT_SIG of "
                                  + _resolveRelativePath(Hidden[0], ARGS.root) + ", which the selection excludes; "
                                  "select the cell of that package")
            if "OQT_PRODUCT=SRMW" in (DATA.get("description") or ""):
                raise ServerError("The selected SRMw child requires its matching parent package")
            _extractCell(ARGS, key=_readManualCell(ARGS), package=None, calcID=ARGS.calc_id, root=Root)
            return
        if not Selected:
            raise ServerError("No packages match the selected cell filters under " + str(ARGS.run_dir))
        if Operation == "run":
            Signatures = {k: _readPackage(path=p, mode="disaggregation")["oqt_sig"] for k, p in Selected if _isPart(k)}
            Failures = 0
            for Key, Package in Selected:
                Partners = [v for k, v in Signatures.items()
                            if k != Key and k.rsplit("/", 1)[0] == Key.rsplit("/", 1)[0]]
                try:
                    _runCell(ARGS, key=Key, package=Package, root=Root, partners=Partners)
                except (ServerError, OSError, ValueError, zipfile.BadZipFile) as e:
                    Failures += 1
                    # With --json the caller reports the record; the text mode prints the line.
                    if ARGS.json:
                        _writeResult(ARGS, {"error": Key + ": " + str(e)})
                    else:
                        print("FAILED:", Key, str(e), file=sys.stderr)
            if Failures:
                raise ServerError(str(Failures) + " of " + str(len(Selected)) + " selected cells failed")
            return
        if ARGS.list:
            Listing = _listCalculations(URL)
            for Key, Package in Selected:
                _listCell(ARGS, key=Key, package=Package, listing=Listing)
            return
        for Key, Package in Selected:
            _extractCell(ARGS, key=Key, package=Package, calcID=None, root=Root)


def main():
    ARGS = _parseArguments(sys.argv[1:])
    try:
        _runOperation(ARGS)
    except (ServerError, OSError, ValueError, zipfile.BadZipFile) as e:
        if ARGS.json:
            print(json.dumps({"error": str(e)}), flush=True)
        else:
            print("ERROR:", e, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    try:
        main()
    except ServerError as e:
        print("ERROR:", e, file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print("Client interrupted; accepted server work is not cancelled. Reuse the same --server selection to reconcile the remaining packages.", file=sys.stderr)
        sys.exit(130)
