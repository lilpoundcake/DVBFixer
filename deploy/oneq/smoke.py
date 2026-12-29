"""Disposable local Linux/amd64 image test. Requires Docker and Python 3.11+."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import secrets
import subprocess
import sys
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

if not __debug__:
    raise RuntimeError("Run without -O: assertions check the smoke results")

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("image", nargs="?", help="Local image (default: dvbfixer:oneq-demo or dvbfixer:oneq-full)")
profile = parser.add_mutually_exclusive_group()
profile.add_argument("--demo", action="store_true", help="Run the temporary demo image (default)")
profile.add_argument("--full", action="store_true", help="Run CPU image without a license")
parser.add_argument("--browser", action="store_true", help="Only check account switching with Chrome and playwright-core")
parser.add_argument("--persistent", action="store_true", help="Test --full with a disposable /data volume")
args = parser.parse_args()
if args.persistent and not args.full:
    parser.error("--persistent requires --full")
FULL = args.full
PROFILE_LABEL = "Full" if FULL else "Demo"
IMAGE = args.image or ("dvbfixer:oneq-full" if FULL else "dvbfixer:oneq-demo")
VERSION = json.loads((Path(__file__).resolve().parents[2] / "gui/package.json").read_text())["version"]
TEMPORARY = not args.persistent
ENV = Path(__file__).with_name("full.env.example" if FULL else "demo.env.example")
NAME = "oneq-smoke-" + secrets.token_hex(8)
TOKENS = {user: secrets.token_urlsafe(32) for user in ("alice", "bob")}
PDB = b"""SEQRES   1 A    2  ALA GLY
ATOM      1  CA  ALA A   8       1.000   2.000   3.000  1.00 20.00           C
ATOM      2  CA  GLY A   9       1.001   2.000   3.000  1.00 20.00           C
TER
END
"""
REGISTRATION = json.dumps({"version": 1, "principals": [
    {"id": user, "tokenSha256": hashlib.sha256(token.encode()).hexdigest()}
    for user, token in TOKENS.items()
]})
RUN = ("run", "--platform=linux/amd64", "--pull=never", "--env-file", str(ENV), "-e", "DVBFIXER_AUTH_PRINCIPALS",
       "--tmpfs", "/tmp:rw,noexec,nosuid,size=256m,mode=1777", "--memory=3g" if FULL else "--memory=1g", "--cpus=1",
       "--pids-limit=128", "--cap-drop=ALL", "--security-opt=no-new-privileges")
if FULL and TEMPORARY:
    RUN += ("-e", "DVBFIXER_GUI_DATA_DIR=/tmp/dvbfixer")
if args.persistent:
    RUN += ("--user", "10001:0")


def docker(*args, check=True):
    env = {**os.environ, "DVBFIXER_AUTH_PRINCIPALS": REGISTRATION}
    # A bare docker -e must unset the image default even on a configured host.
    env.pop("DVBFIXER_SERVER_PROFILE", None)
    return subprocess.run(
        ["docker", *args], env=env,
        capture_output=True, text=True, timeout=240 if FULL else 60, check=check,
    )


def start(extra=()):
    global base
    storage = [] if TEMPORARY else ["-v", NAME + ":/data"]
    docker(*RUN, "-d", "--read-only", "--name", NAME, *storage, *extra,
           "-p", "127.0.0.1::5173", IMAGE)
    base = "http://" + docker("port", NAME, "5173/tcp").stdout.strip()
    for _ in range(80):
        try:
            health = api("/api/health", user=None)
            if health["status"] == "ready":
                assert health["restricted"] and health["authenticationRequired"]
                assert health.get("temporaryStorage", False) is TEMPORARY
                assert health["version"] == VERSION
                if FULL:
                    assert health["cpu"] == {"modeller": False}
                return
        except (URLError, ConnectionError):
            time.sleep(0.15)
    raise RuntimeError("Container did not become ready")


def api(route, method="GET", data=None, status=200, user="alice", filename=None, raw=False):
    headers = {"Authorization": "Bearer " + TOKENS[user]} if user else {}
    if filename:
        headers["X-File-Name"] = filename
    elif data is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(data).encode()
    try:
        # Loading CHARMM36 XML under amd64 emulation can leave SSE idle for >30s.
        timeout = 180 if FULL and route.endswith("/events") else 30
        response = urlopen(Request(base + route, data, headers, method=method), timeout=timeout)
    except HTTPError as exc:
        response = exc
    with response:
        body = response.read()
        assert response.status == status, (route, response.status, body[:300])
        return body if raw or status >= 400 else json.loads(body)


def workspace(name):
    wid = api("/api/workspaces", "POST", {"name": name}, 201)["id"]
    root = "/api/workspaces/" + wid
    file = api(root + "/import", "POST", PDB, 201, filename="pair.pdb")["file"]
    return root, f"/api/v1/workspaces/{wid}/jobs", file


def submit(jobs, file, command="diagnose", **values):
    job = api(jobs, "POST", {"command": command, "inputFile": file, "inputs": {"input": file},
                             "values": values, "fastaContent": ""}, 202)
    return jobs + "/" + job["id"]


def terminal(url, expected):
    events = api(url + "/events", raw=True)
    records = [json.loads(row[6:]) for row in events.splitlines() if row.startswith(b"data: ")]
    job = api(url)
    assert records[-1]["status"] == job["status"] == expected, (url, job.get("error"), job["status"])
    return job


def stop():
    docker("kill", "-s", "TERM", NAME)
    assert docker("wait", NAME).stdout.strip() == "0"
    assert "shutting down" in docker("logs", NAME).stdout
    docker("rm", NAME)


def verify_runtime():
    """Run target code in the finished image, never in the cross-build."""
    probe = r"""
import platform, subprocess
from pathlib import Path
import Bio, numpy, scipy, openmm, pdbfixer
import gemmi, propka, MDAnalysis, plotly
from openbabel import openbabel as ob
from rdkit import Chem
import dvbfixer.diagnose.pipeline, dvbfixer.renumber
import dvbfixer.timings

assert platform.machine() == 'x86_64'
import sys
full = sys.prefix == '/opt/cpu'
if full:
    import ssl
    assert ssl.create_default_context().cert_store_stats()['x509_ca'] > 0
    import anarci, parmed, openff.toolkit, openmmforcefields, pyscf, acpype, netCDF4
    assert {openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())} == {'CPU', 'Reference'}
    from dvbfixer.antibody import require_anarci
    from dvbfixer.ffutils import FF_ALIASES, load_forcefield
    from dvbfixer.top.capabilities import TOPOLOGY_FORCE_FIELDS
    for field in TOPOLOGY_FORCE_FIELDS.values():
        assert (Path(sys.prefix) / 'share/dvbfixer/FF' / field.bundle / 'forcefield.itp').is_file()
    for files in {tuple(paths) for paths in FF_ALIASES.values()}:
        load_forcefield(*files)
    require_anarci()
    from openff.toolkit import Molecule
    from openmmforcefields.generators import GAFFTemplateGenerator
    assert GAFFTemplateGenerator(molecules=Molecule.from_smiles('CCO')).forcefield.startswith('gaff')
    assert Path('cpu-linux-64.lock').is_file() and Path('wheel-inventory.txt').is_file()
else:
    import os
    assert os.environ['DVBFIXER_SERVER_PROFILE'] == 'oneq-demo'
    assert os.environ['DVBFIXER_GUI_DATA_DIR'] == '/tmp/dvbfixer'
assert ob.OBConversion().SetInFormat('pdb') and Chem.MolFromSmiles('CC')
assert (Path(sys.prefix) / 'share/dvbfixer/FF/amber19sb.ff/forcefield.itp').is_file()
def output(*args):
    return subprocess.check_output(args, text=True)

assert output('node', '-p', 'process.arch').strip() == 'x64'
assert 'Open Babel' in output('obabel', '-V')
assert output('dvbfixer', '--version').strip() == 'dvbfixer ' + sys.argv[1]
if full:
    help_text = output('dvbfixer', 'homology', '--help')
    assert all(flag in help_text for flag in ('--num-loops', '--no-loop-refine', '--modeller-workers'))
subprocess.run(['python', '-m', 'pip', 'check'], check=True)
if not full:
    assert output('python', '-m', 'pip', 'list', '--format=freeze') == Path('python-inventory.txt').read_text()
packages = output('dpkg-query', '-W', r'-f=${Package}\t${Architecture}\t${Version}\n')
assert sorted(packages.splitlines()) == sorted(Path('os-inventory.txt').read_text().splitlines())
"""
    result = docker("run", "--platform=linux/amd64", "--rm", "--pull=never", "--read-only", "--network=none",
                    "--tmpfs", "/tmp:size=64m,mode=1777", "--entrypoint", "python",
                    IMAGE, "-c", probe, VERSION, check=False)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    print("Target architecture, CLI, imports, pip check and inventories passed")


def check_storage():
    if not FULL:
        for suffix in ("=oneq-full", "=", ""):
            # An --env-file entry survives a bare -e on some Docker clients.
            # Test the image entrypoint without the example file or credentials.
            result = docker("run", "--platform=linux/amd64", "--pull=never", "--network=none",
                            "--rm", "--name", NAME, "-e", "DVBFIXER_SERVER_PROFILE" + suffix,
                            IMAGE, check=False)
            assert result.returncode == 1 and (
                "Demo image requires DVBFIXER_SERVER_PROFILE=oneq-demo" in result.stderr
            ), result.stderr[:400]
        print("Demo rejected overridden, empty and missing profiles")
    if TEMPORARY:
        invalid_path = "/data/sub" if FULL else "/data"
        for invalid in ("DVBFIXER_GUI_DATA_DIR=" + invalid_path, "DVBFIXER_AUTH_PRINCIPALS="):
            result = docker(*RUN, "--rm", "-e", invalid, IMAGE, check=False)
            assert result.returncode and invalid.split("=")[0] in result.stderr, result.stderr[:400]
        for setup in ("mkdir -m 700 /tmp/other && ln -s /tmp/other /tmp/dvbfixer",
                      "mkdir -m 755 /tmp/dvbfixer"):
            result = docker(*RUN, "--rm", "--entrypoint", "sh", IMAGE, "-ec",
                            setup + "\nexec node dist-server/server.js", check=False)
            assert result.returncode and "mode 0700" in result.stderr, result.stderr[:400]
        print("Rejected unsupported path, empty credentials, symlink and shared directory")
        return
    for mount, reason in [
        ((), "dedicated mount"),
        (("-v", NAME + ":/data/dvbfixer"), "dedicated mount at /data; found /data/dvbfixer"),
        (("-v", NAME + ":/data:ro"), "EROFS"),
    ]:
        result = docker(*RUN, "--rm", *mount, IMAGE, check=False)
        assert result.returncode and reason in result.stderr, result.stderr[:400]
    print("Missing, nested and read-only mounts rejected")


DEMO_TOOLS = set("split renumber altlocs prepare minimize protonate diagnose rename atom-names "
                 "top conect puppet pull convert transplant doctor zbs".split())


def web_tools(spec):
    root, jobs, _ = workspace("Tools")
    fixture = Path(__file__).resolve().parents[2] / "tests/fixtures/regressions/1FR2.pdb"
    atoms = b"".join(line for line in fixture.read_bytes().splitlines(True)
                     if line.startswith(b"ATOM  ") and line[21:22] == b"A" and 3 <= int(line[22:26]) <= 7)
    sample = atoms + b"TER\nEND\n"
    source = api(root + "/import", "POST", sample, 201, filename="fragment.pdb")
    donor = api(root + "/import", "POST", sample.replace(b" A   ", b" B   "), 201, filename="donor.pdb")
    fields = {cmd["name"]: cmd for cmd in spec}

    def run(name, file=source["file"], **overrides):
        cmd = fields[name]
        values = {f["flag"]: f["default"] for f in cmd["flags"] if "default" in f}
        values.update(overrides)
        inputs = {cmd["inputs"][0]["dest"]: file} if cmd["inputs"] else {}
        job = api(jobs, "POST", {"command": name, "inputFile": file, "inputs": inputs, "values": values}, 202)
        result = terminal(jobs + "/" + job["id"], "succeeded")
        if name in ("prepare", "minimize"):
            assert any(row["name"].startswith(name + ".") for row in result["timings"]["stages"])
        if name == "minimize":
            log = api(root + "/files/" + result["stdoutLog"], raw=True)
            assert b"FF: " in log and b"FF coverage: OpenMM system built for" in log
        output = result["outputFile"]
        assert output
        content = api(root + "/files/" + output, raw=True)
        assert content
        if name == "transplant":
            assert len(result["provenance"]["resolvedInputs"]) == 2
        if name == "top":
            bundle = {"amber19sb": "amber19sb.ff", "amber": "amber99sb-ildn-lipid21.ff",
                      "charmm": "charmm36_ljpme-jul2022.ff"}[values.get("--ff", "amber19sb")]
            assert f"; Force field: {bundle}".encode() in content
            assert any(o["file"].endswith(".itp") for o in result["provenance"]["outputs"])
            assert any(o["file"].endswith("/conf.pdb") for o in result["provenance"]["outputs"])
        print(f"{PROFILE_LABEL} passed:", name, flush=True)
        return output

    for route, payload in [
        (root + "/altlocs", {"action": "apply", "policy": "occupancy", "fallback": "error"}),
        (jobs.removesuffix("/jobs") + "/naming-conversions", {"target": {"forceField": "amber", "profile": "gromacs"}}),
    ]:
        body = {"inputArtifactId": source["id"], **payload}
        api(route, "POST", body, 404, user="bob")
        if route.endswith("/altlocs"):
            report = api(route, "POST", {**body, "action": "analyze"})["report"]
            body["plan"] = {"schemaVersion": 1, "sourceSha256": report["sourceSha256"],
                            "selections": {row["key"]: row["selected"] for row in report["residues"]}}
        artifact = api(route, "POST", body, 201)["outputArtifact"]
        assert b"ATOM  " in api(root + "/files/" + artifact["file"], raw=True)
    for name in ("split", "rename", "conect", "puppet", "convert", "protonate", "doctor"):
        run(name)
    run("transplant", **{"--donor": donor["file"], "--select": "B"})
    prepared = run("prepare")
    run("pull", prepared, **{"--bond": "A:3:CA A:4:CA", "--max-iter": 10})
    settings = {"--max-iter": 10}
    if FULL:
        settings.update({"--dat": prepared.removesuffix(".pdb") + ".dat", "--ff": "amber19",
                         "--restraint-k": 75.5, "--weak-k": 3, "--verbose": True})
    run("minimize", prepared, **settings)
    run("zbs", **{"--max-iter": 10})
    run("top", prepared)
    if FULL:
        for field in ("amber", "charmm"):
            run("top", prepared, **{"--ff": field})
        run("minimize", prepared, **{"--ff": "charmm2024", "--max-iter": 10})
        run("prepare", **{"--backend": "tleap-reduce"})
        fasta = api(root + "/import", "POST", b">A\nHSKLI\n>B\nHSKLV\n", 201, filename="pair.fa")
        for engine in ("mafft", "muscle", "clustalo"):
            run("msa", fasta["file"], **{"--engine": engine})
        wid = root.split("/")[-1]
        project = api("/api/homology/projects", "POST", {"workspaceId": wid}, 201)
        project.update(workspaceId=wid, targetFasta=">A\nHSKLI\n", templates=[
            {"id": chain, "file": artifact["file"], "chain": chain, "targetChain": "A"}
            for chain, artifact in [("A", source), ("B", donor)]])
        assert api("/api/homology/align", "POST", project)["alignmentGroups"]
        assert api("/api/homology/salign", "POST", project)["structuralAlignment"]
        ligand = docker("exec", NAME, "python", "-c", """
from rdkit import Chem
from rdkit.Chem import AllChem
m = Chem.AddHs(Chem.MolFromSmiles('CCO'))
assert AllChem.EmbedMolecule(m, randomSeed=7) == 0
print(Chem.MolToPDBBlock(m))
""").stdout.encode()
        ethanol = api(root + "/import", "POST", ligand, 201, filename="ethanol.pdb")
        run("parametrize", ethanol["file"])
        run("parametrize", ethanol["file"], **{"--charge-method": "resp"})
    assert api(root + "/files/" + source["file"], raw=True) == sample


def lipid_coverage():
    """Run the same protein + POPC control as the CLI regression through the API."""
    generator = Path(__file__).resolve().parents[2] / "tests/lipid_control.py"
    sample = docker("exec", NAME, "python", "-c", generator.read_text()).stdout.encode()
    root, jobs, _ = workspace("Lipid")
    source = api(root + "/import", "POST", sample, 201, filename="mixed.pdb")["file"]
    prepared = terminal(submit(jobs, source, "prepare"), "succeeded")["outputFile"]
    for field in ("auto", "amber19"):
        url = submit(jobs, prepared, "minimize", **{"--ff": field, "--max-iter": 2})
        result = terminal(url, "succeeded")
        for key in ("outputFile", "stdoutLog"):
            api(root + "/files/" + result[key], user="bob", status=404)
        data = api(root + "/files/" + result["outputFile"], raw=True)
        assert sum(line[17:22] == b"POPCd" for line in data.splitlines()
                   if line.startswith((b"ATOM  ", b"HETATM"))) == 134
        log = api(root + "/files/" + result["stdoutLog"], raw=True)
        if field == "auto":
            assert b"FF: amber+lipid" in log and b"WARNING: FF coverage:" not in log
            assert b"OpenMM system built for 36 residues and 716 particles" in log
        else:
            assert b"FF: amber19" in log and b"excluded 1 residue from minimization (lipid: POPC)" in log
            assert b"OpenMM system built for 35 residues and 582 particles" in log
    print("POPC inclusion, fallback, output and log isolation passed")


def exercise():
    verify_runtime()
    check_storage()
    if FULL:
        fake = "invalid-smoke-key-" + secrets.token_hex(8)
        # A stale inherited path must not enable modeling after license rejection.
        start(extra=("-e", "KEY_MODELLER=" + fake, "-e", "DVBFIXER_MODELLER_FILE=/tmp/stale-license"))
        logs = docker("logs", NAME)
        assert fake not in logs.stdout + logs.stderr
        # A terminal exec inherits the container environment, not the web
        # process's validated license file. Exercise its own initialization.
        probe = docker("exec", NAME, "/opt/cpu/bin/dvbfixer", "--version")
        assert "KEY_MODELLER was supplied but MODELLER initialization failed" in probe.stderr
        assert fake not in probe.stdout + probe.stderr
        assert probe.stdout.startswith("dvbfixer ")
        assert not docker("exec", NAME, "find", "/tmp", "-name", "license").stdout
        lipid_coverage()
        stop()
    start()
    root, jobs, file = workspace("OneQ")
    assert docker("exec", NAME, "id", "-u").stdout.strip() == "10001"
    if TEMPORARY:
        assert docker("exec", NAME, "stat", "-c", "%a", "/tmp/dvbfixer").stdout.strip() == "700"
        docker("exec", NAME, "test", "!", "-e", "/data/projects")
    api(root, status=401, user=None)
    api(root, status=404, user="bob")
    api(jobs, status=404, user="bob")
    api(root + "/files/" + file, status=404, user="bob")
    api(root + "/reveal", "POST", {}, 403)
    api(root + "/fetch-pdb", "POST", {}, 400 if FULL else 403)
    if FULL:
        attachment = api(root + "/import", "POST", b"attachment", 201, filename="notes.bin")
        assert attachment["kind"] == "artifact"
    else:
        api(root + "/import", "POST", PDB, 422, filename="pair.cif")
    if args.persistent:
        assert "temporary storage only" not in docker("logs", NAME).stderr
        large = b"REMARK   1 storage check\n" * 45000 + PDB
        imported = api(root + "/import", "POST", large, 201, filename="large.pdb")
    else:
        api(root + "/import", "POST", b"x" * 1048577, 413, filename="large.pdb")
    spec = api("/api/dvbfixer-spec")
    full_tools = DEMO_TOOLS | {"msa", "parametrize", "cluster", "component-info", "reconstruct-component", "salign"}
    assert {c["name"] for c in spec} == (full_tools if FULL else DEMO_TOOLS)
    api("/api/v1/openapi.json", status=404)
    api("/api/homology/engines", status=200 if FULL else 404)
    api(jobs.removesuffix("/jobs") + "/homology/jobs", "POST", {}, 404)
    for cmd, values in [("model", {}), ("renumber", {"--scheme": "unknown" if FULL else "kabat"}),
                        ("prepare", {"--backend": "unknown" if FULL else "tleap-reduce"}), ("top", {"--ff-dir": "/tmp"}),
                        ("minimize", {"--no-solvent": False}), ("zbs", {"--skip-model": False}),
                        ("transplant", {"--donor": "missing.pdb", "--select": "B"}),
                        ("diagnose", {"--timings-json": "/tmp/report.json"}),
                        ("diagnose", {"--input-dir": "/data"})]:
        denied = api(jobs, "POST", {"command": cmd, "inputFile": file, "values": values}, 422)
        assert json.loads(denied)["error"]["code"] == "PILOT_OPERATION_DENIED"
    assert not api(jobs)
    print("Authentication, ACL, upload limit, capabilities and admission passed")
    report = terminal(submit(jobs, file, **{"--format": "json"}), "succeeded")
    assert report["timings"]["total"] > 0 and 1 <= len(report["timings"]["stages"]) <= 8
    assert report["exitCode"] == 1
    payload = api(root + "/files/" + report["outputFile"])
    engine = payload["steric"]["actual_engine"]
    assert engine == "dvbfixer-python-steric" or (FULL and engine == "molprobity-probe")
    assert payload["summary"]["ERROR"] > 0
    text = terminal(submit(jobs, file), "succeeded")
    assert f"Steric engine: {engine}".encode() in api(root + "/files/" + text["outputFile"], raw=True)
    result = terminal(submit(jobs, file, "renumber", **{"--scheme": "seqres"}), "succeeded")
    output = root + "/files/" + result["outputFile"]
    pdb = api(output, raw=True)
    assert b"ALA A   1" in pdb and b"GLY A   2" in pdb
    assert result["provenance"]["resolvedInputs"][0]["sha256"] == hashlib.sha256(PDB).hexdigest()
    bad = api(root + "/import", "POST", PDB.replace(b"   1.000", b" INVALID"), 201, filename="bad.pdb")
    failed = terminal(submit(jobs, bad["file"]), "failed")
    assert failed["exitCode"] == 2 and not failed["outputFile"]
    print("Real JSON/text findings, renumber, SSE, provenance and invalid PDB passed")
    api(root + "/rename", "PATCH", {"name": "Renamed"})
    _, jobs2, file2 = workspace("Second")
    _, jobs3, file3 = workspace("Third")
    active = submit(jobs, file)
    # Pause the real worker so the queue test does not depend on execution speed.
    pause = """
import os, signal
from pathlib import Path
for p in Path('/proc').glob('[0-9]*/cmdline'):
    if b'diagnose' in p.read_bytes().split(b'\\0'):
        os.kill(int(p.parent.name), signal.SIGSTOP)
        print(p.parent.name)
"""
    pid = str(int(docker("exec", NAME, "python", "-c", pause).stdout))
    api(root + "/rename", "PATCH", {"name": "Busy"}, 409)
    queued = submit(jobs2, file2)
    overflow = terminal(submit(jobs3, file3), "failed")
    assert "queue is full" in overflow["error"]
    api(queued, "DELETE", status=202)
    api(active, "DELETE", status=202)
    docker("exec", NAME, "sh", "-c", 'kill -CONT "$1"', "resume", pid)
    terminal(queued, "cancelled")
    terminal(active, "cancelled")
    assert docker("exec", NAME, "test", "-e", "/proc/" + pid, check=False).returncode == 1
    assert "dvbfixer diagnose" not in docker("top", NAME).stdout
    interrupted = submit(jobs, file)
    assert api(interrupted)["status"] == "running"
    stop()
    if TEMPORARY:
        start()
        assert all(item["id"] != root.rsplit("/", 1)[1] for item in api("/api/workspaces"))
        docker("exec", NAME, "test", "!", "-e", "/tmp/dvbfixer/projects/Renamed")
        # A separate session keeps both scenarios below the normal API rate limit.
        web_tools(spec)
        stop()
        print(f"{PROFILE_LABEL} queue, cancellation, SIGTERM and clean replacement without PVC passed")
        return
    start()
    api(root, status=404, user="bob")
    assert api(root + "/files/" + imported["file"], raw=True) == large
    docker("exec", NAME, "test", "-f", "/data/projects/Renamed/workspace.json")
    assert api(interrupted)["status"] in ("failed", "cancelled")
    assert api(root)["name"] == "Renamed"
    assert api(root + "/files/" + file, raw=True) == PDB
    assert api(output, raw=True) == pdb
    assert api(root + "/files/" + report["outputFile"]) == payload
    assert api(jobs + "/" + report["id"])["timings"] == report["timings"]
    terminal(submit(jobs, file), "succeeded")
    web_tools(spec)
    stop()
    print("Queue, cancellation, SIGTERM, replacement, stable paths and lock reuse passed")


if __name__ == "__main__":
    if not TEMPORARY:
        docker("volume", "create", NAME)
    try:
        if args.browser:
            start()
            for user in TOKENS:
                api("/api/workspaces", "POST", {"name": user + "-private"}, 201, user=user)
            subprocess.run(["node", str(Path(__file__).with_name("session-smoke.cjs"))],
                           input=json.dumps({"base": base, "tokens": TOKENS}), text=True, check=True, timeout=120)
            stop()
        else:
            exercise()
    except Exception:
        print(docker("logs", "--tail", "6", NAME, check=False).stderr, file=sys.stderr)
        raise
    finally:
        docker("rm", "-f", NAME, check=False)
        if not TEMPORARY:
            docker("volume", "rm", NAME)
