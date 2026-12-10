"""Recheck complete parents, then the five frozen shared Zn/Ca repairs and refusals."""
import csv
import json
import math
import subprocess
import sys
from pathlib import Path

from openmm.app import ForceField, PDBFile

from dvbfixer.ffutils import build_glycam_system
from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.chemical_reconstruction_shared_heavy import load_ions, validate_shells
from scripts.probe_public_branch_panel import key, records, sha, xyz
from scripts.readback_matched_coverage import links


def run(folder, path, pins, *options):
    folder.mkdir()
    dest = folder / "prepared.pdb"
    cmd = ["dvbfixer", "prepare", str(path), "--keep-water", "--atom-naming", "standard",
           "-o", str(dest), *pins, *options]
    with (folder / "run.log").open("w") as stream:
        rc = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT).returncode
    (folder / "execution.json").write_text(json.dumps(dict(command=cmd, rc=rc)))
    if bool(rc) == dest.exists() or dest.exists() != dest.with_suffix(".dat").exists():
        raise ValueError(f"{folder}: inconsistent publication")
    return dest


def check(path, original, calcium):
    pdb = PDBFile(str(path))
    ff = (build_glycam_system(["amber14-all.xml", "amber14/GLYCAM_06j-1.xml", "amber14/tip3pfb.xml"],
                              pdb.topology, pdb.positions) if calcium else
          ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml"))
    system = ff.createSystem(pdb.topology)
    old = {key(l): xyz(l) for l in records(original.read_bytes())}
    out = {key(l): xyz(l) for l in records(path.read_bytes())}
    record = DatRecord.load(path.with_suffix(".dat"))
    return dict(particles=system.getNumParticles(), fixed=all(out.get(k) == v for k, v in old.items()),
                dat_exact=record.added_keys() == out.keys() - old.keys(),
                links=links(path.read_bytes()) == links(original.read_bytes()))


def main(plan, out):
    out.mkdir()
    parents = {}
    rows = []
    for c in json.loads(plan.read_bytes()):
        if c["depth"] not in ("metal", "donor") and "metal-neighbor-A205" not in c["label"]:
            continue
        src, parent = Path(c["input"]), Path(c["parent"])
        if sha(src.read_bytes()) != c["source_sha"] or sha(parent.read_bytes()) != c["parent_sha"]:
            raise ValueError("frozen input changed")
        flags = c["flags"]
        pins = [a for i, f in enumerate(flags) if f == "--ccd" and flags[i+1] in {"ZN", "CA"}
                for a in flags[i:i+4]]
        calcium = pins[1] == "CA"
        shared = ["--heavy-backend", "chemical-reconstruction"]
        if parent not in parents:
            dest = run(out / ("parent-" + pins[1]), parent, pins, *shared)
            metrics = check(dest, parent, calcium) if dest.exists() else {}
            parents[parent] = bool(metrics) and all(metrics.values())
            rows.append(dict(case="parent-" + pins[1], admitted=parents[parent], **metrics))
        if not parents[parent]:
            continue
        dest = run(out / c["label"], src, pins, *shared)
        row = dict(case=c["label"], published=dest.exists())
        if dest.exists():
            row.update(check(dest, src, calcium))
            proof_file, = dest.parent.glob("prepared.pdb.shared-*/metal-proof.json")
            proof = json.loads(proof_file.read_bytes())
            contacts, states = validate_shells(dest, proof["repairs"], load_ions(proof["declarations"]), with_h=True)
            target, = c["targets"]
            site = tuple(target["site"])
            name, = target["names"]
            k = (*site, name)
            point = topology(str(dest))[0][k]
            row.update(rmsd=math.dist(point, topology(str(parent))[0][k]),
                       shell_size=len(links(dest.read_bytes())), state=states.get(":".join(site), target["res"]),
                       local=audit(str(dest), target["res"], "HIP" if not calcium else target["res"],
                                   site, {name: point}, coordination=contacts))
        rows.append(row)
        if c["depth"] == "metal":
            chain, n, ic = c["targets"][0]["site"]
            wrong = run(out / (c["label"] + "-HIP"), src, pins, *shared, "--mutate", f"{chain}:{n}{ic}:HIP")
            rows.append(dict(case=c["label"] + "-HIP", published=wrong.exists()))
    with (out / "verified.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in rows for k in row), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]).resolve())
