"""Second readback: stereo, missing heavy edges, context LINK and repeated H outcomes."""

import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from openmm.app import PDBFile
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.probe_matched_coverage import RINGS
from scripts.probe_public_branch_panel import key, records, xyz

from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.geometry import detect_misplaced_hydrogens, find_d_residues


def links(data):
    return {
        tuple(
            sorted(
                (
                    (
                        l[21:22].decode().strip(),
                        l[22:26].decode().strip(),
                        l[26:27].decode().strip(),
                        l[12:16].decode().strip(),
                    ),
                    (
                        l[51:52].decode().strip(),
                        l[52:56].decode().strip(),
                        l[56:57].decode().strip(),
                        l[42:46].decode().strip(),
                    ),
                )
            )
        )
        for l in data.splitlines()
        if l.startswith(b"LINK  ")
    }


def readback(c, r):
    path = Path(c["input"]).parent / r["arm"] / "prepared.pdb"
    parent = Path(c["parent"])
    inp = Path(c["input"]).read_bytes()
    r["residues"] = "+".join(t["res"] for t in c["targets"])
    r["target_ids"] = ";".join(":".join(t["site"]) for t in c["targets"])
    r["mask"] = ";".join(",".join(t["names"]) for t in c["targets"])
    r["parent_sha"] = c["parent_sha"]
    native = parent.parent / r["arm"] / "prepared.pdb"
    if not native.exists() and r["arm"] == "chemical":
        native = parent.parent / "current/prepared.pdb"
    if native.exists():
        nc = topology(str(native))[0]
        findings = set()
        for t in c["targets"]:
            k = tuple(t["site"])
            points = {n: nc[(*k, n)] for n in t["names"]}
            findings.update(
                audit(str(native), t["res"], "HIP" if t["res"] == "HIS" else t["res"], k, points)
            )
        r["native_local"] = ";".join(sorted(findings))
    if r["published"] != "True":
        return
    data = path.read_bytes()
    declared = DatRecord.load(path.with_suffix(".dat")).variant_overrides or {}
    raw_names = {key(l)[:3]: l[17:20].decode().strip() for l in records(data)}
    r["target_state"] = ";".join(
        declared.get(":".join(t["site"]), raw_names.get(tuple(t["site"]), "absent"))
        for t in c["targets"]
    )
    pc, pe, pg = topology(str(parent))
    ac, ae, ag = topology(str(path))
    target = {(*t["site"], n) for t in c["targets"] for n in t["names"]}

    def heavy_edges(graph, elements):
        return {
            tuple(sorted((k, v)))
            for k in target
            for v in graph.get(k, ())
            if elements.get(v) not in ("H", "D")
        }

    r["target_heavy_edges"] = heavy_edges(pg, pe) == heavy_edges(ag, ae)
    if target <= ac.keys():
        stereo = []
        planar = []
        for t in c["targets"]:
            k = tuple(t["site"])
            frames = [("CA", "N", "C", "CB")]
            if t["res"] == "ILE":
                frames.append(("CB", "CA", "CG1", "CG2"))
            if t["res"] == "THR":
                frames.append(("CB", "CA", "OG1", "CG2"))
            for center, *arms in frames:
                if not all((*k, n) in pc and (*k, n) in ac for n in [center, *arms]):
                    continue
                volumes = [
                    np.linalg.det(
                        [np.subtract(coords[(*k, n)], coords[(*k, center)]) for n in arms]
                    )
                    for coords in (pc, ac)
                ]
                stereo.append(volumes[0] * volumes[1] > 0 and abs(volumes[1]) > 0.05)
            if t["res"] in RINGS:
                ns = [n for n in RINGS[t["res"]][1].split() if n != "OH"]
                coords = np.array([ac[(*k, n)] for n in ns])
                centered = coords - coords.mean(axis=0)
                planar.append(float(np.max(np.abs(centered @ np.linalg.svd(centered)[2][-1]))))
        r["target_stereo"] = all(stereo)
        if planar:
            r["ring_max_offplane_A"] = max(planar)
    pdb = PDBFile(str(path))
    r["global_D"] = len(find_d_residues(pdb.topology, pdb.positions))
    if c["section"] == "context":
        r["lost_LINK"] = len(links(parent.read_bytes()) - links(data))

        def nonprotein_ids(raw):
            return {
                (key(l), l[17:20])
                for l in records(raw)
                if l.startswith(b"HETATM") and l[76:78].strip() not in (b"H", b"D")
            }

        r["kept_component_ids"] = nonprotein_ids(inp) <= nonprotein_ids(data)
        if c["contact"]:
            a, b = map(tuple, c["contact"])
            if {a, b} <= ac.keys():
                r["contact_A"] = math.dist(ac[a], ac[b])
                r["native_contact_A"] = math.dist(pc[a], pc[b])
            if c["depth"] in ("metal", "donor", "metal-neighbor") and a in ac:
                r["nonbonded_metal"] = b not in ag[a]
                if ae[a] == "N" and c["depth"] != "metal-neighbor":
                    r["unprotonated_coordinator"] = not any(ae[v] == "H" for v in ag[a])
                # Report the whole declared coordination shell, not just the masked donor.
                shell = [edge for edge in links(parent.read_bytes()) if b in edge]
                r["metal_parent_shell"] = len(shell)
                if all(set(edge) <= ac.keys() for edge in shell):
                    r["max_shell_distance_delta_A"] = max(
                        (abs(math.dist(ac[u], ac[v]) - math.dist(pc[u], pc[v])) for u, v in shell),
                        default=0.0,
                    )
    if c["section"] in ("hydrogen", "repeat-H"):
        hin = {key(l): xyz(l) for l in records(inp) if l[76:78].strip() == b"H"}
        hfile = {key(l): xyz(l) for l in records(data) if l[76:78].strip() == b"H"}
        r["observed_H"] = len(hin)
        r["kept_observed_H"] = sum(hfile.get(k) == v for k, v in hin.items())
        r["observed_H_parent_ok"] = all(
            {v for v in pg.get(k, ()) if pe[v] != "H"} == {v for v in ag.get(k, ()) if ae[v] != "H"}
            and k in hfile
            for k in hin
        )
        r["H_coordinate_hash"] = hashlib.sha256(repr(sorted(hfile.items())).encode()).hexdigest()
        r["misplaced_H"] = len(detect_misplaced_hydrogens(pdb.topology, pdb.positions))
        if c["section"] == "repeat-H":
            t = c["targets"][0]
            site = tuple(t["site"])
            partner = ("A", "65", "", "H2") if site[1] == "6" else ("A", "69", "", "HG1")
            if (*site, "OG1") in ac and partner in ac:
                r["tracked_OH_A"] = math.dist(ac[(*site, "OG1")], ac[partner])
    r["pass"] = (
        r.get("pass") == "True"
        and r["target_heavy_edges"]
        and r.get("target_stereo", False)
        and not r["global_D"]
        and not r.get("lost_LINK", 0)
        and r.get("kept_component_ids", True)
        and r.get("nonbonded_metal", True)
        and r.get("unprotonated_coordinator", True)
        and r.get("observed_H_parent_ok", True)
    )
    topology.cache_clear()


def main(output, roots):
    rows = []
    for root in roots:
        cs = {c["label"]: c for c in json.loads((root / "plan.json").read_bytes())}
        with (root / "scores.csv").open() as f:
            for r in csv.DictReader(f):
                readback(cs[r["case"]], r)
                rows.append(r)
    with output.open("x") as f:
        w = csv.DictWriter(
            f, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), list(map(Path, sys.argv[2:])))
