"""Private post-prepare ARG relaxation. Original heavy atoms and environment stay fixed."""

import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import key, topology
from scripts.dec22_audit import rmsd
from scripts.dec22_refine import NAMES, PROBE
from scripts.next_arg_hfit import evaluate
from scripts.pilot_arg_h import NAMES as H
from scripts.probe_grid_strict import inventory, ownership, sha, xyz
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

PANELS = {
    "development": ("next-arg-rank-01", "arg-five", "rank"),
    "transfer": ("next-arg-rank-transfer-01", "arg-five-transfer", "rank"),
    "six": ("exposure-run-01", "exposure-new", "radial_five"),
}
RULE = """All 34 archived radial five winners with analytical H. No reselection.
ff14SB/TIP3P full nonperiodic NoCutoff, CPU one thread, LocalEnergyMinimizer
1 kJ/mol/nm, max 500 iterations. Tether the six new heavy atoms to the
analytical start at 10000 kJ/mol/nm^2. Free their H and HB2/HB3 only.
Freeze rounded output before Probe or reference readback. No fallback.
Primary: broad + site + expanded nuclear Probe + symmetric RMSD <=1 A.
Report all outputs including failures. Repeat the six in a new process."""


def admitted(raw, source, target, record):
    site = tuple(target["site"])
    if target["res"] != "ARG" or sorted(target["names"]) != NAMES:
        raise ValueError("unexpected mask")
    mobile = {(*site, n) for n in set(NAMES) | H}
    before = inventory(source)
    atoms = inventory(raw)
    if (
        mobile & before.keys()
        or not mobile <= atoms.keys()
        or not ownership(raw, record)
        or record.added_keys() != atoms.keys() - before.keys()
        or not before.keys() <= atoms.keys()
        or any(xyz(atoms[k]) != xyz(line) for k, line in before.items())
    ):
        raise ValueError("ownership or observation mismatch")
    if any(
        atoms[k][17:20] != b"ARG" or atoms[k][76:78].strip() != k[-1][0].encode() for k in mobile
    ):
        raise ValueError("unexpected mobile atom")
    return mobile


def render(raw, points):
    atoms = inventory(raw)
    for k, p in points.items():
        if np.shape(p) != (3,) or not np.isfinite(p).all():
            raise ValueError("invalid point")
        field = "".join(f"{v:8.3f}" for v in p).encode()
        if len(field) != 24:
            raise ValueError("coordinate overflow")
        line = atoms[k]
        raw = raw.replace(line, line[:30] + field + line[54:], 1)
    return raw


PLANE_RULE = (
    RULE
    + """
Retrospective follow-up: add 50000 kJ/mol/nm^2 on perpendicular displacements
of each of the five N-bound side H from the moving NE/NH1/NH2 plane."""
)


def plane_force(indices):
    force = mm.CustomCompoundBondForce(
        4,
        "25000*(nx*dx+ny*dy+nz*dz)^2/(nx^2+ny^2+nz^2+1e-20);"
        "nx=ay*bz-az*by;ny=az*bx-ax*bz;nz=ax*by-ay*bx;"
        "ax=x2-x1;ay=y2-y1;az=z2-z1;bx=x3-x1;by=y3-y1;bz=z3-z1;"
        "dx=x4-x1;dy=y4-y1;dz=z4-z1",
    )
    for h in ("HE", "HH11", "HH12", "HH21", "HH22"):
        force.addBond([indices[n] for n in ("NE", "NH1", "NH2", h)], [])
    return force


def relax(path, source, target, out, *, plane=False):
    raw = path.read_bytes()
    dat = path.with_suffix(".dat")
    mobile = admitted(raw, source, target, DatRecord.load(dat))
    pdb = app.PDBFile(str(path))
    keys = [key(a) for a in pdb.topology.atoms()]
    records = inventory(raw)
    if (
        len(set(keys)) != len(keys)
        or not mobile <= set(keys)
        or any(
            int(a.id) != int(records[k][6:11])
            for a, k in zip(pdb.topology.atoms(), records, strict=True)
        )
        or any(a != b for a, b in zip(keys, records, strict=True) if a in mobile or b in mobile)
    ):
        raise ValueError("ambiguous PDB transport")
    ff = app.ForceField("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
    system = ff.createSystem(
        pdb.topology,
        nonbondedMethod=app.NoCutoff,
        rigidWater=False,
        constraints=None,
        removeCMMotion=False,
    )
    if system.getNumParticles() != len(keys) or system.getNumConstraints():
        raise ValueError("unexpected particles or constraints")
    anchor = mm.CustomExternalForce("5000*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for name in ("x0", "y0", "z0"):
        anchor.addPerParticleParameter(name)
    start = pdb.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    idx = []
    for i, k in enumerate(keys):
        if k not in mobile:
            system.setParticleMass(i, 0)
        else:
            idx.append(i)
            if k[-1] in NAMES:
                anchor.addParticle(i, start[i])
    system.addForce(anchor)
    if plane:
        system.addForce(plane_force({keys[i][-1]: i for i in idx}))
    context = mm.Context(
        system,
        mm.VerletIntegrator(0.001),
        mm.Platform.getPlatformByName("CPU"),
        {"Threads": "1", "DeterministicForces": "true"},
    )
    context.setPositions(pdb.positions)
    e0 = (
        context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    mm.LocalEnergyMinimizer.minimize(context, 1.0, 500)
    state = context.getState(getPositions=True, getForces=True, getEnergy=True)
    result = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    force = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    e1 = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    fixed = [i for i, k in enumerate(keys) if k not in mobile]
    if (
        not np.array_equal(start[fixed], result[fixed])
        or not np.isfinite([e0, e1]).all()
        or e1 > e0
    ):
        raise ValueError("fixed movement or invalid energy")
    data = render(raw, {keys[i]: result[i] * 10 for i in idx})
    out.parent.mkdir()
    out.write_bytes(data)
    out.with_suffix(".dat").write_bytes(dat.read_bytes())
    if topology(str(path))[1:] != topology(str(out))[1:]:
        raise ValueError("topology changed")
    after = inventory(data)
    moves = {k[-1]: math.dist(xyz(after[k]), xyz(records[k])) for k in mobile}
    return dict(
        pdb_sha=sha(data),
        delta_kj=e1 - e0,
        force_rms=float(np.mean(force[idx] ** 2) ** 0.5),
        heavy_max=max(moves[n] for n in NAMES),
        h_max=max(moves[n] for n in H),
        ne_cz=math.dist(*(xyz(after[*target["site"], n]) for n in ("NE", "CZ"))),
    )


def inputs(panel):
    folder, table, method = PANELS[panel]
    root = Path("tmp") / folder
    grid = json.loads((root / "grid.json").read_bytes())
    rows = [r for r in read(Path(f"docs/research/{table}-2026-12-22.csv")) if r["method"] == method]
    if len(rows) != len(grid) or {r["source_sha"] for r in rows} != grid.keys():
        raise ValueError("incomplete panel")
    for r in rows:
        c = grid[r["source_sha"]]["case"]
        path = root / "analytical" / r["pdb_sha"] / "prepared.pdb"
        checked(path, r["after_sha"])
        checked(path.with_suffix(".dat"), r["dat_sha"])
        if r["case"] != c["label"] or c["source_sha"] != r["source_sha"]:
            raise ValueError("case mismatch")
        yield r, c, path


def freeze(root, panels, *, plane=False):
    root.mkdir()
    (root / "rule.txt").write_text(PLANE_RULE if plane else RULE)
    rows = []
    for panel in panels:
        for r, c, path in inputs(panel):
            (target,) = c["targets"]
            source = checked(c["input"], r["source_sha"])
            row = dict(
                panel=panel,
                case=r["case"],
                source_sha=r["source_sha"],
                initial_sha=r["after_sha"],
                dat_sha=r["dat_sha"],
                refusal="",
            )
            try:
                row.update(
                    relax(path, source, target, root / r["case"] / "prepared.pdb", plane=plane)
                )
            except (ValueError, mm.OpenMMException) as e:
                row["refusal"] = str(e)
            rows.append(row)
    write(root / "choices.csv", rows)
    (root / "freeze.json").write_text(
        json.dumps({f: sha((root / f).read_bytes()) for f in ("rule.txt", "choices.csv")})
    )


def score(root, out):
    for f, d in json.loads((root / "freeze.json").read_bytes()).items():
        checked(root / f, d)
    if (root / "rule.txt").read_text() not in (RULE, PLANE_RULE) or subprocess.check_output(
        [PROBE, "-version"], text=True
    ).strip() != "probe.2.18.211005":
        raise ValueError("unexpected protocol")
    rows = read(root / "choices.csv")
    for panel in dict.fromkeys(r["panel"] for r in rows):
        for row, (old, c, path) in zip(
            (r for r in rows if r["panel"] == panel), inputs(panel), strict=True
        ):
            if row["source_sha"] != old["source_sha"] or row["initial_sha"] != old["after_sha"]:
                raise ValueError("changed input")
            row.update(
                before_rmsd=old["sym_rmsd"],
                before_pairs=old["after_wide"],
                before_site=old["after_site"],
                before_failed=old["after_failed"],
            )
            if row["refusal"]:
                continue
            p = root / row["case"] / "prepared.pdb"
            (target,) = c["targets"]
            site = tuple(target["site"])
            source = checked(c["input"], row["source_sha"])
            data = checked(p, row["pdb_sha"])
            checked(p.with_suffix(".dat"), old["dat_sha"])
            atoms = inventory(data)
            mobile = admitted(data, source, target, DatRecord.load(p.with_suffix(".dat")))
            if render(path.read_bytes(), {k: xyz(atoms[k]) for k in mobile}) != data:
                raise ValueError("nonmobile bytes changed")
            tests = evaluate(p, target, source, PROBE, p.parent / "probe")
            parent = inventory(checked(c["parent"], c["parent_sha"]))
            pose, ref = ({n: xyz(a[*site, n]) for n in NAMES} for a in (atoms, parent))
            row.update(
                sym_rmsd=rmsd(pose, ref),
                exact_rmsd=math.sqrt(sum(math.dist(pose[n], ref[n]) ** 2 for n in NAMES) / 6),
                failed=";".join(tests["failed"]),
                site=int(tests["site"]),
                pairs=tests["expanded"],
                quality=int(tests["passed"]),
                plane_A=tests["metrics"]["side_NH_plane_max_A"],
                plane_H=tests["metrics"]["plane_H"],
                deficit_deg=tests["metrics"]["NH2_max_deficit_deg"],
            )
    write(out, rows)


if __name__ == "__main__":
    mode, folder, *args = sys.argv[1:]
    if mode in ("freeze", "plane"):
        freeze(Path(folder), args or list(PANELS), plane=mode == "plane")
    elif mode == "score":
        score(Path(folder), Path(args[0]))
