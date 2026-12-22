"""Private synthetic context controls. Freeze and verify never import the solver."""

import argparse
import hashlib
import json
import math
from pathlib import Path

SITE = ("A", "89", "")
START = Path(
    "tmp/joint-arg-fit-01/starts/28d2e1f0e76c58ef1ddd1bf8071aee1a485bd87ac5662f49e17491af1e734302/271.pdb"
)
ROOT = Path("tmp/light-context-01")
PLAN_SHA = "d93ff56a325185ca2965e9e9405b92e25475ca2376f70e4d302bb88343e13ff7"
HEAVY = {"CG", "CD", "NE", "CZ", "NH1", "NH2"}
H_GROUPS = {
    "CB": "HB2 HB3",
    "CG": "HG2 HG3",
    "CD": "HD2 HD3",
    "NE": "HE",
    "NH1": "HH11 HH12",
    "NH2": "HH21 HH22",
}
# File, residue, anchor, direction from NH1, diagonal proper rotation, element inventory.
GROUPS = {
    "DAN": ("1VCU", "DAN A 381", "O1B", (0, 0, -1), (-1, 1, -1), "C" * 11 + "N" + "O" * 8),
    "EPE": ("1VCU", "EPE A 382", "O3S", (-1, -1, -2), (-1, 1, -1), "C" * 8 + "NN" + "O" * 4 + "S"),
    "SO4": ("protein_context/5j13_selected", "SO4 B 301", "O1", (0, 0, -1), (1, -1, -1), "OOOOS"),
    "HOH": ("protein_context/5j13_selected", "HOH A 201", "O", (0, 0, -1), (1, 1, 1), "O"),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def xyz(line):
    return tuple(float(line[i : i + 8]) for i in (30, 38, 46))


def fields(point):
    result = "".join(f"{v:8.3f}" for v in point).encode()
    require(len(result) == 24 and all(map(math.isfinite, point)), "invalid xyz")
    return result


def name(line):
    return line[12:16].decode().strip()


def target(line):
    return line.startswith(b"ATOM  ") and line[17:27] == b"ARG A  89 "


def transplant(data, kind, mode):
    file, key, anchor, direction, signs, inventory = GROUPS[kind]
    path = Path("tests/fixtures") / (file + ".pdb")
    raw = path.read_bytes()
    group = [l for l in raw.splitlines() if l.startswith(b"HETATM") and l[17:26] == key.encode()]
    require(
        sorted(l[76:78].decode().strip() for l in group) == sorted(inventory)
        and all(
            l[16:17] == b" " and float(l[54:60]) == 1 and name(l)[0] == l[76:78].decode().strip()
            for l in group
        ),
        "donor inventory",
    )
    origin = next(xyz(l) for l in group if name(l) == anchor)
    lines = data.splitlines(keepends=True)
    nh = next(l for l in lines if target(l) and name(l) == "NH1")
    radius = 60 if mode == "far" else 2.85
    center = [v + radius * d / math.hypot(*direction) for v, d in zip(xyz(nh), direction)]
    serials = {name(l): 9001 + i for i, l in enumerate(group)}
    require(len(serials) == len(group), "duplicate donor name")
    extra = []
    for l in group:
        point = [c + s * (v - o) for c, s, v, o in zip(center, signs, xyz(l), origin)]
        extra.append(
            b"HETATM%5d" % serials[name(l)]
            + l[11:21]
            + b"z"
            + l[22:30]
            + fields(point)
            + l[54:]
            + b"\n"
        )
    # Explicit synthetic sulfate star; the fixture has no CONECT table.
    if kind == "SO4":
        for src, dst in [("S", ["O1", "O2", "O3", "O4"])] + [(f"O{i}", ["S"]) for i in range(1, 5)]:
            extra.append(b"CONECT" + b"".join(b"%5d" % serials[n] for n in [src, *dst]) + b"\n")
        if mode.startswith("refuse"):
            pair = [int(nh[6:11]), serials[anchor]]
            if mode == "refuse-reverse":
                pair.reverse()
            extra.append(b"CONECT%5d%5d\n" % tuple(pair))
    require(lines[-1][:6].strip() == b"END", "terminal END")
    return b"".join(lines[:-1] + extra + lines[-1:]), dict(
        donor=str(path),
        sha256=sha(raw),
        residue=key,
        anchor=anchor,
        direction=direction,
        rotation_diagonal=signs,
        radius=radius,
        serials=serials,
        chain="z",
    )


def inspect_input(data):
    lines = data.splitlines()
    atoms = [l for l in lines if l.startswith((b"ATOM  ", b"HETATM"))]
    ids = {int(l[6:11]) for l in atoms}
    require(len(ids) == len(atoms), "serial collision")
    for l in lines:
        if l.startswith(b"CONECT"):
            refs = [int(l[i : i + 5]) for i in range(6, len(l.rstrip()), 5)]
            require(
                len(refs) >= 2 and set(refs) <= ids and len(set(refs)) == len(refs), "bad CONECT"
            )
    moving = [l for l in atoms if target(l) and name(l) in HEAVY]
    require(len(moving) == 6 and {name(l) for l in moving} == HEAVY, "ARG mask")
    added = [l for l in atoms if l[21:22] == b"z"]
    fixed = [l for l in atoms if l not in moving and l not in added]
    require(sum(l[17:20] == b"HOH" for l in fixed) == 81, "native water inventory")
    if added:

        def gap(records):
            return min(math.dist(xyz(l), xyz(a)) for l in records for a in added)

        return {"moving_gap": gap(moving), "fixed_gap": gap(fixed)}
    return {}


def panel():
    base = START.read_bytes()
    plan = {
        "scope": "Synthetic rigid transplants into staged 1DSL ARG A89 pose 271. Engineering controls only; no native complex, recovery or scientific qualification claims.",
        "selection": "Old staged ARG starts contained water only. Paired context masked inputs with nonwater groups lacked this ARG mask. Directions chosen for fixed-atom clearance on staged coordinates only.",
        "placement": "Rotate around donor anchor, translate anchor relative to NH1, round to PDB precision. Preserve 81 waters. SO4 star and both implausible NH1-O1 cross-links are synthetic.",
        "criteria": "All cases retained. Require finite nonincreasing score, exact output outside six xyz fields, H inventory and attachment. Record issues and post-fit distances. Far matches baseline; contact response measured separately. Both cross-links must refuse. No complex parameterization.",
        "start": str(START),
        "start_sha256": sha(base),
        "site": SITE,
        "cases": {},
    }
    files = {}
    cases = [("base", "base")] + [(k, m) for k in GROUPS for m in ("contact", "far")]
    cases += [("SO4", "refuse-forward"), ("SO4", "refuse-reverse")]
    for kind, mode in cases:
        data, donor = (base, {}) if kind == "base" else transplant(base, kind, mode)
        gaps = inspect_input(data)
        if donor:
            require(
                gaps["fixed_gap"] > 2.8
                and (
                    gaps["moving_gap"] > 50
                    if mode == "far"
                    else abs(gaps["moving_gap"] - 2.85) < 0.002
                ),
                "placement",
            )
        label = kind + "-" + mode
        files[label + ".pdb"] = data
        plan["cases"][label] = dict(mode=mode, donor=donor, sha256=sha(data), **gaps)
    files["plan.json"] = (json.dumps(plan, indent=2, sort_keys=True) + "\n").encode()
    return files


def verify(root):
    files = panel()
    require(sha(files["plan.json"]) == PLAN_SHA, "plan differs from preregistration")
    for key, data in files.items():
        require((root / key).read_bytes() == data, f"changed frozen file: {key}")
    return json.loads(files["plan.json"])


def audit(data, result):
    candidate, hydrogens = result["candidate"], result["hydrogens"]
    require(
        set(candidate) == HEAVY
        and set(hydrogens) == {h for g in H_GROUPS.values() for h in g.split()},
        "atom names",
    )
    for p in [*candidate.values(), *hydrogens.values()]:
        require(len(p) == 3 and all(map(math.isfinite, p)), "invalid coordinates")
    expected = []
    for l in data.splitlines(keepends=True):
        if target(l) and name(l) in candidate:
            l = l[:30] + fields(candidate[name(l)]) + l[54:]
        expected.append(l)
    require(result["output"] == b"".join(expected), "unexpected PDB edit")
    centers = dict(candidate, CB=next(xyz(l) for l in expected if target(l) and name(l) == "CB"))
    for center, group in H_GROUPS.items():
        for h in group.split():
            require(0.90 < math.dist(centers[center], hydrogens[h]) < 1.2, f"attachment {h}")
    before, after = float(result["before"]), float(result["after"])
    require(math.isfinite(before) and math.isfinite(after) and after <= before + 1e-8, "score")
    require(isinstance(result["issues"], list), "issues")
    return dict(
        before=before,
        after=after,
        issues=result["issues"],
        output_sha256=sha(result["output"]),
        **inspect_input(result["output"]),
    )


def run(root, optimize):
    plan = verify(root)
    rows = {}
    baseline = None
    for label in sorted(plan["cases"], key=lambda key: key != "base-base"):
        case = plan["cases"][label]
        data = (root / (label + ".pdb")).read_bytes()
        refusal = case["mode"].startswith("refuse")
        try:
            try:
                result = optimize(data, SITE)
            except ValueError as exc:
                if refusal and "conect" in str(exc).lower():
                    rows[label] = {"refused": str(exc)}
                    continue
                raise
            require(not refusal, "accepted dangerous bond")
            row = audit(data, result)
            if case["mode"] == "base":
                baseline = result
            else:
                require(baseline is not None, "missing baseline")
                row["max_shift_vs_base"] = max(
                    math.dist(result[k][n], baseline[k][n])
                    for k in ("candidate", "hydrogens")
                    for n in baseline[k]
                )
                row["score_delta_vs_base"] = max(
                    abs(row[k] - baseline[k]) for k in ("before", "after")
                )
                if (
                    case["mode"] == "far"
                    and max(row["max_shift_vs_base"], row["score_delta_vs_base"]) > 1e-7
                ):
                    row["error"] = "far control changed"
            rows[label] = row
        except Exception as exc:
            rows[label] = {"error": repr(exc)}
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "verify", "run"))
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    if args.action == "freeze":
        payload = panel()
        require(sha(payload["plan.json"]) == PLAN_SHA, "plan differs from preregistration")
        args.root.mkdir(exist_ok=False)
        for key, data in payload.items():
            (args.root / key).write_bytes(data)
    if args.action == "run":
        from scripts.light_arg import optimize

        with (args.root / "results.json").open("x") as stream:
            rows = run(args.root, optimize)
            json.dump(rows, stream, indent=2, default=str, allow_nan=False)
        raise SystemExit(int(any(r.get("error") or r.get("issues") for r in rows.values())))
    verify(args.root)
    print(sha((args.root / "plan.json").read_bytes()))
