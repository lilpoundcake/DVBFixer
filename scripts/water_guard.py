"""Second private trial: protect strong water-donor contacts to known protein oxygens."""

import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np

from scripts import water_turn as water
from scripts.contact_rank import AA, SIDE

RULE = """Apply to both previous 34-mask CPU cis panels, and separately to
three additional H seeds on the six stress cases. Preserve original refusal
and trigger rules. Require observed water occupancy one and valid X-ray frame.
Preserve all original water-donor contacts to canonical other-residue backbone
O, ASP/GLU and ASN/GLN carbonyl O with O-O 2.5..3.4, H-O 1.4..2.5 and angle
>=150, allowing either H for a given acceptor image. Same rounded rigid grid
and displacement objective. Abstain if none pass. This does not evaluate
alternative protonation, complete H networks or binding energetics."""


def strong(p, oxygen):
    return {
        i
        for i, a in enumerate(oxygen)
        if 2.5 <= np.linalg.norm(p[0] - a) <= 3.4
        and any(
            1.4 <= np.linalg.norm(h - a) <= 2.5 and water.angle_degrees(p[0], h, a) >= 150
            for h in p[1:]
        )
    }


def protein_oxygen(k, line):
    res = line[17:20].decode()
    return (
        line.startswith(b"ATOM  ")
        and line[16:17] == b" "
        and res in AA
        and line[76:78].strip() == b"O"
        and float(line[54:60]) == 1
        and (k[-1] == "O" or k[-1] in SIDE.get(res, ()))
    )


def guarded(path, source, target):
    from scripts.trial_transfer import validate_frame

    validate_frame(source)
    original = water.eligible
    nearby = water.nearby
    rigid = water.rigid
    atoms = water.inventory(path.read_bytes())
    oxygen = []

    def eligible(keys, records, observed, owned, graph):
        return (
            original(keys, records, observed, owned, graph) and float(observed[keys[0]][54:60]) == 1
        )

    def neighbors(*args):
        for label, point, cut in nearby(*args):
            key = label[0]
            if protein_oxygen(key, atoms[key]):
                oxygen.append(point)
            yield label, point, cut

    def accept(p, q):
        return rigid(p, q) and strong(p, oxygen) <= strong(q, oxygen)

    # One private process per driver; preserve the first trial's search order.
    with (
        patch.object(water, "eligible", eligible),
        patch.object(water, "nearby", neighbors),
        patch.object(water, "rigid", accept),
    ):
        return original_turn(path, source, target)


original_turn = water.turn


def run(root):
    root.mkdir()
    (root / "protocol.json").write_text(
        json.dumps(
            dict(
                rule=RULE,
                code=water.sha(Path(__file__).read_bytes()),
                trial=water.sha(Path(water.__file__).read_bytes()),
            )
        )
    )
    with patch.object(water, "turn", guarded):
        water.main(root)
    stress = Path("tmp/h-seed-stress-01")
    water.checked(
        stress / "plan.json", "4cd41adc2be9b1080d528e21b61c602c07ae6945e8e6748558ee64b9c4fca4d6"
    )
    rows = []
    for seed in ("41", "42", "43"):
        base = stress / seed
        grid = json.loads((base / "grid.json").read_bytes())
        records = water.read(base / "readback.csv")
        if len(records) != 6 or {r["source_sha"] for r in records} != grid.keys():
            raise ValueError("stress coverage")
        for r in records:
            case = grid[r["source_sha"]]["case"]
            for label, fn in (("minimum", original_turn), ("protected", guarded)):
                with patch.object(water, "turn", fn):
                    row, proof = water.run_one(base, root / seed / label / r["case"], case, r)
                rows.append(dict(seed=seed, arm=label, **row, **proof))
        water.topology.cache_clear()
    water.write(root / "stress.csv", rows)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
