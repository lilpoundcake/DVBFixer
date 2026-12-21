"""Isolated replay of the shared heavy builder with a five-atom ARG plane."""

import json
import shutil
import sys
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from scripts.chemical_reconstruction_geometry_comparison import authority
from scripts.chemical_reconstruction_shared_heavy import build
from scripts.pilot_arg_plane import offset
from scripts.probe_arg_coverage import NAMES
from scripts.probe_grid_strict import inventory, sha, xyz
from scripts.trial_transfer import write


def extended(original):
    def constraints(self, **kwargs):
        result = original(self, **kwargs)
        if self.parent.component.component_id != "ARG":
            return result
        (head,) = (c for c in result if [a.name for a in c.atoms] == ["CZ", "NE", "NH1", "NH2"])
        return (*result, replace(head, atoms=(*head.atoms, replace(head.atoms[0], name="CD"))))

    return constraints


def main(source, out):
    panels = json.loads(source.read_bytes())
    cls = type(authority("ARG", "ARG", "A", "1", ""))
    out.mkdir()
    rows = []
    with patch.object(cls, "constraints", extended(cls.constraints)):
        for digest, entry in panels.items():
            case = entry["case"]
            path = Path(case["input"])
            if sha(path.read_bytes()) != digest:
                raise ValueError("mask changed")
            (original,) = (path.parent / "shared-heavy").rglob("candidate.pdb")
            dest = out / case["label"]
            dest.mkdir()
            for f in ("snapshot.pdb", "mask.json"):
                shutil.copyfile(original.with_name(f), dest / f)
            before = inventory((dest / "snapshot.pdb").read_bytes())
            mask = inventory(path.read_bytes())
            if mask.keys() != before.keys() or any(
                xyz(before[k]) != xyz(line) for k, line in mask.items()
            ):
                raise ValueError("snapshot differs from masked observations")
            row = dict(case=case["label"], source_sha=digest, index="0")
            rows.append(row)
            entry["poses"] = {}
            try:
                build(dest)
            except ValueError as exc:
                row.update(index="", refusal=str(exc))
                continue
            data = (dest / "candidate.pdb").read_bytes()
            site = tuple(case["targets"][0]["site"])
            after = inventory(data)
            if after.keys() - before.keys() != {(*site, n) for n in NAMES} or any(
                xyz(after[k]) != xyz(line) for k, line in before.items()
            ):
                raise ValueError("changed observation or mask")
            pose = {n: xyz(after[*site, n]) for n in NAMES}
            entry["poses"]["0"] = pose
            row.update(offset=offset(pose), identical=data == original.read_bytes())
    (out / "grid.json").write_text(json.dumps(panels))
    write(out / "picks.csv", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
