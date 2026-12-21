"""Post-selection diagnostic: is HG compatible with the terminal guanidinium?"""

import json
import math
import sys
from pathlib import Path

import numpy as np

from scripts.pilot_arg_h import place
from scripts.probe_arg_coverage import NAMES, errors
from scripts.probe_grid_strict import RADII, inventory, xyz
from scripts.trial_arg_combined import checked
from scripts.trial_transfer import write


def overlap(p):
    coords = p | place(p, "ARG")
    return max(
        RADII["H"] + RADII[b[0]] - math.dist(coords[a], coords[b])
        for a in ("HG2", "HG3")
        for b in ("NH1", "NH2", "HH11", "HH12", "HH21", "HH22")
    )


def main(source, out):
    rows = []
    for entry in json.loads(source.read_bytes()).values():
        case = entry["case"]
        site = case["targets"][0]["site"]
        native = inventory(checked(case["parent"], case["parent_sha"]))
        mask = inventory(checked(case["input"], case["source_sha"]))
        anchors = {n: xyz(mask[*site, n]) for n in ("CA", "CB")}
        ref = {n: xyz(native[*site, n]) for n in NAMES}
        poses = list(entry["poses"].values())
        rms = errors(np.array([[p[n] for n in NAMES] for p in poses]), np.array(list(ref.values())))
        gaps = np.array([overlap(anchors | p) for p in poses])
        rows.append(
            dict(
                case=case["label"],
                parent_overlap=overlap(anchors | ref),
                poses=len(poses),
                hits=sum(rms <= 1),
                hit_min_overlap=min(gaps[rms <= 1], default=""),
                hits_below_040=sum((rms <= 1) & (gaps < 0.4)),
                hits_below_090=sum((rms <= 1) & (gaps < 0.9)),
            )
        )
    write(out, rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
