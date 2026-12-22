"""Private ten-start CCD search: one seed, local PDB template, lazy self images."""

import math
from itertools import islice
from types import FunctionType, SimpleNamespace

import numpy as np

from scripts import ccd_fast as fast
from scripts import ccd_rank as rank
from scripts import contact_rank
from scripts import probe_grid_strict as strict
from scripts.contact_fast import weights


class Template:
    """Verify all bytes outside the six generated XYZ fields against one seed."""

    def __init__(self, data, site):
        self.seed = data
        self.base = strict.inventory(data)
        self.fields = []
        cursor = 0
        for n in fast.light.NAMES:
            k = (*site, n)
            line = self.base[k]
            i = data.index(line, cursor)
            if i and data[i - 1 : i] != b"\n":
                raise ValueError("record boundary")
            self.fields.append((k, i, len(line)))
            cursor = i + len(line)

    def render(self, pose):
        if list(pose) != fast.light.NAMES:
            raise ValueError("atom order")
        result = bytearray(self.seed)
        for k, i, _ in self.fields:
            coords = pose[k[-1]]
            if len(coords) != 3 or not all(map(math.isfinite, coords)):
                raise ValueError("invalid XYZ")
            field = "".join(f"{x:8.3f}" for x in coords).encode("ascii")
            if len(field) != 24:
                raise ValueError("invalid XYZ")
            result[i + 30 : i + 54] = field
        return bytes(result)

    def moving(self, data):
        result = {}
        cursor = 0
        for k, i, size in self.fields:
            if data[cursor : i + 30] != self.seed[cursor : i + 30]:
                raise ValueError("fixed bytes changed")
            result[k] = data[i : i + size]
            cursor = i + 54
        if data[cursor:] != self.seed[cursor:]:
            raise ValueError("fixed bytes changed")
        return result


def first_ten(clear):
    # Keep the historical admission rule even though we only refine ten.
    ids = list(islice(clear, 15))
    if len(ids) != 15:
        raise ValueError("insufficient clear starts")
    return ids[:10]


def search(source, site):
    template = None
    radial = {}
    env = rank.atoms(source)
    values = weights()

    def insert(lines, atoms, group, pose):
        nonlocal template
        if template is None:
            data = fast.insert_atoms(lines, atoms, group, pose)
            template = Template(data, site)
            return data
        return template.render(pose)

    def screen(grid):
        ordered = sorted(grid)
        if len(ordered) != 81 or not all(math.isfinite(r[0]) for r in ordered):
            raise ValueError("invalid grid")
        points = np.array([list(r[3].values()) for r in ordered])
        ids = first_ten(rank.clear_indices(source, points, template.base, site))
        scores = (rank.features(points[ids], env, site) * values).sum(axis=(1, 2, 3))
        for i, v in zip(ids, scores, strict=True):
            radial[str(ordered[i][1])] = float(v)
        return [ordered[i] for i in ids]

    # Capture the complete ten before the historical helper slices to five.
    def grid(*args):
        chosen = []

        def capture(raw):
            chosen.extend(screen(raw))
            return chosen

        fast._bind(fast._grid, sorted=capture)(*args)
        return chosen

    def moving(data):
        return template.moving(data)

    # Preserve the frozen image enumeration, including moving-molecule copies.
    # Resolve repeated observed XYZ columns once per invocation only.
    fixed = {
        line: strict.xyz(line)
        for line in strict.records(source)
        if line[76:78].strip() not in (b"H", b"D")
    }

    def point(line):
        return fixed[line] if line in fixed else strict.xyz(line)

    images = fast._bind(strict.crystal_images, xyz=point)
    gap = fast._bind(strict.image_gap, inventory=moving, crystal_images=images)
    panel = SimpleNamespace(
        inventory=moving, image_gap=gap, sha=strict.sha, xyz=strict.xyz, offset=fast.panel.offset
    )
    # insert_atoms is looked up only in the nested stage function.
    run = FunctionType(
        fast.search.__code__,
        fast.search.__globals__ | dict(_grid=grid, panel=panel, insert_atoms=insert),
    )
    fits, _, _ = run(source, site)
    evaluate = fast._bind(
        contact_rank.evaluate,
        old=SimpleNamespace(light=fast.light, features=rank.features, atoms=lambda _: env),
    )
    for j in (0, 5):
        part = {a["index"]: a for a in fits[j : j + 5]}
        for i, a in part.items():
            a["radial"] = radial[i]
        if all(a["issues"] for a in part.values()):
            continue
        trace = dict(lists={"final": list(part)}, attempts=part)
        for r in evaluate(trace, source, site, values):
            part[r["index"]]["score"] = r["refined_bonus"]
    best = max((a for a in fits if not a["issues"]), key=lambda a: a["score"], default=None)
    output = template.render(best["candidate"]) if best else None
    if best and strict.sha(output) != best["output_sha"]:
        raise ValueError("winner mismatch")
    return fits, best, output
