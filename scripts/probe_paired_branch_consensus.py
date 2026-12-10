"""Private paired VAL/THR replay using same-rotamer observations in the masked chain."""
import argparse
import json
from collections import defaultdict
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from scripts.compare_branched_completion import measure, score, sha

from dvbfixer.domain.structure_identity import ComponentInstanceRef
from dvbfixer.pdb_component_reconstruction import _component_ref, _parse_atom_lines
from dvbfixer.protein_completion.branched_source import plan_branched_source
from dvbfixer.protein_completion.service import complete_sidechain


def frame(points):
    """Orthonormal CB-centred frame: CA bond and projected backbone N."""
    origin = points["CB"]
    x = points["CA"] - origin
    x = x / np.linalg.norm(x)
    z = np.cross(x, points["N"] - origin)
    z = z / np.linalg.norm(z)
    return np.array([x, np.cross(z, x), z])


def donor_proposal(source, request, additions):
    groups = defaultdict(dict)
    for atom in _parse_atom_lines(source.decode().splitlines(True)):
        if atom.residue_name == request.residue_name:
            groups[_component_ref(atom)][atom.name] = np.array(atom.position)
    target = groups.pop(request.residue)
    target.update({a.atom.name: np.array(a.xyz) for a in additions})
    basis = frame(target)
    distal = [a.atom.name for a in additions if a.atom.name != "CB"]
    baseline = np.array([target[n] for n in distal])
    samples = [baseline]  # one prior observation; never change rotamer or CB
    for donor in groups.values():
        if not {"N", "CA", "CB", *distal} <= donor.keys():
            continue
        local = np.array([donor[n] - donor["CB"] for n in distal]) @ frame(donor).T
        mapped = target["CB"] + local @ basis
        if np.max(np.linalg.norm(mapped - baseline, axis=1)) < 1.0:
            samples.append(mapped)
    coords = dict(zip(distal, np.mean(samples, axis=0), strict=True))
    spread = None
    if len(samples) > 1:
        donors = np.asarray(samples[1:])
        spread = float(np.sqrt(np.mean(np.sum((donors - donors.mean(axis=0))**2, axis=2), axis=0)).max())
    return tuple(replace(a, xyz=tuple(coords[a.atom.name])) if a.atom.name in coords else a
                 for a in additions), len(samples) - 1, spread


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False)
    for series, run, prefix, originals in (
        ("initial", "template-comparison-01", "paired-", "branched-source-01"),
        ("replication", "unfiltered-comparison-01", "", "unfiltered-plan-01"),
    ):
        for folder in sorted((args.archive / run).glob(prefix + "*")):
            if not folder.name.endswith(("CG1-CG2", "OG1-CG2")) or not (folder / "comparison.json").exists():
                continue
            source = (folder / "input.pdb").read_bytes()
            control_record = json.loads((folder / "comparison.json").read_bytes())
            if control_record.get("status") == "shared_admission_refused":
                dest = args.out / folder.name
                dest.mkdir()
                (dest / "refusal.json").write_text(json.dumps(control_record, indent=2))
                continue
            saved = json.loads((folder / "source-plan.json").read_bytes())["request"]
            target = ComponentInstanceRef(**saved["residue"])
            request = plan_branched_source(source, target).request
            baseline = complete_sidechain(request).selected.additions
            original_audit, original_pdb = measure(source, request, baseline, anchored=False)
            assert original_audit.accepted and original_pdb == (folder / "own-proposal.pdb").read_bytes()
            candidate, donors, _ = donor_proposal(source, request, baseline)
            audit, pdb = measure(source, request, candidate, anchored=False)
            dest = args.out / folder.name
            dest.mkdir()
            (dest / "proposal.pdb").write_bytes(pdb)
            # Only now open the held-out structure and comparator scores.
            fixture = folder.name.removeprefix(prefix).split("-")[0]
            name = f"original-{fixture}" if prefix else f"{fixture}-original"
            atoms = _parse_atom_lines((args.archive / originals / (name + ".pdb")).read_text().splitlines(True))
            truth = {a.name: a.position for a in atoms if _component_ref(a) == target}
            control = control_record["template"]
            row = dict(series=series, input_sha256=sha(source), donors=donors, audit=asdict(audit),
                       baseline=score(baseline, truth), proposal=score(candidate, truth),
                       pdbfixer=control["scores"], pdbfixer_pass=control["common_audit"]["accepted"])
            (dest / "result.json").write_text(json.dumps(row, indent=2))


if __name__ == "__main__":
    main()
