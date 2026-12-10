"""Private shared-prepare trial for a baseline rejected solely on context separation."""
import json
import sys
from dataclasses import replace
from functools import partial
from pathlib import Path
from unittest.mock import patch

from dvbfixer.chemical_reconstruction.candidate_audit import measure_additions
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.pdb_component_reconstruction import _component_ref
from dvbfixer.prepare import heavy_reconstruction, pipeline
from dvbfixer.prepare.reconstruction import run_checkout
from scripts import chemical_reconstruction_shared_heavy as worker
from scripts import chemical_reconstruction_sidechain_only as sidechain
from scripts.chemical_reconstruction_backbone_file import insert_atoms, repair_sidechain
from scripts.chemical_reconstruction_geometry_comparison import audit
from scripts.probe_long_rotamer_availability import rotated_points
from scripts.probe_matched_coverage import LONG


def separation_only(base):
    return (base.status == "rejected" and base.raw is not None and base.rounded is not None
            and all(a is not None and a.findings == ("generated-context-minimum-separation",)
                    for a in (base.raw_audit, base.rounded_audit)))


def repair(source, directory, preparation, identity, residue, state, mask, evidence, *, frozen=None):
    captured = []
    search = sidechain.search_conformers

    def observe(request, plan, *args, **kwargs):
        result = search(request, plan, *args, **kwargs)
        if not result.attempts and separation_only(result.baseline):
            captured.append((request, plan, result.baseline.rounded))
        return result

    with patch.object(sidechain, "search_conformers", observe):
        try:
            original = repair_sidechain(source, directory, preparation, identity, residue, state, mask, evidence)
        except ValueError as exc:
            if (len(captured) != 1 or "joint geometry refused:" not in str(exc) or residue not in LONG
                    or state != residue or set(mask) != set(LONG[residue][-1].split())):
                raise
            evidence["original_refusal"] = str(exc)
        else:
            if frozen is not None:
                raise ValueError("frozen-pose run requires a reproduced pregrid refusal")
            return original
    request, plan, start = captured[0]
    lines, atoms = _parse_source(source)
    group = [a for a in atoms if _component_ref(a) == identity]
    site = identity.chain_id, identity.sequence_number, identity.insertion_code
    path = directory / f"pregrid-{group[0].serial}.pdb"
    path.write_bytes(insert_atoms(lines, atoms, group, {o.identity.name: o.position for o in start.additions}))
    target = dict(site=site, res=residue, names=mask)
    best_key = None
    selected = None
    trials = []
    for angles, raw in rotated_points(path, target, expand=True):
        if frozen is not None and list(angles) != frozen["angles"]:
            continue
        rounded = {n: tuple(round(x, 3) for x in p) for n, p in raw.items()}
        if frozen is not None and ({n: list(p) for n, p in rounded.items()} != frozen["points"]
                                   or list(site) != frozen["site"]):
            raise ValueError("trial does not reproduce the frozen heavy coordinates")
        trial = dict(angles=angles, issues=[])
        trials.append(trial)
        accepted = []
        for points in (raw, rounded):
            issues = audit(str(path), residue, state, site, points)
            if issues:
                trial["issues"] = issues
                break
            additions = tuple(replace(o, position=points[o.identity.name]) for o in start.additions)
            check = measure_additions(request, plan, additions)
            if not check.passed:
                trial["issues"] = check.findings
                break
            accepted.append(additions)
        else:
            rank = sum(angle**2 for angle in angles)
            if best_key is None or rank < best_key:
                best_key, selected = rank, tuple(accepted)
                evidence["angles"] = angles
    path.with_suffix(".json").write_text(json.dumps(trials))
    if selected is None:
        raise ValueError(f"{site}: no pregrid trial passed both full audits")
    evidence["method"] = "private-separation-only-grid"
    return selected


def launch(runner, *args, pose=None):
    if runner != "chemical_reconstruction_shared_heavy" or len(args) != 1:
        raise ValueError("unexpected worker in protein-only experiment")
    return run_checkout("probe_pregrid_rescue", "worker", args[0], *([pose] if pose else []))


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit("usage: probe_pregrid_rescue INPUT OUTPUT [FROZEN_POSE.json] or worker WORK [FROZEN_POSE.json]")
    if sys.argv[1] == "worker":
        work = Path(sys.argv[2])
        frozen = json.loads(Path(sys.argv[3]).read_bytes()) if len(sys.argv) == 4 else None
        try:
            with patch.object(worker, "repair_sidechain", partial(repair, frozen=frozen)):
                result = dict(status="accepted", sites=worker.build(work))
        except ValueError as exc:
            result = dict(status="refused", reason=str(exc))
        (work / "decision.json").write_text(json.dumps(result, indent=2))
        sys.exit(int(result["status"] != "accepted"))
    source, output = sys.argv[1:3]
    pose = Path(sys.argv[3]).resolve() if len(sys.argv) == 4 else None
    with patch.object(heavy_reconstruction, "run_checkout", partial(launch, pose=pose)):
        pipeline.main([source, "-o", output, "--heavy-backend", "chemical-reconstruction",
                       "--atom-naming", "standard", "--keep-water"])
