"""Replay a retained shared-heavy refusal and audit its primary grid in full context."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.pdb_component_reconstruction import _component_ref
from scripts import chemical_reconstruction_sidechain_only as sidechain
from scripts.chemical_reconstruction_backbone_file import insert_atoms, repair_sidechain
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.chemical_reconstruction_geometry_rescue import rescue
from scripts.probe_long_rotamer_availability import enumerate_poses
from scripts.probe_public_branch_panel import sha


def replay(work, out):
    out.mkdir()
    row, = json.loads((work / "mask.json").read_bytes())
    source = (work / "snapshot.pdb").read_bytes()
    lines, atoms = _parse_source(source)
    site = tuple(row["site"])
    group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
    name, state, mask = row["residue"], row["state"], row["atoms"]
    path = out / "audit-topology.pdb"
    path.write_bytes(insert_atoms(lines, atoms, group, dict.fromkeys(mask, group[0].position)))
    fixed = {k: v for k, v in topology(str(path))[0].items() if k[:3] != site or k[-1] not in mask}
    grid = []
    search = sidechain.search_conformers

    def trace(*args, **kwargs):
        result = search(*args, **kwargs)
        base = result.baseline
        evidence["primary_baseline"] = dict(status=base.status, reason=base.reason,
            raw_findings=base.raw_audit.findings if base.raw_audit else None,
            rounded_findings=base.rounded_audit.findings if base.rounded_audit else None)
        if not result.attempts and base.rounded is not None:
            trial_path = out / "refused-start.pdb"
            coords = {o.identity.name: o.position for o in base.rounded.additions}
            trial_path.write_bytes(insert_atoms(lines, atoms, group, coords))
            target = dict(site=site, res=name, names=mask)
            passes = [ok for _, ok in enumerate_poses(trial_path, target, expand=True)]
            evidence["private_heavy_only_grid"] = dict(attempted=len(passes), passed=sum(passes))
        for attempt in result.attempts:
            trial = dict(index=attempt.index, selected=attempt.index == result.selected_index,
                         selectable=attempt.selectable, reason=attempt.reason, offsets=attempt.offsets)
            for stage in ("raw", "rounded"):
                candidate = getattr(attempt, stage)
                if candidate is None:
                    continue
                points = {o.identity.name: o.position for o in candidate.additions}
                if points.keys() != set(mask):
                    raise ValueError("primary attempt differs from frozen mask")
                trial[stage] = audit(str(path), name, state, site, points, fixed_context=fixed)
            if attempt.selectable:
                start = {o.identity.name: o.position for o in attempt.rounded.additions}
                diagnostic = rescue(str(path), name, state, site, [("primary", start)], fixed)
                trial["rescue_attempts"] = diagnostic["attempts"]
                trial["could_pass"] = diagnostic["positions"] is not None
            grid.append(trial)
        return result

    evidence = {}
    with patch.object(sidechain, "search_conformers", trace):
        try:
            repair_sidechain(source, out, prepare_source(source), _component_ref(group[0]),
                             name, state, mask, evidence)
        except ValueError as exc:
            reason = str(exc)
        else:
            raise ValueError("original refusal did not reproduce")
    if reason != json.loads((work / "decision.json").read_bytes())["reason"]:
        raise ValueError("failure changed on replay")
    report = dict(snapshot_sha=sha(source), mask=row, replay_refusal=reason,
                  production_stages=evidence, primary_grid=grid)
    (out / "replay.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    replay(args.work, args.out)
