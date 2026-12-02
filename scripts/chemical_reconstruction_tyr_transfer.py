"""Sealed paired TYR transfer: independently select initial and final pools."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import AKI, rank_accepted, rank_pool
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_tyr_geometric_solve import run_cell
from scripts.chemical_reconstruction_tyr_seed_control import geometric_start

from dvbfixer.chemical_reconstruction.cycle_audit import round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic import intrinsic_environment
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import (
    PlacementSource,
    read_source_intrinsic,
    run_source_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_source_placement import run_source_placement
from dvbfixer.chemical_reconstruction.cycle_source_placement_readback import read_source_placement
from dvbfixer.chemical_reconstruction.cycle_source_pose import SourcePose
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from dvbfixer.chemical_reconstruction.cycle_source_vectors import SourceVectors, placement_objective
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

SITES = {"1AKI": AKI}
for pdb, path, number, digest in (
    ("1UBQ", "1UBQ", "59", "d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161"),
    ("1PGB", "ncac_followup/1PGB", "3", "1f7a38180b264722853820aa636f9ff66b458f914061f5a12c1687fd951c2f6d"),
    ("1BTA", "scoring_followup/1BTA", "29", "d6cf4b679fa9d9dc738d0e1ba588d58bc5d0f1758c7b186b27a5d858926673c9"),
):
    SITES[pdb] = dict(path=f"tests/fixtures/protein_context/{path}.pdb", chain="A", sha256=digest, targets={"TYR":number})


def choose(directory, manifest, decision):
    name = decision["ranked"]
    selected = None if name is None else json.loads(pinned(directory/name, manifest["members"][name]))["rounded"]
    return dict(ranking=decision, rounded=selected)


def start_pool(source, branches, arm, case, directory, residue="TYR", ring_angles=(0,)):
    run = OwnedRun(directory)
    rows = []
    for i, record in enumerate(branches):
        for j, angle in ((j, angle) for j in range(8) for angle in ring_angles):
            suffix = f"-ring{angle:+d}" if angle else ""
            name = f"{case}-{i}-{j}-{arm}{suffix}.json"
            branch = record.solver
            if not (branch.success and branch.raw_audit.passed and branch.rounded_audit.passed):
                run.write(name, dict(status="intrinsic-not-qualified", reason=branch.reason))
                continue
            pose = SourcePose(source.problem.source, source.admission, record.solver, j)
            x = geometric_start(source.admission.context, pose, j, residue, angle) if arm == "geometric" else pose.start
            raw = pose.additions(x)
            rounded = round_cycle_additions(raw)
            audits, findings = audit_source_return(source, record.solver, j, x, raw, rounded)
            residual, _, _ = pose.vectors(SourceVectors(pose.context), x)
            run.write(name, dict(x=x.tolist(), raw=raw, rounded=rounded, audits=audits, findings=findings,
                                 status="rejected" if findings else "accepted",
                                 objective=placement_objective(residual), movement=0.))
            rows.append((name, json.loads(pinned(directory/name, run.members[name]))))
    manifest = dict(members=dict(run.members))
    run.write("complete.json", manifest)
    return choose(directory, manifest, rank_accepted(source.problem.source, rows)), manifest


def experiment(output, sites=SITES):
    environment, unavailable = intrinsic_environment()
    if unavailable or git("status","--porcelain"):
        raise ValueError("unavailable runtime or dirty tree")
    run = OwnedRun(output)
    run.write("snapshot.json", dict(commit=git("rev-parse","HEAD"), sites=sites, environment=environment))
    decisions, cells = {}, {}
    for case, site in sites.items():
        residue = site.get("residue","TYR")
        previous_pin = site.get("previous_pin")
        if case == "1AKI":
            previous_pin = "039b8a2003c94f710a89790ca13b6f5975dc2ec476d9e93088dde5c828d05dad"
        pools = decisions[case] = {}
        try:
            cell = prepare_cell(site, dict(parent=residue,state=residue), MASKS[residue].split("-"), None)
            cells[case] = cell
            problem = compile_cycle_problem(cell.request, cell.anchors)
            topology = compile_cycle_topology_plan(problem)
            source = PlacementSource(problem, cell.prepared, bind_cycle_source(problem, cell.prepared),
                                     topology, compile_s1_admission(problem, topology))
            if previous_pin:
                previous = ROOT/"aromatic-ranking-lysozyme-01"
                parent = previous/(residue+"-intrinsic")
                old = previous/(residue+"-placement")
                manifest = json.loads(pinned(old/"manifest.json", previous_pin))
                pinned(parent/"manifest.json", manifest["parent_sha256"])
            else:
                parent, old = output/(case+"-intrinsic"), output/(case+"-old-final")
                run_source_intrinsic(source, parent)
            branches = read_source_intrinsic(source, parent)
        except Exception:
            pools["admission_or_intrinsic_error"] = traceback.format_exc()
            continue
        for arm in ("old", "geometric"):
            seeds = output/(case+"-"+arm+"-start")
            try:
                pools[arm+"-start"], manifest = start_pool(source, branches, arm, case, seeds, residue)
            except Exception:
                pools[arm+"-start"] = dict(error=traceback.format_exc())
                if arm == "geometric":
                    continue
            try:
                if arm == "old":
                    directory = old
                    if previous_pin:
                        read_source_placement(source, parent, old)
                    else:
                        run_source_placement(source, parent, old)
                else:
                    directory = output/(case+"-geometric-final")
                    run_cell(case, source, parent, directory, manifest["members"], environment, seed_dir=seeds,
                             seed_pin=sha((seeds/"complete.json").read_bytes()), residue=residue)
                final = json.loads((directory/"manifest.json").read_bytes())
                pools[arm+"-final"] = choose(directory, final, rank_pool(cell.request, directory, final))
            except Exception:
                pools[arm+"-final"] = dict(error=traceback.format_exc())
        print(case, {name: p.get("ranking",{}).get("ranked",p.get("error")) for name,p in pools.items()}, flush=True)
    run.write("decisions.json", decisions)
    results = {}
    for case, pools in decisions.items():
        selected = {name:p["rounded"] for name,p in pools.items() if isinstance(p,dict) and p.get("rounded")}
        results[case] = {}
        if selected:
            cell = cells[case]
            ref = extract_reference(cell)
            results[case] = {name:measure_heavy_holdout(cell.request, observations(value), ref)[1]
                             for name,value in selected.items()}
    run.write("results.json", results)
    run.write("complete.json", dict(members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    experiment(parser.parse_args().output)
