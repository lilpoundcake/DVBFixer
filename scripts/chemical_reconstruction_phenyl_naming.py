"""Private post-selection phenyl naming experiment, scored against unmodified names."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_union import secondary_phe_reference
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_fixed_edge import build
from scripts.chemical_reconstruction_fixed_cg import build_pool
from scripts.chemical_reconstruction_tyr_transfer import start_pool

from dvbfixer.chemical_reconstruction.cycle_audit import measure_cycle_geometry, round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, read_source_intrinsic, run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees

PIN = "6e928b933b0db1a4bc796b217f5849d2e609951e54b6e0e430bcde5d1a5b5c6e"


def naming_choice(original, exchanged):
    if -90 <= original < 90:
        return "keep"
    if -90 <= exchanged < 90:
        return "exchange"
    return "neither-in-range"


def experiment(output, mask_type="distal"):
    if git("status","--porcelain"):
        raise ValueError("naming experiment requires frozen code")
    ledger = json.loads(pinned(ROOT/"phenyl-naming-sources-01/preflight.json",PIN))
    run = OwnedRun(output)
    run.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),ledger=ledger,ledger_sha256=PIN,mask_type=mask_type))
    decisions, ready = {}, {}
    for case,entry in ledger.items():
        if not entry.get("admitted"):
            decisions[case] = dict(excluded=entry["error"])
            continue
        state = decisions[case] = {}
        try:
            site = entry["site"]
            residue, = site["targets"]
            if residue not in {"PHE","TYR"}:
                raise ValueError("not a phenyl target")
            mask = MASKS[residue].split("-")
            parent = prepare_cell(site,dict(parent=residue,state=residue),mask if mask_type=="whole" else mask[1:],None)
            problem = compile_cycle_problem(parent.request,parent.anchors)
            topology = compile_cycle_topology_plan(problem)
            source = PlacementSource(problem,parent.prepared,bind_cycle_source(problem,parent.prepared),
                                     topology,compile_s1_admission(problem,topology))
            directory = output/(case+"-intrinsic")
            run_source_intrinsic(source,directory)
            state["intrinsic_sha256"] = sha((directory/"manifest.json").read_bytes())
            path = output/case
            if mask_type=="distal":
                cell,pool = build(case,site,None,parent.request.digest,path,intrinsic_root=output,
                                  axial_scale=True,second="CZ",plane_offsets=(0,30,60,90,120,150))
            elif mask_type=="fixed-cg":
                cell,pool = build_pool(case,site,dict(request=parent.request.digest),path,intrinsic_root=output)
            else:
                cell = parent
                decision,_ = start_pool(source,read_source_intrinsic(source,directory),"geometric",case,path,residue)
                ranking = decision["ranking"]
                pool = dict(selected=ranking["ranked"],eligible=len(ranking["candidates"]),
                            pool_sha256=sha((path/"complete.json").read_bytes()))
            state.update(pool)
            if not pool["selected"]:
                continue
            members = json.loads(pinned(path/"complete.json",pool["pool_sha256"]))["members"]
            n = pool["selected"]
            row = json.loads(pinned(path/n,members[n]))
            raw,rounded = observations(row["raw"]),observations(row["rounded"])
            target, = cell.request.targets
            fixed = {o.identity.name:o.position for o in cell.request.observations if o.identity.component==target}
            names = {"CD1","CD2","CE1","CE2"}
            if (names & fixed.keys() or not names <= {a.identity.name for a in raw}
                    or {a.identity for a in raw} != cell.request.ownership.generated):
                raise ValueError("exchange would touch observations or incomplete mask")
            points = fixed | {a.identity.name:a.position for a in raw}
            angles = [torsion_degrees(tuple(points[k] for k in ("CA","CB","CG",tip))) for tip in ("CD1","CD2")]
            choice = naming_choice(*angles)
            rounded_points = fixed | {a.identity.name:a.position for a in rounded}
            rounded_angles = [torsion_degrees(tuple(rounded_points[k] for k in ("CA","CB","CG",tip)))
                              for tip in ("CD1","CD2")]
            named = secondary_phe_reference(raw) if choice=="exchange" else raw
            named_rounded = round_cycle_additions(named)
            problem = compile_cycle_problem(cell.request,cell.anchors)
            metadata = bind_cycle_source(problem,cell.prepared)
            audits = {phase:measure_cycle_geometry(problem,cell.prepared,metadata,atoms,phase=phase)
                      for phase,atoms in (("raw",named),("rounded",named_rounded))}
            passed = all(a.passed for a in audits.values())
            state.update(choice=choice,chi2=angles,named_geometry_passed=passed,
                         rounded_choice=naming_choice(*rounded_angles),rounded_chi2=rounded_angles)
            run.write(case+"-naming.json",dict(raw=named,rounded=named_rounded,audits=audits))
            ready[case] = cell,rounded,named_rounded if passed else None
        except Exception:
            state["error"] = traceback.format_exc()
    run.write("decisions.json",decisions)
    scores = {}
    for case,(cell,original,named) in ready.items():
        reference = extract_reference(cell)
        scores[case] = {"original":measure_heavy_holdout(cell.request,original,reference)[1]}
        if named is not None:
            scores[case]["convention"] = measure_heavy_holdout(cell.request,named,reference)[1]
    run.write("scores.json",scores)
    run.write("complete.json",dict(members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--mask-type",choices=("distal","fixed-cg","whole"),default="distal")
    experiment(**vars(parser.parse_args()))
