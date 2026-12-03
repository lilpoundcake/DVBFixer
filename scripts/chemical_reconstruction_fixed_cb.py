"""Private paired aromatic reconstruction with deposited CB retained."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_packing_template_control import COHORTS
from scripts.chemical_reconstruction_tyr_transfer import start_pool

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import (
    PlacementSource, read_source_intrinsic, run_source_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.template_comparison import masked_probe_source


def run(output):
    if git("status","--porcelain"):
        raise ValueError("fixed-CB comparison requires frozen revision")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"), cohorts=COHORTS, masks={
        r:mask.removeprefix("CB-").split("-") for r,mask in MASKS.items()}))
    decisions, ready = {}, {}
    for cohort,pin in COHORTS.items():
        old = ROOT/cohort
        members = json.loads(pinned(old/"complete.json",pin))["members"]
        sites = json.loads(pinned(old/"snapshot.json",members["snapshot.json"]))["sites"]
        previous = json.loads(pinned(old/"decisions.json",members["decisions.json"]))
        for case,site in sites.items():
            state = decisions[case] = {}
            try:
                residue, = site["targets"]
                mask = MASKS[residue].removeprefix("CB-").split("-")
                cell = prepare_cell(site, dict(parent=residue,state=residue), mask, None)
                request = cell.request
                cb, = (o for o in request.observations if o.identity.component in request.targets and o.identity.name == "CB")
                masked, _ = masked_probe_source(cell.prepared,request)
                state.update(cb=cb, request=request.digest, masked_sha256=sha(masked))
                problem = compile_cycle_problem(request,cell.anchors)
                topology = compile_cycle_topology_plan(problem)
                source = PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),
                                         topology,compile_s1_admission(problem,topology))
                parent, path = output/(case+"-intrinsic"), output/(case+"-starts")
                run_source_intrinsic(source,parent)
                angles = (0,30,-30,60,-60,90) if residue == "TRP" else (0,)
                decision, manifest = start_pool(source,read_source_intrinsic(source,parent),"geometric",case,path,residue,angles)
                selected = decision["ranking"]["ranked"]
                state.update(selected=selected, eligible=len(decision["ranking"]["candidates"]),
                             pool_sha256=sha((path/"complete.json").read_bytes()))
                if selected:
                    row = json.loads(pinned(path/selected,manifest["members"][selected]))
                    added = {}
                    for phase in ("raw","rounded"):
                        values = observations(row[phase])
                        if ({o.identity for o in values} != request.ownership.generated or
                                len(values) != len(mask) or cb.identity in {o.identity for o in values} or
                                row["audits"][phase]["global_l_status"] != "passed" or row["findings"]):
                            raise ValueError("fixed CB mask or return audit")
                        added[phase] = values
                    prior = previous[case]
                    old_pool = old/(case+"-starts")
                    old_members = json.loads(pinned(old_pool/"complete.json",prior["pool_sha256"]))["members"]
                    name = prior["choices"]["frozen"]
                    whole = observations(json.loads(pinned(old_pool/name,old_members[name]))["rounded"])
                    added["whole_on_same_atoms"] = tuple(o for o in whole if o.identity != cb.identity)
                    ready[case] = cell, added
            except Exception:
                state["error"] = traceback.format_exc()
    evidence.write("decisions.json", decisions)
    scores = {}
    for case,(cell,added) in ready.items():
        reference = extract_reference(cell)
        scores[case] = {arm:measure_heavy_holdout(cell.request,values,reference)[1] for arm,values in added.items()}
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
