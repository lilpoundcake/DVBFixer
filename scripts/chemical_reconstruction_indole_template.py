"""Use a masked seeded template only to rank already accepted TRP poses."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_all20_controls import HEAVY_POLICY
from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import _readback_template, _template, dto, extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load

from dvbfixer.chemical_reconstruction.comparison_metrics import measure_common_heavy
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.template_comparison import SeededHeavyBaseline
from dvbfixer.profile_readiness import pdbfixer_resources_ready

PANELS = {
    "indole-joint-01":"346384170ab69e84b1acb8707ca10cf34f6d83e0ce92a85556a26289d4636967",
    "indole-joint-02":"440075861862c93486eaada8ebbf474182d3fd7624fbdd2369adf9ee84418c26",
}
BASELINE = ROOT/"packing-template-control-01"
BASELINE_PIN = "aaa78d9424b25636a0c8376b5693311440c21f17572b8b6fb5b94f54faf24535"


def run(output):
    if git("status","--porcelain") or not pdbfixer_resources_ready():
        raise ValueError("clean research revision and intact baseline required")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),panels=PANELS,baseline=BASELINE_PIN))
    states,ready = {},{}
    for folder,pin in PANELS.items():
        parent = ROOT/folder
        snapshot = load(parent,pin,"snapshot.json")
        for key,source in load(parent,pin,"decisions.json").items():
            case_key = folder+"/"+key
            if not source.get("selected"):
                states[case_key] = dict(unscored=source.get("excluded",source.get("error","no selection")))
                continue
            state = states[case_key] = {}
            try:
                cached = False
                if "sources" in snapshot:
                    prior,case = key.split("/")
                    info = load(ROOT/prior,snapshot["sources"][prior],"snapshot.json")
                    cached = prior=="trp-packing-prospective-01"
                    site = info["sites"][case] if cached else info["ledger"][case]["site"]
                else:
                    case = key
                    site = snapshot["ledger"][case]["site"]
                cell = prepare_cell(site,dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
                if cached:
                    directory = BASELINE/case
                    saved = load(BASELINE,BASELINE_PIN,"decisions.json")[case]
                    for n,digest in saved["members"].items():
                        pinned(directory/n,digest)
                    baseline = {k:v for k,v in saved.items() if k!="members"}
                else:
                    directory = output/case_key.replace("/","_")
                    directory.mkdir()
                    baseline = _template(cell,directory)
                _readback_template(cell,directory,baseline)
                state.update(baseline=baseline,template_members={f.name:sha(f.read_bytes()) for f in directory.iterdir()})
                rows,shortlist = {},["primary/chi1-+0.json"]
                for role in source["seeds"]:
                    local = source[role]
                    path = parent/(key.replace("/","_")+"-"+role)
                    for n in local["eligible"]:
                        rows[role+"/"+n] = load(path,local["pool_sha256"],n)
                for role in source["seeds"]:
                    label = role+"/"+source[role]["selected"]
                    if all(rows[n]["rounded"]!=rows[label]["rounded"] for n in shortlist):
                        shortlist.append(label)
                original = shortlist[0]
                ranked = rank_accepted(cell.request,rows.items())
                frozen = ranked["ranked"]
                if frozen!=source["selected"]:
                    raise ValueError("joint selection drift")
                choices = state["choices"] = dict(original=original,joint=frozen)
                result = None
                if baseline["status"]=="coordinates-proposed":
                    result = dto(directory/"result.json",SeededHeavyBaseline)
                    distances = {n:measure_heavy_holdout(cell.request,observations(row["raw"]),result.raw)[1]
                                 for n,row in rows.items()}
                    def distance_key(n):
                        return distances[n],ranked["candidates"][n]["total"],rows[n]["objective"],rows[n]["movement"],n
                    choices.update(template_pool=min(rows,key=distance_key),template_shortlist=min(shortlist,key=distance_key))
                    state["distances"] = distances
                ready[case_key] = cell,rows,result
            except Exception:
                state["error"] = traceback.format_exc()
    evidence.write("decisions.json",states)
    scores = {}
    for key,(cell,rows,result) in ready.items():
        ref = extract_reference(cell)
        values = {arm:measure_heavy_holdout(cell.request,observations(rows[n]["rounded"]),ref)[1]
                  for arm,n in states[key]["choices"].items()}
        if result is not None:
            for phase in ("raw","rounded"):
                measured = measure_common_heavy(cell.request,HEAVY_POLICY,getattr(result,phase),ref)
                values["baseline_"+phase] = dict(rmsd=measured.rmsd_angstrom,geometry=measured.geometry.passed,
                                                severe_overlaps=len(measured.severe_overlap_pairs))
        scores[key] = values
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
