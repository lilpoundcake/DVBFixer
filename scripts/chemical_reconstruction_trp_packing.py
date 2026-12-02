"""Private paired contact-packing experiment on accepted TRP ring starts."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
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
from dvbfixer.chemical_reconstruction.steric_ranking import compile_steric_context

LEDGER = ROOT / "trp-packing-sources-01/preflight.json"
LEDGER_PIN = "abfded017cb60026361ff91f417414cd9d329028a2dc75b054752d84d7a0a4b4"
HISTORICAL = ROOT / "trp-screened-01"
HISTORICAL_PIN = "591fd5273c6f0ba4dc5a3f5571e8ad04a3eae586489cbf0553e447cd8eef24cc"


def contact_terms(ratios):
    """Dimensionless equal-depth 12-6 well and its repulsive-only control."""
    if not np.all(np.isfinite(ratios)) or np.any(ratios <= 0):
        raise ValueError("invalid contact distance ratio")
    sixth = ratios**6
    well = sixth * (sixth - 2)
    return float(np.sum(well)), float(np.sum((sixth[sixth > 1] - 1)**2))


def packing(request, rows):
    pairs = [p for p in compile_steric_context(request).pairs if p[0].component != p[1].component]
    if not pairs:
        raise ValueError("no external contact pairs")
    atoms = sorted({atom for a,b,_ in pairs for atom in (a,b)})
    indices = {a:i for i,a in enumerate(atoms)}
    left = [indices[a] for a,_,_ in pairs]
    right = [indices[b] for _,b,_ in pairs]
    radii = np.array([r for _,_,r in pairs])
    fixed = {o.identity:o.angstrom for o in request.observations}
    scores = {}
    for name,row in rows.items():
        if row["status"] != "accepted":
            continue
        points = fixed | {o.identity:o.position for o in observations(row["raw"])}
        xyz = np.array([points[a] for a in atoms])
        distance = np.linalg.norm(xyz[left]-xyz[right], axis=1)
        if np.any(distance == 0):
            raise ValueError("coincident external atoms in accepted pose")
        well, repulsion = contact_terms(radii/distance)
        scores[name] = dict(well=well, repulsion=repulsion)
    return scores


def run(output, historical=False):
    if git("status","--porcelain"):
        raise ValueError("packing experiment requires clean revision")
    if historical:
        members = json.loads(pinned(HISTORICAL/"complete.json", HISTORICAL_PIN))["members"]
        sites = json.loads(pinned(HISTORICAL/"snapshot.json",members["snapshot.json"]))["sites"]
        prior = json.loads(pinned(HISTORICAL/"decisions.json",members["decisions.json"]))
    else:
        ledger = json.loads(pinned(LEDGER, LEDGER_PIN))
        sites = {k:v["site"] for k,v in ledger.items() if v.get("admitted")}
    evidence = OwnedRun(output)
    evidence.write("snapshot.json", dict(sites=sites, historical=historical, commit=git("rev-parse","HEAD")))
    decisions, ready = {}, {}
    for case,site in sites.items():
        try:
            cell = prepare_cell(site, dict(parent="TRP",state="TRP"), MASKS["TRP"].split("-"), None)
            path = (HISTORICAL if historical else output)/(case+"-starts")
            if not historical:
                problem = compile_cycle_problem(cell.request,cell.anchors)
                topology = compile_cycle_topology_plan(problem)
                source = PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),
                                         topology,compile_s1_admission(problem,topology))
                parent = output/(case+"-intrinsic")
                run_source_intrinsic(source,parent)
                start_pool(source,read_source_intrinsic(source,parent),"geometric",case,path,"TRP",
                           (0,30,-30,60,-60,90))
            raw_manifest = (path/"complete.json").read_bytes()
            members = json.loads(raw_manifest)["members"]
            rows = {n:json.loads(pinned(path/n,h)) for n,h in members.items()}
            ranking = rank_accepted(cell.request, rows.items())
            if historical and ranking["ranked"] != prior[case+"-expanded"]["frozen"]:
                raise ValueError("historical selector mismatch")
            contacts = packing(cell.request, rows)
            if contacts.keys() != ranking["candidates"].keys():
                raise ValueError("packing pool mismatch")
            choices = {"frozen":ranking["ranked"]}
            for term in ("repulsion","well"):
                choices[term] = min(contacts, default=None, key=lambda n: (
                    contacts[n][term],ranking["candidates"][n]["total"],rows[n]["objective"],rows[n]["movement"],n))
            decisions[case] = dict(choices=choices,contacts=contacts,pool_sha256=sha(raw_manifest))
            if contacts:
                ready[case] = cell,path,members
        except Exception:
            decisions[case] = dict(error=traceback.format_exc())
    evidence.write("decisions.json",decisions)
    scores = {}
    for case,(cell,path,members) in ready.items():
        ref = extract_reference(cell)
        rmsd = {}
        for n in decisions[case]["contacts"]:
            row = json.loads(pinned(path/n,members[n]))
            rmsd[n] = measure_heavy_holdout(cell.request, observations(row["rounded"]),ref)[1]
        scores[case] = {arm:rmsd[n] for arm,n in decisions[case]["choices"].items()}
        scores[case]["best_available"] = min(rmsd.values())
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--historical",action="store_true")
    run(**vars(parser.parse_args()))
