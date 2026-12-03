"""Private fixed-χ1 test of a virtual indole NH facing an observed backbone O."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_aromatic_comparison import git
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_packing_template_control import COHORTS as PACKING
from scripts.chemical_reconstruction_trp_chi2_choice import COHORTS

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.pdb_component_reconstruction import _component_ref


def carbonyls(cell):
    # Source metadata identifies canonical protein O; use only fixed request
    # observations for coordinates. Do not treat every oxygen as a carbonyl.
    from Bio.Data.PDBData import protein_letters_3to1

    _, atoms = _parse_source(cell.prepared)
    components = {_component_ref(a) for a in atoms if a.record=="ATOM  " and a.residue_name in protein_letters_3to1}
    fixed = {o.identity:o for o in cell.request.observations if o.occupancy==1}
    carbon = {i.component for i,o in fixed.items() if i.name=="C" and o.element.upper()=="C"}
    allowed = (components & carbon).difference(cell.request.targets)
    return [o for i,o in fixed.items() if i.name=="O" and o.element.upper()=="O" and i.component in allowed]


def directed_contacts(points, acceptors):
    ne = np.array(points["NE1"])
    vectors = ne-np.array([points["CD1"],points["CE2"]])
    unit = vectors/np.linalg.norm(vectors,axis=1)[:,None]
    outward = unit.sum(axis=0)
    direction = outward/np.linalg.norm(outward)
    if not np.all(np.isfinite(direction)):
        raise ValueError("degenerate indole bisector")
    hydrogen = ne + direction  # Å; virtual point, never a generated atom.
    hits = []
    for oxygen in acceptors:
        displacement = oxygen.position-hydrogen
        distance = np.linalg.norm(displacement)
        if distance==0:
            raise ValueError("coincident acceptor and virtual hydrogen")
        if distance<2.5 and np.dot(direction,displacement)>0.5*distance:
            hits.append(oxygen.identity)
    return hits


def run(output):
    if git("status","--porcelain"):
        raise ValueError("clean research revision required")
    packing_folder = "trp-packing-prospective-01"
    sources = [*COHORTS,(ROOT/packing_folder,PACKING[packing_folder],False)]
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),sources={p.name:h for p,h,_ in sources}))
    ready,states = {},{}
    for path,pin,primary_only in sources:
        packing = path.name==packing_folder
        snapshot = load(path,pin,"snapshot.json")
        ledger = {k:dict(site=s,admitted=True) for k,s in snapshot["sites"].items()} if packing else snapshot["ledger"]
        old = load(path,pin,"decisions.json")
        for case,entry in ledger.items():
            if not packing and not case.endswith("-TRP"):
                continue
            key = path.name+"/"+case
            if not entry.get("admitted"):
                states[key] = dict(excluded=entry["error"])
                continue
            cell = prepare_cell(entry["site"],dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
            st = old[case]
            if packing:
                original,directory = st["choices"]["frozen"],path/(case+"-starts")
            elif primary_only:
                original,directory = st["primary"],path/(case+"-base")
            else:
                original,directory = st["roles"]["primary"],path/case
            pool = json.loads(pinned(directory/"complete.json",st["base_pin" if primary_only else "pool_sha256"]))["members"]
            rows = {n:json.loads(pinned(directory/n,h)) for n,h in pool.items()}
            ranked = rank_accepted(cell.request,rows.items())
            if original!=ranked["ranked"]:
                raise ValueError("original primary mismatch")
            c = ranked["candidates"]
            acceptors = carbonyls(cell)
            contacts = {}
            for n,v in c.items():
                if abs(math.remainder(v["chi1"]-c[original]["chi1"],360))>1e-8:
                    continue
                points = {o.identity.name:o.position for o in observations(rows[n]["raw"])}
                contacts[n] = directed_contacts(points,acceptors)
            chosen = min(contacts,key=lambda n:(not contacts[n],c[n]["total"],rows[n]["objective"],rows[n]["movement"],n))
            states[key] = dict(original=original,selected=chosen,contacts=contacts,acceptors=len(acceptors))
            ready[key] = cell,acceptors,rows
    evidence.write("decisions.json",states)
    scores = {}
    for key,(cell,acceptors,rows) in ready.items():
        ref = extract_reference(cell)
        native = directed_contacts({o.identity.name:o.position for o in ref},acceptors)
        state = states[key]
        scores[key] = {arm:measure_heavy_holdout(cell.request,observations(rows[state[arm]]["rounded"]),ref)[1]
                       for arm in ("original","selected")} | dict(native_contacts=native)
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
