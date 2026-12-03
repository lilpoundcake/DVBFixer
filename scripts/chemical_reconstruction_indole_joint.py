"""Private joint χ1/χ2 local searches around opposed TRP ring orientations."""
import argparse
import json
import math
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_local_chi1 import build_local
from scripts.chemical_reconstruction_packing_template_control import COHORTS as PACKING
from scripts.chemical_reconstruction_trp_chi2_choice import COHORTS

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout


def run(output):
    if git("status","--porcelain"):
        raise ValueError("dirty research revision")
    folder = "trp-packing-prospective-01"
    sources = [*COHORTS,(ROOT/folder,PACKING[folder],False)]
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),sources={p.name:h for p,h,_ in sources}))
    ready,states = {},{}
    for path,pin,primary_only in sources:
        packing = path.name==folder
        snap = load(path,pin,"snapshot.json")
        ledger = {k:dict(site=s,admitted=True) for k,s in snap["sites"].items()} if packing else snap["ledger"]
        parents = load(path,pin,"decisions.json")
        for case,entry in ledger.items():
            if not packing and not case.endswith("-TRP"):
                continue
            key = path.name+"/"+case
            if not entry.get("admitted"):
                states[key] = dict(excluded=entry["error"])
                continue
            state = states[key] = {}
            try:
                cell = prepare_cell(entry["site"],dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
                st = parents[case]
                suffix = "-starts" if packing else "-base" if primary_only else ""
                directory = path/(case+suffix)
                pool = json.loads(pinned(directory/"complete.json",st["base_pin" if primary_only else "pool_sha256"]))["members"]
                rows = {n:json.loads(pinned(directory/n,h)) for n,h in pool.items()}
                rank = rank_accepted(cell.request,rows.items())
                c,n = rank["candidates"],rank["ranked"]
                expected = st["choices"]["frozen"] if packing else st["primary"] if primary_only else st["roles"]["primary"]
                if n!=expected:
                    raise ValueError("parent choice drift")
                def opposite(m):
                    return (abs(math.remainder(c[m]["chi1"]-c[n]["chi1"],360))<1e-8 and
                            abs(abs(math.remainder(c[m]["chi2"]-c[n]["chi2"],360))-180)<1e-8)
                other = min((m for m in c if opposite(m)),default=None,key=lambda m:
                            (c[m]["total"],rows[m]["objective"],rows[m]["movement"],m))
                seeds = dict(primary=n)
                if other is not None:
                    seeds["opposed"] = other
                state["seeds"] = seeds
                intrinsic = path/(case+"-intrinsic")
                intrinsic_pin = st.get("intrinsic_sha256",st.get("intrinsic_pin"))
                if intrinsic_pin:
                    pinned(intrinsic/"manifest.json",intrinsic_pin)
                joint = {}
                for role,label in seeds.items():
                    dest = output/(key.replace("/","_")+"-"+role)
                    result = build_local(cell,"TRP",case,label,rows[label],intrinsic,dest,
                                         offsets=(0,-15,15),ring_offsets=(0,-15,15))
                    state[role] = result
                    for m in result["eligible"]:
                        joint[role+"/"+m] = load(dest,result["pool_sha256"],m)
                winner = rank_accepted(cell.request,joint.items())["ranked"]
                state["selected"] = winner
                ready[key] = cell,joint,winner
            except Exception:
                state["error"] = traceback.format_exc()
    evidence.write("decisions.json",states)
    scores = {}
    for key,(cell,rows,winner) in ready.items():
        ref = extract_reference(cell)
        values = {n:measure_heavy_holdout(cell.request,observations(row["rounded"]),ref)[1] for n,row in rows.items()}
        scores[key] = dict(original=values["primary/chi1-+0.json"],selected=values[winner],best=min(values.values()))
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
