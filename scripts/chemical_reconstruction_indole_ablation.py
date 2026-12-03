"""Re-rank nested subsets of sealed joint-search pools; never construct a pose."""
import argparse
import re
from statistics import median
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_indole_coverage import coverage_set

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout


def evaluate(cohort,pin,output,retain_primary=False,coverage=False,seed_gap=False,paired=False):
    evidence = OwnedRun(output)
    evidence.write("source.json",dict(pin=pin,cohort=str(cohort)))
    snap = load(cohort,pin,"snapshot.json")
    states = load(cohort,pin,"decisions.json")
    decisions,ready = {},{}
    for key,state in states.items():
        if not state.get("selected"):
            decisions[key] = dict(unscored=state.get("error",state.get("excluded","no selection")))
            continue
        if "sources" in snap:
            folder,case = key.split("/")
            parent = load(ROOT/folder,snap["sources"][folder],"snapshot.json")
            site = parent["sites"][case] if "sites" in parent else parent["ledger"][case]["site"]
        else:
            site = snap["ledger"][key]["site"]
        cell = prepare_cell(site,dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
        rows,offsets = {},{}
        for role in state["seeds"]:
            path = cohort/(key.replace("/","_")+"-"+role)
            for n in state[role]["eligible"]:
                row = load(path,state[role]["pool_sha256"],n)
                label = role+"/"+n
                match = re.fullmatch(r"chi1-([+-]\d+)(?:-ring([+-]\d+))?\.json",n)
                if not match or row["status"]!="accepted":
                    raise ValueError("unrecognized displacement or eligibility mismatch")
                offsets[label] = role,int(match[1]),int(match[2] or 0)
                rows[label] = row
        rank = rank_accepted(cell.request,rows.items())
        if rank["ranked"]!=state["selected"]:
            raise ValueError("full selection drift")
        # Filtering the original order preserves all numerical tie breakers.
        candidates = rank["candidates"]
        order = sorted(candidates,key=lambda n:(candidates[n]["total"],rows[n]["objective"],rows[n]["movement"],n))
        arms = decisions[key] = {}
        if paired:
            peers = {(role,a,b):candidates[n]["total"] for n,(role,a,b) in offsets.items()}
            differences = [score-peers["primary",a,b] for (role,a,b),score in peers.items()
                           if role=="opposed" and ("primary",a,b) in peers]
            role = "opposed" if differences and median(differences)<0 else "primary"
            arms["paired-orientation"] = [n for n in order if offsets[n][0]==role]
        if seed_gap:
            selected_seed = offsets[state["selected"]][0]
            arms["selected-seed"] = [n for n in order if offsets[n][0]==selected_seed]
            if arms["selected-seed"][0]!=state["selected"]:
                raise ValueError("selected-seed ordering drift")
        for scope in ("primary","both"):
            for mode in ("zero","chi1","chi2","joint"):
                arms[scope+"-"+mode] = [n for n in order if (scope=="both" or offsets[n][0]=="primary")
                                        and (mode in ("chi1","joint") or offsets[n][1]==0)
                                        and (mode in ("chi2","joint") or offsets[n][2]==0)]
        if retain_primary:
            given = ["primary/chi1-+0.json"]
            def coordinates(n):
                return {o.identity:o.position for o in observations(rows[n]["rounded"])}
            for role in state["seeds"]:
                winner = next(n for n in order if offsets[n][0]==role)
                if all(coordinates(winner)!=coordinates(n) for n in given):
                    given.append(winner)
            arms["retained-primary"] = given
        if coverage:
            poses = {n:{o.identity:o.position for o in observations(row["rounded"])} for n,row in rows.items()}
            arms["coverage"] = coverage_set(order,poses,"primary/chi1-+0.json")
        ready[key] = cell,rows
    evidence.write("decisions.json",decisions)
    scores = {}
    for key,(cell,rows) in ready.items():
        ref = extract_reference(cell)
        values = {n:measure_heavy_holdout(cell.request,observations(row["rounded"]),ref)[1] for n,row in rows.items()}
        scores[key] = {arm:dict(selected=values[names[0]],best=min(values[n] for n in names))
                       for arm,names in decisions[key].items()}
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort",type=Path)
    parser.add_argument("pin")
    parser.add_argument("output",type=Path)
    parser.add_argument("--retain-primary",action="store_true")
    parser.add_argument("--coverage",action="store_true")
    parser.add_argument("--seed-gap",action="store_true")
    parser.add_argument("--paired",action="store_true")
    evaluate(**vars(parser.parse_args()))
