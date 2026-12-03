"""Reproduce the masked-template rankings without running a coordinate builder."""
import argparse
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import _readback_template, dto, extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_indole_template import BASELINE,PANELS

from dvbfixer.chemical_reconstruction.template_comparison import SeededHeavyBaseline


def rmsd(atoms,reference):
    fixed = {o.identity:o.position for o in reference}
    if not fixed or len(reference)!=len(fixed) or len(atoms)!=len(fixed) or {a.identity for a in atoms}!=fixed.keys():
        raise ValueError("mask mismatch")
    return math.sqrt(math.fsum(math.dist(a.position,fixed[a.identity])**2 for a in atoms)/len(atoms))


def verify(output,pin):
    states = load(output,pin,"decisions.json")
    scores = load(output,pin,"scores.json")
    checked,seen = set(),set()
    for folder,parent_pin in PANELS.items():
        parent = ROOT/folder
        snapshot = load(parent,parent_pin,"snapshot.json")
        for key,source in load(parent,parent_pin,"decisions.json").items():
            case_key = folder+"/"+key
            seen.add(case_key)
            st = states[case_key]
            if not source.get("selected"):
                if st!={"unscored":source.get("excluded",source.get("error","no selection"))}:
                    raise ValueError("unscored state changed")
                continue
            if "error" in st:
                continue
            path = output/case_key.replace("/","_")
            if "sources" in snapshot:
                group,case = key.split("/")
                info = load(ROOT/group,snapshot["sources"][group],"snapshot.json")
                if group=="trp-packing-prospective-01":
                    site,path = info["sites"][case],BASELINE/case
                else:
                    site = info["ledger"][case]["site"]
            else:
                site = snapshot["ledger"][key]["site"]
            cell = prepare_cell(site,dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
            for name,digest in st["template_members"].items():
                pinned(path/name,digest)
            _readback_template(cell,path,st["baseline"])
            rows,returned = {},["primary/chi1-+0.json"]
            for role in source["seeds"]:
                local = source[role]
                directory = parent/(key.replace("/","_")+"-"+role)
                for n in local["eligible"]:
                    rows[role+"/"+n] = load(directory,local["pool_sha256"],n)
            def points(n):
                return {o.identity:o.position for o in observations(rows[n]["rounded"])}
            for role in source["seeds"]:
                label = role+"/"+source[role]["selected"]
                if all(points(n)!=points(label) for n in returned):
                    returned.append(label)
            expected = dict(original=returned[0],joint=source["selected"])
            if st["baseline"]["status"]=="coordinates-proposed":
                template = dto(path/"result.json",SeededHeavyBaseline)
                rank = rank_accepted(cell.request,rows.items())
                distances = {n:rmsd(observations(row["raw"]),template.raw) for n,row in rows.items()}
                if distances.keys()!=st["distances"].keys() or any(
                    not math.isclose(v,st["distances"][n],abs_tol=1e-12,rel_tol=0) for n,v in distances.items()
                ):
                    raise ValueError("template distance drift: "+case_key)
                def order(n):
                    return distances[n],rank["candidates"][n]["total"],rows[n]["objective"],rows[n]["movement"],n
                expected.update(template_pool=min(rows,key=order),template_shortlist=min(returned,key=order))
            if expected!=st["choices"]:
                raise ValueError("selection drift: "+case_key)
            reference = extract_reference(cell)
            for arm,n in expected.items():
                value = rmsd(observations(rows[n]["rounded"]),reference)
                if not math.isclose(value,scores[case_key][arm],abs_tol=1e-12,rel_tol=0):
                    raise ValueError("RMSD drift: "+case_key)
            checked.add(case_key)
    if checked!=scores.keys() or seen!=states.keys():
        raise ValueError("denominator drift")
    print(f"Verified {len(checked)} scored controls from {len(seen)} retained slots.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
