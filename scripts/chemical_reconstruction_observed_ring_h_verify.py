"""Verify completed partial-ring panels without either coordinate constructor."""
import argparse
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_h_verify import verify_h
from scripts.chemical_reconstruction_cycle_runner import extract_reference
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_observed_ring_h import PARENTS, TRANSFER_PIN, checkpoint, prepared, sites


def verify(output,pin):
    snap = load(output,pin,"snapshot.json")
    transfer = snap["transfer"]
    ledger = sites(transfer)
    states = load(output,pin,"decisions.json")
    scores = load(output,pin,"heavy-exact-rmsd.json")
    if (ledger!=snap["sites"] or states.keys()!=ledger.keys() or snap["transfer_pin"]!=TRANSFER_PIN
            or snap["parents"]!={a:p for a,(_,p) in PARENTS.items()}):
        raise ValueError("partial-ring cohort changed")
    checked = set()
    accepted = 0
    for case,site in ledger.items():
        state = states[case]
        if None in site["targets"].values():
            if state!={"excluded":"fourth interior occurrence absent"}:
                raise ValueError("missing slot disposition")
            continue
        for arm,(historical,source_pin) in PARENTS.items():
            key = case+"-"+arm
            anchors = ("CB","CG") if arm=="cg" else ("CB","CG","CD1")
            cell = prepared(site,anchors)
            outcome = state[arm]
            parent = outcome["parent"]
            if not transfer and parent!=load(historical,source_pin,"decisions.json")[case]:
                raise ValueError("unbound original primary")
            folder = output/key if transfer else historical/case
            heavy = checkpoint(cell,folder,parent,anchors)
            if heavy is None:
                if outcome.get("heavy_refused")!="no eligible partial-ring pose":
                    raise ValueError("missing nonselection")
                continue
            ref = {o.identity:o.position for o in extract_reference(cell)}
            if ref.keys()!={o.identity for o in heavy.additions} or len(ref)!=len(heavy.additions):
                raise ValueError("holdout mask drift")
            rms = math.sqrt(math.fsum(math.dist(o.position,ref[o.identity])**2 for o in heavy.additions)/len(ref))
            if not math.isclose(rms,scores[key],rel_tol=0,abs_tol=1e-12):
                raise ValueError("partial-ring holdout score mismatch")
            accepted += int(verify_h(output,pin,key,outcome,cell,heavy))
            checked.add(key)
    if checked!=scores.keys():
        raise ValueError("scored denominator drift")
    print(f"Verified {accepted} combined passes, {len(checked)} heavy parents, {2*len(ledger)} mask slots.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
