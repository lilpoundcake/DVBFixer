"""Rebind aromatic parents and audit the saved H result without proposing atoms."""
import argparse
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_h import (
    HISTORICAL, PIN, TRP_PIN, bound_checkpoint, combined, h_view, placement, slots,
)
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_primary_transfer_verify import read_pool

from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.proposals import ProposalResult
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record


def verify_h(output,pin,key,state,cell,checkpoint):
    if checkpoint.plan_digest!=state["parent_binding"]:
        raise ValueError("changed parent binding")
    try:
        view = h_view(cell,checkpoint)
    except ValueError as exc:
        if state.get("H_refused")!=str(exc):
            raise
        return False
    saved = load(output,pin,key+"-H.json")
    proposal = decode_research_record(record_bytes(saved["proposal"]),ProposalResult)
    result = combined(cell,checkpoint,view,proposal)
    if (any(json.loads(record_bytes(v))!=saved[n] for n,v in result.items())
            or view.request.digest!=state["view"] or view.plan.digest!=state["plan"]
            or result["audit"].passed!=state["passed"]
            or list(result["audit"].findings)!=state["findings"]
            or len(view.request.ownership.generated)!=state["H"] or len(checkpoint.additions)!=state["heavy"]):
        raise ValueError("saved combined H evidence mismatch: "+key)
    return state["passed"]


def verify(output,pin):
    snapshot = load(output,pin,"snapshot.json")
    transfer = snapshot["transfer"]
    trp_fixed_cb = snapshot.get("trp_fixed_cb",False)
    ledger = slots(transfer,trp_fixed_cb)
    if snapshot["source"]!=(TRP_PIN if trp_fixed_cb else PIN) or json.loads(record_bytes(ledger))!=snapshot["ledger"]:
        raise ValueError("aromatic-H ledger mismatch")
    states = load(output,pin,"decisions.json")
    scores = load(output,pin,"heavy-exact-rmsd.json")
    if ledger.keys()!=states.keys():
        raise ValueError("aromatic-H enrollment mismatch")
    checked = set()
    accepted = 0
    for key,(site,mask) in ledger.items():
        state = states[key]
        residue, = site["targets"]
        if site["targets"][residue] is None:
            if state!={"excluded":"second interior occurrence absent"}:
                raise ValueError("changed source exclusion")
            continue
        try:
            cell = prepare_cell(site,dict(parent=residue,state=residue),mask,None)
            source = placement(cell)
        except ValueError as exc:
            if state!={"source_refused":str(exc)}:
                raise
            continue
        if state["primary"] is None:
            rows = read_pool(output/(key+"-base"),state["base_pin"])
            if rank_accepted(cell.request,rows.items())["ranked"] is not None:
                raise ValueError("invalid parent refusal")
            continue
        if not transfer:
            prior = load(HISTORICAL,PIN,"decisions.json")[key]
            if any(state[n]!=prior[n] for n in ("primary","base_pin","intrinsic_pin")):
                raise ValueError("changed historical parent")
        checkpoint = bound_checkpoint(cell,source,output if transfer else HISTORICAL,key,state)
        ref = {o.identity:o.position for o in extract_reference(cell)}
        rms = math.sqrt(math.fsum(math.dist(o.position,ref[o.identity])**2 for o in checkpoint.additions)/len(ref))
        if not math.isclose(rms,scores[key],rel_tol=0,abs_tol=1e-12):
            raise ValueError("changed heavy holdout")
        checked.add(key)
        accepted += int(verify_h(output,pin,key,state,cell,checkpoint))
    if checked!=scores.keys():
        raise ValueError("changed scored denominator")
    print(f"Verified {accepted} end-to-end passes; {len(checked)} heavy parents; {len(ledger)} slots.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
