"""Private complete-H control after a sealed, independently audited ring primary."""
import argparse
import re
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_all20_controls import compile_H
from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_primary_transfer_verify import read_pool
from scripts.chemical_reconstruction_tyr_transfer import start_pool

from dvbfixer.chemical_reconstruction.construction import propose
from dvbfixer.chemical_reconstruction.contracts import digest_record
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, read_source_intrinsic, run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heavy_conditioning import condition_on_ring
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.proposals import Candidate, Strategy
from dvbfixer.chemical_reconstruction.staged_audit import measure_bound_hydrogens
from dvbfixer.chemical_reconstruction.staged_contracts import StagedEnvelope

HISTORICAL = ROOT / "physical-primary-05"
PIN = "1075e7479e71b89a8e2f5516a36c8936c51116cc8663f35ba7defa944e19ff16"
TRP_PANEL = ROOT / "indole-bend-transfer-03"
TRP_PIN = "6c99725758f36477d06b7be022456c44f3d77f70975244ba8c43b7b7058191b1"
TRANSFER = (
    ("tests/fixtures/regressions/1FR2.pdb", "ba93115f20b5e16eddbef8d70f1de7c25971b3c1c505acbaec5fb3670acf889a",
     {"PHE":"40", "TYR":"54", "TRP":None}),
    ("tests/fixtures/protein_context/1UBQ.pdb", "d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161",
     {"PHE":"45", "TYR":None, "TRP":None}),
)


def slots(transfer, trp_fixed_cb=False):
    if trp_fixed_cb:
        ledger = load(TRP_PANEL,TRP_PIN,"snapshot.json")["ledger"]
        return {key+"-TRP-fixedCB": (entry["site"],MASKS["TRP"].split("-")[1:])
                for key,entry in ledger.items() if entry.get("admitted")}
    if not transfer:
        ledger = load(HISTORICAL,PIN,"snapshot.json")["ledger"]
        return {key: (entry["site"], MASKS[key.split("-")[1]].split("-")) for key,entry in ledger.items()}
    result = {}
    for path,pin,targets in TRANSFER:
        pinned(Path(path),pin)
        for residue,number in targets.items():
            site = dict(path=path,sha256=pin,chain="A",literal_target=True,targets={residue:number})
            mask = MASKS[residue].split("-")
            for name,atoms in (("whole",mask), ("fixedCB",mask[1:])):
                result[f"{Path(path).stem}-{residue}-{name}"] = site,atoms
    return result


def placement(cell):
    problem = compile_cycle_problem(cell.request,cell.anchors)
    topology = compile_cycle_topology_plan(problem)
    return PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),topology,
                           compile_s1_admission(problem,topology))


def bound_checkpoint(cell,source,folder,key,state):
    directory = folder/(key+"-intrinsic")
    pinned(directory/"manifest.json",state["intrinsic_pin"])
    branches = read_source_intrinsic(source,directory)
    rows = read_pool(folder/(key+"-base"),state["base_pin"])
    label = state["primary"]
    if rank_accepted(cell.request,rows.items())["ranked"]!=label:
        raise ValueError("frozen primary mismatch")
    match = re.fullmatch(re.escape(key)+r"-(\d+)-([0-7])-geometric(?:-ring[+-]\d+)?\.json",label)
    if not match:
        raise ValueError("unrecognized geometric primary")
    branch, seed = map(int, match.groups())
    row = rows[label]
    raw,rounded = observations(row["raw"]),observations(row["rounded"])
    _,findings = audit_source_return(source,branches[branch].solver,seed,np.asarray(row["x"]),raw,rounded)
    if findings or row["findings"] or row["status"]!="accepted":
        raise ValueError("parent geometry/transport rejection")
    binding = digest_record(("sealed-ring-primary-v1",cell.request.digest,state["intrinsic_pin"],state["base_pin"],label))
    return Candidate(cell.request.digest,binding,Strategy.INTERNAL,rounded)


def h_view(cell,checkpoint):
    authority = cell.evidence["authority"]["authority"]
    incoming = cell.evidence["probe"].real_peptide_partners[0]
    return compile_H(condition_on_ring(cell.request,checkpoint),authority,incoming,{})


def combined(cell,checkpoint,view,proposal):
    def envelope(candidate,phase):
        if candidate is None:
            return None
        return StagedEnvelope(cell.request.digest,checkpoint.plan_digest,view.request.digest,digest_record(candidate),
                              phase,checkpoint.additions,candidate.additions)
    raw = envelope(proposal.raw,"raw-H-after-rounded-heavy")
    rounded = envelope(proposal.rounded,"rounded-H-after-rounded-heavy")
    audit = measure_bound_hydrogens(cell.request,checkpoint.plan_digest,checkpoint,cell.evidence["authority"]["authority"],
                                    view,proposal,raw,rounded)
    return dict(raw=raw,rounded=rounded,audit=audit)


def complete_h(cell,checkpoint,evidence,key,state):
    state["parent_binding"] = checkpoint.plan_digest
    try:
        view = h_view(cell,checkpoint)
    except ValueError as exc:
        state["H_refused"] = str(exc)
        return
    proposal = propose(view.request,view.plan)
    result = combined(cell,checkpoint,view,proposal)
    evidence.write(key+"-H.json",dict(proposal=proposal,**result))
    state.update(passed=result["audit"].passed,findings=result["audit"].findings,
                 heavy=len(checkpoint.additions),H=len(view.request.ownership.generated),
                 view=view.request.digest,plan=view.plan.digest)


def run(output,transfer=False,trp_fixed_cb=False):
    if git("status","--porcelain"):
        raise ValueError("clean research revision required")
    evidence = OwnedRun(output)
    transfer = transfer or trp_fixed_cb
    ledger = slots(transfer,trp_fixed_cb)
    evidence.write("snapshot.json",dict(source=TRP_PIN if trp_fixed_cb else PIN,commit=git("rev-parse","HEAD"),
                                        transfer=transfer,trp_fixed_cb=trp_fixed_cb,ledger=ledger))
    states,ready = {},{}
    parents = load(HISTORICAL,PIN,"decisions.json") if not transfer else {}
    for key,(site,mask) in ledger.items():
        residue, = site["targets"]
        state = states[key] = {}
        if site["targets"][residue] is None:
            state["excluded"] = "second interior occurrence absent"
            continue
        try:
            cell = prepare_cell(site,dict(parent=residue,state=residue),mask,None)
            source = placement(cell)
        except ValueError as exc:
            state["source_refused"] = str(exc)
            continue
        if transfer:
            directory,base = output/(key+"-intrinsic"),output/(key+"-base")
            run_source_intrinsic(source,directory)
            angles = (0,30,-30,60,-60,90) if residue=="TRP" else (0,)
            decision,_ = start_pool(source,read_source_intrinsic(source,directory),"geometric",key,base,residue,angles)
            state.update(primary=decision["ranking"]["ranked"], intrinsic_pin=sha((directory/"manifest.json").read_bytes()),
                         base_pin=sha((base/"complete.json").read_bytes()))
        else:
            state.update({n:parents[key][n] for n in ("primary","intrinsic_pin","base_pin")})
        if state["primary"] is None:
            state["parent_refused"] = "no eligible heavy pose"
            continue
        checkpoint = bound_checkpoint(cell,source,output if transfer else HISTORICAL,key,state)
        ready[key] = cell,checkpoint
        complete_h(cell,checkpoint,evidence,key,state)
    evidence.write("decisions.json",states)
    scores = {key:measure_heavy_holdout(cell.request,checkpoint.additions,extract_reference(cell))[1]
              for key,(cell,checkpoint) in ready.items()}
    evidence.write("heavy-exact-rmsd.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--transfer",action="store_true")
    group.add_argument("--trp-fixed-cb",action="store_true")
    run(**vars(parser.parse_args()))
