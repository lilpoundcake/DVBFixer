"""Pass sealed or prospectively built partial-ring primaries to complete H."""
import argparse
import json
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_h import complete_h, placement
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_fixed_cg import COHORTS, build_pool
from scripts.chemical_reconstruction_fixed_edge import CG, CG_PIN, build
from scripts.chemical_reconstruction_primary_transfer_verify import read_pool

from dvbfixer.chemical_reconstruction.contracts import digest_record
from dvbfixer.chemical_reconstruction.cycle_audit import measure_cycle_geometry, round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import run_source_intrinsic
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.proposals import Candidate, Strategy
from dvbfixer.chemical_reconstruction.template_comparison import masked_probe_source

PARENTS = {
    "cg": (CG, CG_PIN),
    "edge": (ROOT/"aromatic-fixed-edge-01", "db1b9187b9dcda9a201307fc484ab264dc01108868ed8c167ce1a716610f8403"),
}
TRANSFER_PIN = "3d12b2fe7b6b00a4c36b7721f6e9dea87839ca348c7ff23bba39ffbdab7b44d4"


def sites(transfer):
    if transfer:
        return json.loads(pinned(ROOT/"observed-ring-H-sources-02/sites.json",TRANSFER_PIN))
    result = {}
    for folder,pin in COHORTS.items():
        panel = load(ROOT/folder,pin,"snapshot.json")["sites"]
        if result.keys() & panel.keys():
            raise ValueError("duplicate historical site")
        result.update(panel)
    return result


def prepared(site,anchors):
    residue, = site["targets"]
    mask = [n for n in MASKS[residue].split("-") if n not in anchors]
    return prepare_cell(site,dict(parent=residue,state=residue),mask,None)


def checkpoint(cell,folder,parent,anchors):
    if cell.request.digest!=parent["request"]:
        raise ValueError("partial-ring parent request mismatch")
    masked,_ = masked_probe_source(cell.prepared,cell.request)
    if sha(masked)!=parent["masked_sha256"]:
        raise ValueError("partial-ring masked source mismatch")
    rows = read_pool(folder,parent["pool_sha256"])
    rank = rank_accepted(cell.request,rows.items())
    label = rank["ranked"]
    if label!=parent["selected"] or len(rank["candidates"])!=parent["eligible"]:
        raise ValueError("partial-ring primary mismatch")
    if label is None:
        return None
    row = rows[label]
    raw,rounded = observations(row["raw"]),observations(row["rounded"])
    fixed = {o.identity for o in cell.request.observations}
    fixed_names = {a.name for a in fixed if a.component in cell.request.targets}
    if not set(anchors)<=fixed_names or row["findings"] or rounded!=round_cycle_additions(raw):
        raise ValueError("partial-ring anchors, eligibility or rounding changed")
    problem = compile_cycle_problem(cell.request,cell.anchors)
    metadata = bind_cycle_source(problem,cell.prepared)
    for phase,atoms in (("raw",raw),("rounded",rounded)):
        names = {o.identity for o in atoms}
        if names & fixed or len(names)!=len(atoms) or names!=cell.request.ownership.generated:
            raise ValueError("observed atom or incomplete partial-ring return")
        audit = measure_cycle_geometry(problem,cell.prepared,metadata,atoms,phase=phase)
        saved = row["audits"][phase]
        if not audit.passed or json.loads(record_bytes(audit))!=saved.get("geometry",saved):
            raise ValueError("partial-ring geometry mismatch")
    binding = digest_record(("observed-ring-primary-v1",cell.request.digest,parent["pool_sha256"],label))
    return Candidate(cell.request.digest,binding,Strategy.INTERNAL,rounded)


def run(output,transfer=False):
    if git("status","--porcelain"):
        raise ValueError("clean research revision required")
    evidence = OwnedRun(output)
    ledger = sites(transfer)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),transfer=transfer,sites=ledger,
                                        parents={a:p for a,(_,p) in PARENTS.items()},transfer_pin=TRANSFER_PIN))
    states,ready = {},{}
    for case,site in ledger.items():
        residue, = site["targets"]
        state = states[case] = {}
        if site["targets"][residue] is None:
            state["excluded"] = "fourth interior occurrence absent"
            continue
        if transfer:
            try:
                base = prepared(site,("CB",))
                source = placement(base)
            except ValueError as exc:
                state["source_refused"] = str(exc)
                continue
            directory = output/(case+"-intrinsic")
            run_source_intrinsic(source,directory)
            state["intrinsic_pin"] = sha((directory/"manifest.json").read_bytes())
        for arm,(historical,pin) in PARENTS.items():
            anchors = ("CB","CG") if arm=="cg" else ("CB","CG","CD1")
            key = case+"-"+arm
            outcome = state[arm] = {}
            if transfer:
                folder = output/key
                try:
                    if arm=="cg":
                        cell,parent = build_pool(case,site,dict(request=base.request.digest),folder,intrinsic_root=output)
                    else:
                        cell,parent = build(case,site,None,base.request.digest,folder,intrinsic_root=output)
                except ValueError as exc:
                    outcome["heavy_refused"] = str(exc)
                    continue
            else:
                folder = historical/case
                cell = prepared(site,anchors)
                parent = load(historical,pin,"decisions.json")[case]
            outcome["parent"] = parent
            heavy = checkpoint(cell,folder,parent,anchors)
            if heavy is None:
                outcome["heavy_refused"] = "no eligible partial-ring pose"
                continue
            ready[key] = cell,heavy
            complete_h(cell,heavy,evidence,key,outcome)
    evidence.write("decisions.json",states)
    scores = {key:measure_heavy_holdout(c.request,h.additions,extract_reference(c))[1]
              for key,(c,h) in ready.items()}
    evidence.write("heavy-exact-rmsd.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--transfer",action="store_true")
    run(**vars(parser.parse_args()))
