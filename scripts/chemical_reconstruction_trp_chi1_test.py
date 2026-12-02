"""Separate frozen χ1 versus overlap selection test on accepted TRP poses."""
from __future__ import annotations

import argparse
import json
import subprocess
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_pool
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_phe_trp_loss_diagnosis import PIN
from scripts.chemical_reconstruction_phe_trp_transfer import SITES
from scripts.chemical_reconstruction_tyr_transfer import start_pool

from dvbfixer.chemical_reconstruction.contracts import LinkKind
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import (
    PlacementSource,
    read_source_intrinsic,
    run_source_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.protein_completion.backbone import backbone_angles
from dvbfixer.protein_completion.contracts import CompletionRequest, Observation

TEST = {
    "1A3N":dict(path="tests/fixtures/protein_context/1A3N.pdb",chain="A",targets={"TRP":"14"},
                sha256="a4db006269e9b6f9db0eb5447a5d40e59d67857484a9294b9ca71d642ffe9861"),
    "1DQJ":dict(path="tests/fixtures/regressions/1DQJ.pdb",chain="A",targets={"TRP":"35"},
                sha256="9eba9510d5129e63f55c9c1a1ff76ca5759250a118994f209cad4177271ae7cc"),
    "1CSP-diagnostic":SITES["1CSP-TRP"],
}


def backbone(request):
    target, = request.targets
    links = tuple((c.link.component_atom,c.link.other_atom) for c in request.connections if c.kind==LinkKind.COVALENT)
    observed = tuple(Observation(o.identity,o.element.upper(),o.angstrom,o.occupancy) for o in request.observations)
    masked = CompletionRequest(request.source_sha256,target,"TRP",observed,
                               tuple(sorted(a.name for a in request.ownership.generated)),links)
    return backbone_angles(masked)


def run(output, interpreter, retained_control=False):
    if git("status","--porcelain"):
        raise ValueError("test requires clean revision")
    run = OwnedRun(output)
    sites = {k:SITES[k] for k in ("1PGB-TRP","1R69-TRP")} if retained_control else TEST
    run.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),sites=sites,retained_control=retained_control))
    data, queries, decisions = {}, {}, {}
    for case, site in sites.items():
        try:
            cell = prepare_cell(site,dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
            if retained_control or case.endswith("diagnostic"):
                key = case if retained_control else "1CSP-TRP"
                base = ROOT/"phe-trp-transfer-01"
                members = json.loads(pinned(base/"complete.json", PIN))["members"]
                frozen = json.loads(pinned(base/"decisions.json",members["decisions.json"]))
                path = base/(key+"-geometric-final")
                manifest = json.loads((path/"manifest.json").read_bytes())
                ranking = rank_pool(cell.request,path,manifest)
                if ranking != frozen[key]["geometric-final"]["ranking"]:
                    raise ValueError("diagnostic pool mismatch")
            else:
                problem = compile_cycle_problem(cell.request,cell.anchors)
                topology = compile_cycle_topology_plan(problem)
                source = PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),
                                         topology,compile_s1_admission(problem,topology))
                parent = output/(case+"-intrinsic")
                run_source_intrinsic(source,parent)
                path = output/(case+"-starts")
                decision, manifest = start_pool(source,read_source_intrinsic(source,parent),"geometric",case,path,"TRP")
                ranking = decision["ranking"]
            candidates = ranking["candidates"]
            decisions[case] = dict(pool=len(candidates), frozen=ranking["ranked"])
            if candidates:
                queries[case] = dict(backbone=backbone(cell.request), chi1={n:r["chi1"] for n,r in candidates.items()})
                data[case] = cell,path,manifest,candidates
        except Exception:
            decisions[case] = dict(error=traceback.format_exc())
    run.write("angles.json",queries)
    outfile = output/"family-order.json"
    subprocess.run([str(interpreter),"-m","scripts.chemical_reconstruction_trp_chi1_query",
                    str(output/"angles.json"),str(outfile)],check=True)
    raw = outfile.read_bytes()
    run.members[outfile.name] = sha(raw)
    order = json.loads(raw)
    if order["query_sha256"] != run.members["angles.json"]:
        raise ValueError("unbound query")
    for case, (_,_,_,candidates) in data.items():
        def key(name, candidates=candidates):
            r = candidates[name]
            return r["total"],r["objective"],r["movement"],name
        family = order["order"][case]
        decisions[case].update(prior=min(candidates,key=lambda n,f=family,k=key:(f[n],*k(n))),
                               overlap=min(candidates,key=lambda n,c=candidates:(c[n]["overlap"],c[n]["objective"],c[n]["movement"],n)))
    run.write("decisions.json",decisions)
    scores = {}
    for case, (cell,path,manifest,_) in data.items():
        ref = extract_reference(cell)
        scores[case] = {}
        for arm in ("prior","overlap","frozen"):
            name = decisions[case][arm]
            row = json.loads(pinned(path/name,manifest["members"][name]))
            scores[case][arm] = measure_heavy_holdout(cell.request,observations(row["rounded"]),ref)[1]
    run.write("scores.json",scores)
    run.write("complete.json",dict(members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("interpreter",type=Path)
    parser.add_argument("--retained-control",action="store_true",
                        help="Separately compare both other already evaluated TRP final pools, without construction")
    run(**vars(parser.parse_args()))
