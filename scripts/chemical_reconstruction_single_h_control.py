"""Separate follow-up on sealed partial-ring H proposals; no heavy reselection."""
import argparse
import json
from dataclasses import replace
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_h import combined, h_view
from scripts.chemical_reconstruction_aromatic_comparison import git
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_observed_ring_h import PARENTS, ROOT, checkpoint, prepared, sites

from dvbfixer.chemical_reconstruction.authority_geometry import geometry_view
from dvbfixer.chemical_reconstruction.candidate_audit import audit_candidate
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.chemical_reconstruction.metric_geometry import audit_policy_for, explicit_metrics, metric_key
from dvbfixer.chemical_reconstruction.proposals import ProposalResult
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record
from dvbfixer.chemical_reconstruction.single_h_direction import equal_angle_direction
from dvbfixer.chemical_reconstruction.staged_audit import _round

PANELS = {
    "observed-ring-H-01":"5e138cc8e8a9b8cde5ad69db39a41ca2b4987033bbc941638e537da7527378ab",
    "observed-ring-H-02":"81e6ca7276db3988620272d4c093d2ff5195400c0bdee172a27eecc11f301dd3",
}


def alternative(view,proposal):
    """Preserve accepted proposals; refuse unrelated or uncorrectable findings."""
    if proposal.status!="rejected" or proposal.raw is None or proposal.rounded is None:
        return proposal,[]
    if set(proposal.raw_audit.findings+proposal.rounded_audit.findings)!={"authority-angle-geometry"}:
        return proposal,[]
    request,plan = view.request,view.plan
    fixed = {o.identity:o.position for o in request.observations}
    ideals,bonds = geometry_view(request)
    metrics = explicit_metrics(plan)
    updates = {}
    for group in plan.joint_groups:
        if len(group.hydrogens)!=1:
            continue
        h, = group.hydrogens
        parent = group.parent
        origin = fixed[parent]
        angles,limits,vectors = [],[],[]
        for n in group.heavy_neighbours:
            triplet = n,parent,h
            angles.append(metrics.get(metric_key(triplet),angle_degrees(*(ideals[a] for a in triplet))))
            limits.append(audit_policy_for(plan,triplet,request.ownership.generated).angle_tolerance_degrees)
            vectors.append(tuple(x-y for x,y in zip(fixed[n],origin,strict=True)))
        def passes(candidate):
            point = next(o.position for o in candidate.additions if o.identity==h)
            return all(abs(angle_degrees(fixed[n],origin,point)-angle)<=limit
                       for n,angle,limit in zip(group.heavy_neighbours,angles,limits,strict=True))
        if passes(proposal.raw) and passes(proposal.rounded):
            continue
        direction = equal_angle_direction(tuple(vectors),tuple(angles),min(limits))
        if direction is not None:
            length = metrics.get(metric_key((parent,h)),bonds[frozenset((parent,h))])
            updates[h] = tuple(x+length*d for x,d in zip(origin,direction,strict=True))
    if not updates:
        return proposal,[]
    raw = replace(proposal.raw,additions=tuple(replace(o,position=updates[o.identity]) if o.identity in updates else o
                                                for o in proposal.raw.additions))
    rounded = _round(raw)
    ra,qa = (audit_candidate(request,plan,c) for c in (raw,rounded))
    passed = ra.passed and qa.passed
    return replace(proposal,raw=raw,rounded=rounded,raw_audit=ra,rounded_audit=qa,
                   status="declared-geometry-passed" if passed else "rejected",
                   reason="equal-angle-single-H-control"), sorted(updates)


def run(output):
    if git("status","--porcelain"):
        raise ValueError("clean research revision required")
    evidence = OwnedRun(output)
    evidence.write("source.json",dict(panels=PANELS,commit=git("rev-parse","HEAD")))
    outcomes = {}
    for folder,pin in PANELS.items():
        base = ROOT/folder
        transfer = load(base,pin,"snapshot.json")["transfer"]
        ledger = sites(transfer)
        for case,state in load(base,pin,"decisions.json").items():
            if "excluded" in state:
                outcomes[folder+"/"+case] = state
                continue
            for arm,(historical,_) in PARENTS.items():
                key = case+"-"+arm
                anchors = ("CB","CG") if arm=="cg" else ("CB","CG","CD1")
                cell = prepared(ledger[case],anchors)
                heavy = checkpoint(cell,base/key if transfer else historical/case,state[arm]["parent"],anchors)
                view = h_view(cell,heavy)
                saved = load(base,pin,key+"-H.json")
                original = decode_research_record(record_bytes(saved["proposal"]),ProposalResult)
                before = combined(cell,heavy,view,original)
                if any(json.loads(record_bytes(v))!=saved[n] for n,v in before.items()):
                    raise ValueError("saved combined H result mismatch")
                proposal,changed = alternative(view,original)
                result = combined(cell,heavy,view,proposal) if changed else before
                outcomes[folder+"/"+key] = dict(before=before["audit"].passed,after=result["audit"].passed,
                                                updated=changed, findings=result["audit"].findings)
                if changed:
                    evidence.write(folder+"-"+key+".json",dict(proposal=proposal,**result))
    evidence.write("outcomes.json",outcomes)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
