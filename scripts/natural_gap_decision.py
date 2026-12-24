"""Source-bound endpoint audit and generated-only correction for the yeast panel."""
import json
import os
import shutil
import sys
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path

import numpy as np

from dvbfixer.model.diffusion.contract import AtomIdentity, DiffusionRequest
from dvbfixer.model.diffusion.geometry import weighted_kabsch
from dvbfixer.model.diffusion.pdb_materialize import materialize_candidate_pdb
from dvbfixer.model.diffusion.runner_refinement import rewrite_generated_coordinates
from scripts.audit_anchor_calibration_grid import diagnose, finding_difference
from scripts.free_gap_correction_policy import LOCAL_POLICY
from scripts.hybrid_gap_reconstruction import launch_worker
from scripts.mac_reconstruction_comparison import digest, save
from scripts.natural_gap_input import coordinates, key
from scripts.one_non_local_research import assess


def insert_generated(text, protein, req):
    """Insert only gap records; retain even source records outside protein templates."""
    groups = defaultdict(list)
    generated = set(req.generated_atoms)
    for line in coordinates(protein.splitlines(True)):
        if AtomIdentity(*key(line)) in generated:
            groups[key(line)[:3]].append(line)
    before = {}
    for gap in req.gaps:
        anchor = gap.right_anchor
        before[anchor.chain,anchor.residue_number,anchor.insertion_code] = [
            line for r in gap.generated_residues for line in groups[r.chain,r.residue_number,r.insertion_code]]
    lines = text.splitlines(True)
    serial = max(int(l[6:11]) for l in lines if l.startswith(("ATOM  ","HETATM","TER   ")) and l[6:11].strip())
    output = []
    for line in lines:
        if line.startswith(("ATOM  ","HETATM")):
            for added in before.pop(key(line)[:3], []):
                serial += 1
                if serial > 99999:
                    raise ValueError("PDB serial capacity exceeded")
                output.append(added[:6]+f"{serial:5d}"+added[11:])
        output.append(line)
    if before or len(output)-len(lines) != len(generated):
        raise ValueError("Incomplete full-assembly insertion")
    return "".join(output)


def evaluate(root, *, raw_only=False):
    req = DiffusionRequest.from_json((root/"request.json").read_text())
    src = root/req.normalized_pdb.path
    if digest(src) != req.normalized_pdb.sha256:
        raise ValueError("Protein preparation changed")
    native = root/"transport"
    axis = [AtomIdentity(*a) for a in json.loads((native/"source-axis.json").read_text())]
    rows = {AtomIdentity(*r["atom"]):r for r in json.loads((root/"axis.json").read_text())}
    fixed = np.array([rows[a]["owner"] != "gap" for a in axis])
    x = np.load(native/"native-transport.npz")["final_X_L"][0].astype(float)
    target = np.array([rows[a]["xyz"] for a in axis])
    if set(axis)!=set(rows) or len(axis)!=len(rows) or not np.isfinite(x).all():
        raise ValueError("Invalid native endpoint")
    y = weighted_kabsch(x[fixed],target[fixed]).apply(x)
    residual = float(np.max(np.linalg.norm(y[fixed]-target[fixed],axis=1)))
    if residual >= .0001:
        raise ValueError(f"Native fixed atoms moved: {residual}")
    m = np.load(native/"native-example.npz")
    edges = [dict(first=asdict(axis[i]),second=asdict(axis[j]),distance_A=float(d))
             for i,j,_ in m["bonds"] if not (fixed[i] and fixed[j])
             for d in [np.linalg.norm(x[i]-x[j])] if not .9 <= d <= 2.2]
    coords = {a:v for a,v in zip(axis,y) if rows[a]["owner"]=="gap"}
    atoms = req.generated_atoms
    if set(coords)!=set(atoms):
        raise ValueError("Native generated mask differs from sequence placement")
    protein = materialize_candidate_pdb(src.read_text(),atoms,[coords[a] for a in atoms],
                                        tuple(rows[a]["resname"] for a in atoms),req)
    prepared = root/"prepared.pdb"
    full = insert_generated(prepared.read_text(),protein,req)
    baseline = diagnose(prepared,root/"prepared.diagnose.json")
    def check(label, projection, assembly):
        path = root/f"{label}-protein.pdb"
        path.write_text(projection)
        candidate = root/f"{label}-assembly.pdb"
        candidate.write_text(assembly)
        occupancies = {tuple(r["atom"]):r["occupancy"] for r in rows.values()
                       if r["owner"]=="observed" and r["occupancy"]!=1}
        checks = assess(req,src,path,selected_occupancies=occupancies)
        additions = finding_difference(baseline,diagnose(candidate,root/f"{label}-assembly.diagnose.json"))
        new = [f for f in additions if f["severity"] in {"WARNING","ERROR"}]
        save(root/f"{label}-new-findings.json",new)
        return checks, checks["validation_passed"] and not any(f["severity"]=="ERROR" for f in new)
    checks, passed = check("raw",protein,full)
    result = {"native_fixed_fit_max_A":residual,"native_catastrophic_bonds":edges,"generated":len(atoms),
              "optimizer_calls":0,"raw_passed":bool(passed and not edges)}
    if edges or not checks["global_all_l"] or checks["request_geometry"]["admission_failures"]:
        return {**result,"status":"rejected-before-correction"}
    if passed:
        return {**result,"status":"accepted-raw"}
    if raw_only:
        return {**result,"status":"raw-geometry-failed","request_geometry":checks["request_geometry"]}
    work = root/"correction"
    work.mkdir()
    (work/"input.pdb").write_text(full)
    shutil.copyfile(root/"request.json",work/"request.json")
    save(work/"payload.json",{"policy":asdict(LOCAL_POLICY),"admission_decision":"eligible-small-correction",
                              "input_sha256":{str(p):digest(p) for p in (work/"request.json",work/"input.pdb")}})
    sulfate = any(r["resname"]=="SO4" for r in rows.values())
    module = "scripts.natural_gap_sulfate" if sulfate else "scripts.free_gap_openmm_worker"
    cmd = [sys.executable,"-m",module,str(work)]
    execution = launch_worker(cmd,work,{**os.environ,"OPENMM_CPU_THREADS":"1","OMP_NUM_THREADS":"1"},LOCAL_POLICY.timeout_seconds)
    if execution["returncode"] or execution["guard_stop_reason"]:
        return {**result,"optimizer_calls":1,"status":"correction-execution-failed"}
    if (work/"force-rejection.json").exists():
        return {**result,"optimizer_calls":1,"status":"rejected-residual-force"}
    corrected = {AtomIdentity(**r["atom"]):np.asarray(r["xyz_A"]) for r in json.loads((work/"returned-coordinates.json").read_text())}
    if set(corrected)!=set(atoms):
        raise ValueError("Correction changed generated ownership")
    _,passed = check("refined",rewrite_generated_coordinates(protein,corrected),rewrite_generated_coordinates(full,corrected))
    movement = json.loads((work/"native-result.json").read_text())["native_movement"]
    if not movement["within_limits"]:
        return {**result,"optimizer_calls":1,"status":"rejected-correction-movement"}
    return {**result,"optimizer_calls":1,"status":"accepted-refined" if passed else "rejected-after-correction"}
