"""Independent readback of serialized yeast panel candidates and native exports."""
import argparse
import json
from pathlib import Path

import gemmi
import numpy as np

from dvbfixer.model.diffusion.geometry import weighted_kabsch
from scripts.mac_reconstruction_comparison import digest
from scripts.natural_gap_input import key


def audit(root, result):
    transport = root/"transport"
    sample = np.load(transport/"native-transport.npz")["final_X_L"][0].astype(float)
    m = np.load(transport/"native-example.npz")
    export, = (root/"predictions").glob("*.cif.gz")
    model, = gemmi.read_structure(str(export))
    records = [(c.name,r.seqid.num,a.name,r.name,a.element.name.upper(),list(a.pos))
               for c in model for r in c for a in r]
    mapped = {(c,n,a):(rn,el,v) for c,n,a,rn,el,v in records}
    native = list(zip(m["chain_id"],m["res_id"],m["gt_atom_name"]))
    if len(set(native))!=len(records) or len(native)!=len(records) or set(native)!=set(mapped):
        raise ValueError("mmCIF differs from native atom inventory")
    if any(mapped[k][:2]!=(m["res_name"][i],m["element"][i].upper()) for i,k in enumerate(native)):
        raise ValueError("mmCIF residue/element mismatch")
    fixed = m["is_motif_atom_with_fixed_coord"]
    y = np.array([mapped[k][2] for k in native])
    fit = weighted_kabsch(y[fixed],sample[fixed])
    error = float(np.max(np.linalg.norm(fit.apply(y)-sample,axis=1)))
    if not error < .002:
        raise ValueError(f"Native export moved relative coordinates: {error}")
    rows = json.loads((root/"axis.json").read_text())
    gap = {tuple(r["atom"]):r["resname"] for r in rows if r["owner"]=="gap"}
    source = (root/"prepared.pdb").read_text().splitlines(True)
    candidates = {}
    for candidate in sorted(root.glob("*-assembly.pdb")):
        retained = []
        added = {}
        for line in candidate.read_text().splitlines(True):
            if line.startswith(("ATOM  ","HETATM")) and key(line) in gap:
                atom = key(line)
                if atom in added:
                    raise ValueError("Duplicate generated record")
                added[atom] = line[17:20].strip()
            else:
                retained.append(line)
        if added!=gap or retained!=source:
            raise ValueError("Candidate changed observations, provenance records, links or composition")
        candidates[candidate.name] = digest(candidate)
    if result["status"].startswith("accepted") and not candidates:
        raise ValueError("Accepted status without a materialized assembly")
    return {"native_export_sha256":digest(export),"export_max_error_A":error,
            "exact_prepared_source_and_links":bool(candidates),"candidate_sha256":candidates}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    root = parser.parse_args().output
    results = json.loads((root/"summary.json").read_text())
    report = {name:audit(root/name,r) if (root/name/"raw-assembly.pdb").exists()
              else {"no_candidate":True,"execution_status":r["status"]} for name,r in results.items()}
    with (root/"independent-readback.json").open("x") as stream:
        json.dump(report,stream,indent=2)
