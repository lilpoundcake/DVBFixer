"""Post-selection read-only diagnosis of the two frozen transfer losses."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_phe_trp_transfer import SITES

from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees

PIN = "4c08ebbea48dd84bd394cd0769964d889a57bfc372f5d845a9ca046483a0b6b7"


def chis(request, additions):
    target, = request.targets
    points = {o.identity.name: o.angstrom for o in (*request.observations, *additions)
              if o.identity.component == target}
    return [torsion_degrees(tuple(points[a] for a in names))
            for names in (("N","CA","CB","CG"), ("CA","CB","CG","CD1"))]


def diagnose(directory):
    members = json.loads(pinned(directory/"complete.json", PIN))["members"]
    decisions = json.loads(pinned(directory/"decisions.json", members["decisions.json"]))
    results = json.loads(pinned(directory/"results.json", members["results.json"]))
    report = {}
    for case in ("1R69-PHE", "1CSP-TRP"):
        site = SITES[case]
        residue = site["residue"]
        cell = prepare_cell(site, dict(parent=residue, state=residue), MASKS[residue].split("-"), None)
        reference = extract_reference(cell)
        entry = report[case] = dict(reference_chis=chis(cell.request, reference), pools={})
        for arm, decision in decisions[case].items():
            path = directory/(case+"-"+arm)
            final = arm.endswith("-final")
            manifest = (path/("manifest.json" if final else "complete.json")).read_bytes()
            rows, summary = [], {}
            for name, digest in json.loads(manifest)["members"].items():
                if final and not name.startswith("placement-"):
                    continue
                row = json.loads(pinned(path/name, digest))
                rows.append((name, row))
                item = summary[name] = dict(status=row["status"], findings=row.get("findings"))
                if row.get("rounded"):
                    raw = observations(row["raw"])
                    item.update(chis=chis(cell.request, raw),
                                rmsd=measure_heavy_holdout(cell.request, observations(row["rounded"]), reference)[1])
            ranking = rank_accepted(cell.request, rows)
            if ranking != decision["ranking"]:
                raise ValueError(f"{case}/{arm}: frozen ranking mismatch")
            selected = ranking["ranked"]
            if selected and summary[selected]["rmsd"] != results[case][arm]:
                raise ValueError(f"{case}/{arm}: frozen selected RMSD mismatch")
            for rank, name in enumerate(sorted(ranking["candidates"], key=lambda n: (
                    ranking["candidates"][n]["total"], ranking["candidates"][n]["objective"],
                    ranking["candidates"][n]["movement"], n)), 1):
                summary[name].update(rank=rank, **ranking["candidates"][name])
            entry["pools"][arm] = dict(selected=selected, labels=summary, manifest_sha256=sha(manifest))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = diagnose(ROOT/"phe-trp-transfer-01")
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
