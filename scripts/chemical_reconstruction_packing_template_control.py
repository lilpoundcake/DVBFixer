"""Separate seeded-template comparison on the twelve already-scored packing sites."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_all20_controls import HEAVY_POLICY
from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_cycle_runner import (
    _readback_template, _template, dto, extract_reference, prepare_cell,
)

from dvbfixer.chemical_reconstruction.comparison_metrics import measure_common_heavy
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.template_comparison import SeededHeavyBaseline
from dvbfixer.profile_readiness import pdbfixer_resources_ready

COHORTS = {
    "trp-packing-prospective-01":"248206158bcc66804fe371ddf288ef0547be9d7645fdd4edbf0bda150d18f1f7",
    "packing-phe-tyr-01":"91e660693f792ac89a65509e48629be78aca895a53e0ae07cd12a474fd877aa9",
}


def run(output):
    if git("status","--porcelain") or not pdbfixer_resources_ready():
        raise ValueError("template control requires clean revision and intact resources")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(cohorts=COHORTS,commit=git("rev-parse","HEAD")))
    decisions, ready = {}, {}
    for cohort,pin in COHORTS.items():
        parent = ROOT/cohort
        members = json.loads(pinned(parent/"complete.json",pin))["members"]
        sites = json.loads(pinned(parent/"snapshot.json",members["snapshot.json"]))["sites"]
        for case,site in sites.items():
            path = output/case
            path.mkdir()
            try:
                residue, = site["targets"]
                cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
                state = _template(cell,path)
                _readback_template(cell,path,state)
                decisions[case] = state
                if state["status"] == "coordinates-proposed":
                    ready[case] = cell,path
            except Exception:
                decisions[case] = dict(error=traceback.format_exc())
            decisions[case]["members"] = {f.name:sha(f.read_bytes()) for f in path.iterdir()}
    evidence.write("decisions.json",decisions)
    measurements = {}
    for case,(cell,path) in ready.items():
        result = dto(path/"result.json",SeededHeavyBaseline)
        reference = extract_reference(cell)
        measurements[case] = {phase:measure_common_heavy(cell.request,HEAVY_POLICY,getattr(result,phase),reference)
                              for phase in ("raw","rounded")}
    evidence.write("measurements.json",measurements)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
