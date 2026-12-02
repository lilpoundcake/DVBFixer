"""Predeclared PHE/TRP residue-level transfer cohort, including empty pools."""
from __future__ import annotations

import argparse
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_ranking import AKI
from scripts.chemical_reconstruction_tyr_transfer import experiment

SITES = {"1AKI-PHE": dict(AKI, residue="PHE",
                          previous_pin="9da849601de5de262bc962f819b0ca8bca19d2a40020e7c90b47d78210e7eaa3")}
for path, digest, phe, trp in (
    ("ncac_followup/1PGB", "1f7a38180b264722853820aa636f9ff66b458f914061f5a12c1687fd951c2f6d", "30", "43"),
    ("ncac_followup/1CSP", "0b3335beb32172e4e8fab1cf6533db795f88de71f46192904aff67a23a6f5b9e", "9", "8"),
    ("independent_followup/1R69", "4ceed57b7b51edfd6e873fba0aff4edf6c87d330eea318b67eabd5520d525a1b", "44", "58"),
):
    for residue, number in (("PHE", phe), ("TRP", trp)):
        SITES[f"{Path(path).name}-{residue}"] = dict(path=f"tests/fixtures/protein_context/{path}.pdb",
                sha256=digest, chain="A", targets={residue:number}, residue=residue)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    experiment(parser.parse_args().output, SITES)
