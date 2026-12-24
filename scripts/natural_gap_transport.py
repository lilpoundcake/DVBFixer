"""Verify the native data path against the source-derived atom inventory."""
import json
import os
import runpy
import socket
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
from rfd3.inference import input_parsing


def verify(array, rows, context=None):
    ligands = {r["native_chain"]: r["native_component"] for r in rows if r["owner"] == "context"}
    context_components = {r["native_component"] for r in rows if r["owner"]=="context"}
    shared = len(context_components)>len(ligands)
    if shared:
        offset = max(int(n) for c,n in zip(array.chain_id,array.res_id) if c not in ligands)
    expected = {(r["native_component"], r["atom"][3]): r for r in rows}
    ordered = []
    deltas = []
    names = getattr(array, "gt_atom_name", array.atom_name)
    for i, (chain, component, name) in enumerate(zip(array.chain_id, array.src_component, names)):
        ident = f"{chain}{int(array.res_id[i])-offset}" if shared and chain in ligands else ligands.get(chain, component)
        row = expected.pop((ident, str(name)))
        fixed = row["owner"] != "gap"
        if (array.res_name[i] != row["resname"] or array.element[i].upper() != row["element"]
                or bool(array.is_motif_atom_with_fixed_coord[i]) != fixed
                or (chain not in ligands and not array.is_motif_atom_with_fixed_seq[i])):
            raise ValueError(f"Native chemistry or ownership differs: {row['atom']}")
        ordered.append(row["atom"])
        if fixed:
            deltas.append(array.coord[i] - row["xyz"])
    if expected or len(ordered) != len(rows):
        raise ValueError("Missing or repeated atoms on the native axis")
    residual = float(np.max(np.linalg.norm(deltas - np.mean(deltas, axis=0), axis=1)))
    if residual >= 1e-4:
        raise ValueError(f"Relative conditioning coordinates changed: {residual}")
    index = {tuple(key): i for i, key in enumerate(ordered)}
    bonds = {frozenset((i,j)) for i,j,_ in array.bonds.as_array()}
    residues = [r["atom"][:3] for r in rows if r["owner"] != "context" and r["atom"][3] == "CA"]
    for left, right in zip(residues, residues[1:]):
        if left[0] == right[0] and frozenset((index[(*left,"C")],index[(*right,"N")])) not in bonds:
            raise ValueError(f"Missing native peptide edge: {left} -> {right}")
    report = {"atoms": len(rows), "fixed": len(deltas), "fixed_translation_residual_A": residual}
    na = [r for r in rows if r["owner"]=="nucleic"]
    if na:
        residues = list(dict.fromkeys(tuple(r["atom"][:3]) for r in na))
        backbone = set()
        for left,right in zip(residues,residues[1:]):
            if left[0]==right[0]:
                backbone.add(frozenset((index[(*left,"O3'")],index[(*right,"P")])))
        if not backbone <= bonds:
            raise ValueError(f"Native nucleic acid backbone lost {len(backbone-bonds)} phosphodiester bonds")
        for r in na:
            i = index[tuple(r["atom"])]
            chemistry = "DNA" if r["resname"].startswith("D") else "RNA"
            if not array.is_polymer[i] or chemistry not in array.chem_comp_type[i].upper():
                raise ValueError(f"Native nucleic acid was reclassified: {r['atom']}")
        report.update(nucleic_atoms=len(na),nucleic_backbone_bonds=len(backbone))
    if context is not None:
        mapped = {tuple(r["atom"]):r for r in rows}
        ligand_atoms = {tuple(a) for a in context["ligand_atoms"]}
        deposited = {frozenset((index[tuple(a)],index[tuple(b)])) for a,b in context["ligand_bonds"]}
        intra = {edge for edge in bonds if all(tuple(ordered[i]) in ligand_atoms for i in edge)
                 and len({tuple(ordered[i][:3]) for i in edge})==1}
        if intra != deposited:
            raise ValueError(f"Native ligand topology differs: {len(deposited-intra)} missing, {len(intra-deposited)} extra edges")
        contacts = []
        for a,b in context["metal_contacts"]:
            i,j = index[tuple(a)],index[tuple(b)]
            reference = np.linalg.norm(np.subtract(mapped[tuple(a)]["xyz"],mapped[tuple(b)]["xyz"]))
            distance = np.linalg.norm(array.coord[i]-array.coord[j])
            if abs(reference-distance)>=1e-4:
                raise ValueError("Metal contact changed in native input")
            contacts.append({"pair":[a,b],"distance_A":float(distance),"native_bond":frozenset((i,j)) in bonds})
        report.update(ligand_bonds_checked=len(intra),metal_contacts=contacts)
    return ordered, report


def main():
    dry = sys.argv[1:2] == ["preflight"]
    root = Path(sys.argv[2]) if dry else Path(os.environ["DVBFIXER_RFD3_TRANSPORT_OUTPUT"]).parent
    rows = json.loads((root/"axis.json").read_text())
    context_path = root/"fixed-context-bonds.json"
    context = json.loads(context_path.read_text()) if context_path.exists() else None
    config = input_parsing.PrepareConfig
    load = input_parsing.inference_load_
    options = dict(remove_waters=False, convert_mse_to_met=False)
    def preserve(path, *, cif_parser_args=None):
        return load(path, cif_parser_args={**(cif_parser_args or {}), **options})
    def forbidden(*args, **kwargs):
        raise RuntimeError("Private offline run")
    socket.socket.connect = socket.socket.connect_ex = socket.create_connection = forbidden
    with patch.object(input_parsing, "PrepareConfig", lambda **kw: config(**{**kw, **options})), patch.object(input_parsing, "inference_load_", preserve):
        if dry:
            spec = json.loads((root/"input.json").read_text())["internal_only"]
            built = input_parsing.DesignInputSpecification(**spec).build()
            array = input_parsing.prepare_pipeline_input_from_atom_array(built)["atom_array"]
            _, report = verify(array, rows, context)
            (root/"preflight.json").write_text(json.dumps(report, indent=2))
            return
        from scripts import trace_free_gap_cohort as trace
        def capture(self, example):
            array = example["atom_array"]
            axis, report = verify(array, rows, context)
            trace.save("source-axis.json", axis)
            trace.save("context-check.json", report)
            arrays = {k: array.get_annotation(k).copy() for k in array.get_annotation_categories()}
            arrays.update(coord=array.coord.copy(), bonds=array.bonds.as_array())
            np.savez_compressed(trace.ROOT/"native-example.npz", **arrays)
            trace.STATE.update(example=arrays, declared_seeds=json.loads((root/"request.json").read_text())["seeds"])
            return trace.ASSEMBLE(self, example)
        trace.AADesignTrainer._assemble_network_inputs = capture
        trace.RFD3.forward = trace.traced
        if os.environ.get("DVBFIXER_PRIVATE_JUNCTION_LRD") == "1":
            from local_junction import refine

            def with_junction(self, input, *args, **kwargs):
                result = trace.traced(self, input, *args, **kwargs)
                refine(self, input["f"], result["X_L"], trace.ROOT,
                       int(os.environ["DVBFIXER_RFD3_MODEL_SEED"]))
                return result
            trace.RFD3.forward = with_junction
        runpy.run_module("rfd3.cli",run_name="__main__")


if __name__ == "__main__":
    main()
