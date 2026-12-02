"""Local research worker; receives backbone and candidate angles, not structures."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

from scripts.research_dunbrack_prior import FLAGS, REVISION, sha, write


def query(input_path, output):
    import pyrosetta
    from pyrosetta.rosetta.core.chemical import ChemicalManager, aa_from_name
    from pyrosetta.rosetta.core.pack.dunbrack import RotamerLibrary
    from pyrosetta.rosetta.utility import fixedsizearray1_double_5UL_t

    if REVISION not in pyrosetta.version():
        raise ValueError("unexpected installed research library revision")
    pyrosetta.init(FLAGS)
    manager = RotamerLibrary.get_instance()
    lib = manager.get_library_by_aa(aa_from_name("TRP"))
    rt = ChemicalManager.get_instance().residue_type_set("fa_standard").name_map("TRP")
    if [rt.atom_name(i).strip() for i in rt.chi_atoms(1)] != ["N","CA","CB","CG"] or lib.nchi() != 2:
        raise ValueError("TRP chi1 convention mismatch")
    if not manager.decide_read_from_binary():
        raise ValueError("expected installed library binary")
    binary_pin = sha(Path(manager.get_binary_name()).read_bytes())
    raw = input_path.read_bytes()
    result = {}
    for case, row in json.loads(raw).items():
        bb = fixedsizearray1_double_5UL_t()
        bb[1], bb[2] = row["backbone"]
        samples = list(lib.get_all_rotamer_samples(bb))
        groups = {}
        for sample in samples:
            p = sample.probability()
            if not math.isfinite(p) or p < 0:
                raise ValueError("invalid conditional probability")
            groups.setdefault(int(sample.rot_well()[1]), []).append(p)
        masses = {k:math.fsum(v) for k,v in groups.items()}
        if set(masses) != {1,2,3} or not math.isclose(sum(masses.values()), 1., abs_tol=1e-4):
            raise ValueError("incomplete TRP rotamer families")
        # Return only family order, sufficient for this ordinal selector.
        result[case] = {name:sum(m > masses[int(lib.bin_rotameric_chi(chi,1))] for m in masses.values())
                        for name,chi in row["chi1"].items()}
    write(output,dict(query_sha256=sha(raw), revision=REVISION, binary_sha256=binary_pin, order=result))


if __name__ == "__main__":
    query(Path(sys.argv[1]),Path(sys.argv[2]))
