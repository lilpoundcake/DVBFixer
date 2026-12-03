"""Return only candidate bin order for local research on TRP χ2."""
import json
import math
import sys
from pathlib import Path

from scripts.research_dunbrack_prior import FLAGS, REVISION, sha, write


def query(source, output):
    import pyrosetta
    from pyrosetta.rosetta.core.chemical import ChemicalManager, aa_from_name
    from pyrosetta.rosetta.core.pack.dunbrack import RotamerLibrary
    from pyrosetta.rosetta.utility import fixedsizearray1_double_5UL_t

    if REVISION not in pyrosetta.version():
        raise ValueError("unexpected installed research revision")
    pyrosetta.init(FLAGS)
    manager = RotamerLibrary.get_instance()
    if not manager.decide_read_from_binary():
        raise ValueError("expected installed library binary")
    rt = ChemicalManager.get_instance().residue_type_set("fa_standard").name_map("TRP")
    lib = manager.get_library_by_aa(aa_from_name("TRP"))
    if [rt.atom_name(i).strip() for i in rt.chi_atoms(2)] != ["CA","CB","CG","CD1"]:
        raise ValueError("TRP χ2 definition mismatch")
    raw = source.read_bytes()
    orders = {}
    for key,row in json.loads(raw).items():
        bb = fixedsizearray1_double_5UL_t()
        bb[1],bb[2] = row["backbone"]
        family = int(lib.bin_rotameric_chi(math.remainder(row["chi1"],360),1))
        samples = [s for s in lib.get_all_rotamer_samples(bb) if int(s.rot_well()[1])==family]
        masses = [s.probability() for s in samples]
        if not masses or not all(math.isfinite(p) and p>=0 for p in masses) or sum(masses)<=0:
            raise ValueError("unusable sample probabilities")
        order = {}
        for n,chi in row["chi2"].items():
            hits = [s for s in samples if (chi-s.nrchi_lower_boundary())%360 <
                    (s.nrchi_upper_boundary()-s.nrchi_lower_boundary())%360]
            if len(hits)!=1:
                raise ValueError("ambiguous or missing semi-rotameric interval")
            order[n] = sum(p>hits[0].probability() for p in masses)
        orders[key] = order
    write(output,dict(input_sha256=sha(raw),binary_sha256=sha(Path(manager.get_binary_name()).read_bytes()),
                      revision=REVISION,order=orders))


if __name__ == "__main__":
    query(Path(sys.argv[1]),Path(sys.argv[2]))
