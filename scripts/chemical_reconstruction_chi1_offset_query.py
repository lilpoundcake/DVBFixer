"""Local research query: return only a within-family choice, never library tables."""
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
        raise ValueError("unexpected research revision")
    pyrosetta.init(FLAGS)
    manager = RotamerLibrary.get_instance()
    if not manager.decide_read_from_binary():
        raise ValueError("installed research binary required")
    raw = source.read_bytes()
    answers = {}
    for key, row in json.loads(raw).items():
        name = row["residue"]
        if name not in {"TRP","PHE","TYR"}:
            raise ValueError("unexpected residue")
        residue = ChemicalManager.get_instance().residue_type_set("fa_standard").name_map(name)
        if [residue.atom_name(i).strip() for i in residue.chi_atoms(1)] != ["N","CA","CB","CG"]:
            raise ValueError("chi convention mismatch")
        lib = manager.get_library_by_aa(aa_from_name(name))
        original,local = row["original"],row["local"]
        well = int(lib.bin_rotameric_chi(original,1))
        if int(lib.bin_rotameric_chi(local,1)) != well:
            answers[key] = "original"
            continue
        bb = fixedsizearray1_double_5UL_t()
        bb[1],bb[2] = row["backbone"]
        angles = [(s.probability(),math.radians(s.chi_mean()[1])) for s in lib.get_all_rotamer_samples(bb)
                  if int(s.rot_well()[1])==well and s.probability()>0]
        x = math.fsum(p*math.cos(a) for p,a in angles)
        y = math.fsum(p*math.sin(a) for p,a in angles)
        if not math.isfinite(math.hypot(x,y)) or math.hypot(x,y)==0:
            raise ValueError("undefined family direction")
        centre = math.degrees(math.atan2(y,x))
        answers[key] = "local" if abs(math.remainder(local-centre,360)) < abs(math.remainder(original-centre,360)) else "original"
    write(output,dict(input_sha256=sha(raw),binary_sha256=sha(Path(manager.get_binary_name()).read_bytes()),
                      revision=REVISION,choices=answers))


if __name__ == "__main__":
    query(Path(sys.argv[1]),Path(sys.argv[2]))
