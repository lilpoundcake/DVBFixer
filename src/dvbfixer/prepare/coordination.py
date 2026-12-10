"""Transport deposited metal LINK metadata through legacy PDB serialization."""

from collections import defaultdict
from pathlib import Path

from dvbfixer.ffutils.variants import VARIANT_TO_PARENT
from dvbfixer.parametrize import _METAL_ELEMENTS


def _index(lines):
    sites = defaultdict(list)
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            sites[line[21:27], line[12:16].strip()].append(line)
    return sites


def metal_links(path: Path):
    lines = path.read_text().splitlines()
    links = [line for line in lines if line.startswith("LINK  ")]
    if not links:
        return []
    sites = _index(lines)
    retained = []
    for line in links:
        pair = [sites[line[i + 21 : i + 27], line[i + 12 : i + 16].strip()] for i in (0, 30)]
        if not any(a[76:78].strip().upper() in _METAL_ELEMENTS for group in pair for a in group):
            continue
        if (
            any(len(group) != 1 for group in pair)
            or len(line) < 72
            or any(line[start : start + 6].strip() not in ("", "1555") for start in (59, 66))
            or any(
                line[i + 16 : i + 20] != group[0][16:20] or line[i + 16] != " "
                for i, group in zip((0, 30), pair, strict=True)
            )
        ):
            print(
                f"WARNING: ambiguous or symmetry-related metal LINK not transferred: {line.rstrip()}"
            )
            continue
        retained.append((line, [group[0] for group in pair]))
    return retained


def restore_metal_links(path: Path, links):
    if not links:
        return
    lines = path.read_text().splitlines(keepends=True)
    sites = _index(lines)
    restored = []
    for line, endpoints in links:
        for offset, original in zip((0, 30), endpoints, strict=True):
            hits = sites[original[21:27], original[12:16].strip()]
            if len(hits) != 1:
                break
            atom = hits[0]
            old, new = original[17:20].strip(), atom[17:20].strip()
            if (
                VARIANT_TO_PARENT.get(old, old) != VARIANT_TO_PARENT.get(new, new)
                or atom[76:78].strip().upper() != original[76:78].strip().upper()
                or atom[30:54] != original[30:54]
                or atom[16] != " "
            ):
                break
            line = line[: offset + 12] + atom[12:20] + line[offset + 20 :]
        else:
            restored.append(line + "\n")
            continue
        print(f"WARNING: metal LINK endpoint removed, changed or ambiguous: {line.rstrip()}")
    if restored:
        index = next(i for i, line in enumerate(lines) if line.startswith(("ATOM  ", "HETATM")))
        lines[index:index] = restored
        path.write_text("".join(lines))


def restore_shared_links(path, source, before, after, *, keep_water, keep_heterogens):
    """Transport surviving LINK/SSBOND records and verify the published endpoints."""
    from openmm.app import PDBFile

    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
    from dvbfixer.ffutils import PROTEIN_RESIDUES
    from dvbfixer.protein_completion.links import parse_declared_links

    declarations = [line for line in Path(source).read_text().splitlines(True)
                    if line.startswith(("LINK  ", "SSBOND"))]
    if not declarations:
        return
    lines = path.read_text().splitlines(True)
    records = _index(lines)
    names = {identity[:4]: after[marker] for marker, identity in before.items()}
    pdb = PDBFile(str(path))

    def key(atom):
        r = atom.residue
        return r.chain.id, r.id, r.insertionCode.strip(), atom.name

    bonds = {frozenset((key(a), key(b))) for a, b in pdb.topology.bonds()}
    elements = {key(a): a.element.symbol.upper() for a in pdb.topology.atoms()}
    validation = []
    restored = []
    for line in declarations:
        if line.startswith("SSBOND"):
            ends = [(line[ch], line[num:num+4].strip(), line[ic].strip(), "SG", "CYS")
                    for ch, num, ic in ((15, 17, 21), (29, 31, 35))]
        else:
            if line[16].strip() or line[46].strip():
                raise ValueError("LINK altloc requires explicit selection")
            ends = [(line[i+21], line[i+22:i+26].strip(), line[i+26].strip(),
                     line[i+12:i+16].strip(), line[i+17:i+20].strip()) for i in (0, 30)]
        if any((res == "HOH" and not keep_water) or
               (res not in PROTEIN_RESIDUES and res != "HOH" and not keep_heterogens)
               for *_, res in ends):
            continue
        canonical = line
        for i, (*site_atom, res) in enumerate(ends):
            identity = tuple(site_atom)
            published = names.get(identity)
            if published is None or VARIANT_TO_PARENT.get(published[4], published[4]) != VARIANT_TO_PARENT.get(res, res):
                raise ValueError(f"{identity}: declared endpoint lost or changed")
            if line.startswith("LINK"):
                offset = 30*i
                endpoint, = records[line[offset+21:offset+27], published[3]]
                field = (line[offset+12:offset+16] if published[3] == identity[3]
                         else endpoint[12:16])
                line = line[:offset+12] + field + " " + published[4].rjust(3) + line[offset+20:]
                canonical = (canonical[:offset+12] + field + " " +
                             VARIANT_TO_PARENT.get(res, res).rjust(3) + canonical[offset+20:])
        edge = frozenset(tuple(end[:4]) for end in ends)
        if edge not in bonds and not any(elements.get(k) in _METAL_ELEMENTS for k in edge):
            raise ValueError(f"{ends}: published topology lacks the declared bond")
        restored.append(line)
        validation.append(canonical)
    if not restored:
        return
    # SSBOND records require CYS even when the public naming scheme uses CYX.
    normalized = [l[:17] + VARIANT_TO_PARENT.get(l[17:20], l[17:20]) + l[20:]
                  for l in lines if l.startswith(("ATOM  ", "HETATM"))]
    _, atoms = _parse_source("".join(normalized).encode("ascii"))
    parse_declared_links(validation, atoms)
    i = next(i for i, l in enumerate(lines) if l.startswith(("ATOM  ", "HETATM")))
    lines[i:i] = restored
    path.write_text("".join(lines))
