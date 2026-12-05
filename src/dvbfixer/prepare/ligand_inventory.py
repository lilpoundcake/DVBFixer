"""Read back named ligand heavy atoms; no bond or force-field inference."""
from collections import Counter, defaultdict
from pathlib import Path

from dvbfixer.ccd import load_ccd_component
from dvbfixer.ffutils import PROTEIN_RESIDUES, SOLVENT_IONS


def _inventory(path, selected):
    sites = defaultdict(Counter)
    ambiguous = set()
    previous = None
    with path.open() as stream:
        for line in stream:
            if line.startswith(("TER", "MODEL ", "ENDMDL")):
                previous = None
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            name = line[17:20].strip()
            if name not in selected and (
                not line.startswith("HETATM") or name in PROTEIN_RESIDUES or name in SOLVENT_IONS
            ):
                previous = None
                continue
            site = (name, line[21:22], line[22:26].strip(), line[26:27].strip())
            if site != previous and site in sites:
                ambiguous.add(site)
            previous = site
            atom, element = line[12:16].strip(), line[76:78].strip().upper()
            if element in {"H", "D"}:
                continue
            if line[16:17].strip() or not element:
                ambiguous.add(site)
            sites[site][atom, element] += 1
    return sites, ambiguous


def load_inventory_authorities(source, declarations):
    authorities = {}
    for name, cif, digest in declarations:
        if name in authorities:
            raise ValueError(f"duplicate --ccd declaration: {name}")
        authorities[name] = load_ccd_component(Path(cif), name, expected_sha256=digest)
    sites, ambiguous = _inventory(source, authorities)
    unused = authorities.keys() - {site[0] for site in sites}
    if unused:
        raise ValueError(f"unused CCD declarations: {', '.join(sorted(unused))}")
    return authorities, sites, ambiguous


def report_inventory(output, authorities, original, ambiguous_input):
    if not original:
        return
    final, ambiguous_output = _inventory(output, authorities)
    unverified = set()
    for site, observed in original.items():
        name, chain, number, ic = site
        if name not in authorities:
            unverified.add(name)
            continue
        label = f"{chain.strip() or '_'}/{name}{number}{ic}"
        component = authorities[name]
        atoms = final.get(site, Counter())
        expected = Counter((a.name, a.element.upper()) for a in component.heavy_atoms if a.element != "D")
        if not atoms:
            print(f"WARNING: {label}: no matching output residue; CCD inventory unverified")
        elif site in ambiguous_input or site in ambiguous_output or component.ambiguous or any(
            n > 1 for n in atoms.values()
        ) or any(n > 1 for n in observed.values()):
            print(f"WARNING: {label}: ambiguous atom identity; CCD inventory unverified")
        elif atoms != expected:
            missing = sorted(a for a, _ in (expected - atoms).elements())
            extra = sorted(a for a, _ in (atoms - expected).elements())
            print(f"WARNING: {label}: heavy inventory differs from CCD: missing={missing}, extra={extra}")
        else:
            print(f"  [ligand] {label}: all {len(expected)} named CCD heavy atoms present")
    if unverified:
        print(f"  [ligand] Heavy-atom completeness unverified (no CCD): {', '.join(sorted(unverified))}")
    print("  [ligand] Ligand graph and whole-system force-field readiness not validated by this inventory.")
