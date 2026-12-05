"""Explicit pre-repair edits; preserve atom serials and surviving coordinates."""

from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.diagnose._common import is_water
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.variants import ALL_VARIANTS
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.pdb_component_reconstruction import _component_ref, _external_links
from dvbfixer.pdbutils.sequence_evidence import observed_peptide_continuity
from dvbfixer.prepare.mutations import apply_deletions_to_pdb_text, parse_mutations
from dvbfixer.renumber import _align_residues_to_reference, parse_seqres
from dvbfixer.terminal_caps import CAP_RESNAMES


def edit_source(source, mutations, standardize, strip, keep_water, upstream, *, drop_water=False):
    from pdbfixer.pdbfixer import dnaResidues, rnaResidues, substitutions

    lines, atoms = _parse_source(source)
    groups = {}
    for a in atoms:
        groups.setdefault((a.chain_id, a.sequence_number, a.insertion_code), []).append(a)
    try:
        requested, variants, deletions = parse_mutations(mutations)
    except SystemExit as exc:
        raise ValueError("invalid private --mutate selection") from exc
    removed_sites = {(c, str(n), i.strip()) for c, n, i in deletions}
    if not removed_sites <= groups.keys():
        raise ValueError("absent mutation deletion target")
    changes = {}
    parents = {}
    if standardize:
        for line in lines:
            if not line.startswith("MODRES"):
                continue
            k = (line[16], line[18:22].strip(), line[22].strip())
            if k not in groups:
                continue
            old, parent = line[12:15].strip(), line[24:27].strip()
            if (
                old != groups[k][0].residue_name
                or not parent
                or parents.setdefault(k, parent) != parent
            ):
                raise ValueError(f"conflicting MODRES at {k}")
    for chain, selections in requested.items():
        for number, name in selections:
            k = (chain, number, "")
            if k not in groups or name not in CANONICAL_HEAVY_ATOMS or k in changes:
                raise ValueError(
                    f"absent, duplicate or noncanonical substitution {chain}:{number}:{name}"
                )
            changes[k] = name
    polymer = (
        set(CANONICAL_HEAVY_ATOMS)
        | ALL_VARIANTS
        | CAP_RESNAMES
        | set(dnaResidues + rnaResidues)
        | {"NLN", "OLS", "OLT"}
    )
    deleted, dropped, rename = set(removed_sites), set(), {}
    cleanup_sites = []
    for k, group in groups.items():
        old = group[0].residue_name
        if k in removed_sites:
            continue
        parent = parents.get(k, substitutions.get(old))
        if standardize and old not in polymer and parent in CANONICAL_HEAVY_ATOMS:
            changes.setdefault(k, parent)
        target = changes.get(k)
        if target and target != old:
            if (
                not {"N", "CA", "C", "O"} <= {a.name for a in group}
                or len({_component_ref(a) for a in group}) != 1
                or any(
                    a.alternate_location or float(lines[a.line_index][54:60]) != 1 for a in group
                )
            ):
                raise ValueError(f"mutation requires an unambiguous peptide backbone at {k}")
            # Keep the peptide frame. A common beta carbon can also stay,
            # except for noncanonical chemistry with uncertain chirality.
            keep = {"N", "CA", "C", "O", "OXT"}
            if old in CANONICAL_HEAVY_ATOMS and target != "GLY":
                keep.add("CB")
            if any(
                link.component_atom.name not in keep
                for link in _external_links(lines, atoms, group)
            ) or any(
                line.startswith("SSBOND")
                and k
                in (
                    (line[15], line[17:21].strip(), line[21].strip()),
                    (line[29], line[31:35].strip(), line[35].strip()),
                )
                for line in lines
            ):
                if not any(
                    k == (c, n, "") for c, selections in requested.items() for n, _ in selections
                ):
                    raise ValueError(f"standardization removes a covalent anchor at {k}")
                cleanup_sites.append((k[0], int(k[1]), k[2] or " ", old, target))
            dropped.update(a.serial for a in group if a.name not in keep)
            rename[k] = target
        elif (
            (strip or (drop_water and is_water(old)))
            and all(a.record == "HETATM" for a in group)
            and old not in polymer
            and old not in substitutions
        ):
            if keep_water and is_water(old):
                continue
            deleted.add(k)
            dropped.update(a.serial for a in group)
    removed_links, removal_metadata = set(), []
    if deletions or cleanup_sites:
        # Use the same glycan/disulfide/deletion policy as legacy. Transport
        # only its atom/link decisions; rewrite CONECT from the original serials.
        with TemporaryDirectory() as tmp:
            original = Path(tmp) / "source.pdb"
            original.write_bytes(source)
            projected, removal_metadata = apply_deletions_to_pdb_text(
                original, deletions, substitution_cleanups=cleanup_sites
            )
            try:
                clean_lines, clean_atoms = _parse_source(Path(projected).read_bytes())
            finally:
                if Path(projected) != original:
                    Path(projected).unlink(missing_ok=True)
        kept = {a.serial: a for a in clean_atoms}
        dropped.update(a.serial for a in atoms if a.serial not in kept)
        deleted.update(k for k, g in groups.items() if not any(a.serial in kept for a in g))
        removed_links = {l for l in lines if l.startswith(("LINK", "SSBOND"))} - set(clean_lines)
        for k, g in groups.items():
            if g[0].serial in kept and g[0].residue_name != kept[g[0].serial].residue_name:
                rename[k] = kept[g[0].serial].residue_name
    if not deleted and not rename and not variants:
        return source, upstream, {}, set()
    seq_changes = {}
    for chain, seq in parse_seqres(lines).items():
        if not any(k[0] == chain for k in rename):
            continue
        members = [
            (k, g[0].residue_name)
            for k, g in groups.items()
            if k[0] == chain
            and (
                k in rename or g[0].record == "ATOM  " or g[0].residue_name in CANONICAL_HEAVY_ATOMS
            )
        ]
        observed = [(int(k[1]), k[2], parents.get(k, substitutions.get(n, n))) for k, n in members]
        seq_parents = dict(substitutions)
        annotated = {}
        for k, n in members:
            if k in parents:
                annotated.setdefault(n, set()).add(parents[k])
        seq_parents.update(
            {n: next(iter(ps)) if len(ps) == 1 else "UNK" for n, ps in annotated.items()}
        )
        continuity = observed_peptide_continuity(lines, chain, [(n, i) for n, i, _ in observed])
        protein, alignment = _align_residues_to_reference(
            observed, [seq_parents.get(n, n) for n in seq], continuity
        )
        if (
            not alignment
            or alignment.ambiguous
            or alignment.substitutions
            or len(protein) != len(members)
        ):
            raise ValueError(f"cannot place substitutions unambiguously in SEQRES chain {chain}")
        for (k, _), pos in zip(members, alignment.positions, strict=True):
            if k in rename:
                seq_changes[chain, pos] = rename[k]

    def residue_at(line, col):
        return line[col : col + 1], line[col + 1 : col + 5].strip(), line[col + 5 : col + 6].strip()

    deleted_names = {groups[k][0].residue_name for k in deleted | rename.keys()} - {
        g[0].residue_name for k, g in groups.items() if k not in deleted and k not in rename
    }
    obsolete_sites = {
        l[11:14]
        for l in lines
        if l.startswith("SITE") and any(residue_at(l, c) in deleted for c in (22, 33, 44, 55))
    }
    output = []
    for line in lines:
        rec = line[:6].strip()
        if line in removed_links:
            continue
        if rec in {"ATOM", "HETATM", "ANISOU", "SIGATM", "SIGUIJ", "TER"}:
            if rec != "TER" and int(line[6:11]) in dropped:
                continue
            k = residue_at(line, 21)
            if k in deleted:
                continue
            if k in rename:
                line = line[:17] + rename[k] + line[20:]
                if rec == "HETATM":
                    line = "ATOM  " + line[6:]
        elif rec == "CONECT":
            serials = [int(line[j : j + 5]) for j in range(6, len(line.rstrip()), 5)]
            kept = [v for v in serials if v not in dropped]
            if serials[0] in dropped or len(kept) < 2:
                continue
            if kept != serials:
                line = "CONECT" + "".join(f"{n:5d}" for n in kept) + "\n"
        elif rec == "LINK":
            if residue_at(line, 21) in deleted or residue_at(line, 51) in deleted:
                continue
            for col in (21, 51):
                k = residue_at(line, col)
                if k in rename:
                    line = line[: col - 4] + rename[k] + line[col - 1 :]
        elif rec == "MODRES" and (line[16], line[18:22].strip(), line[22].strip()) in rename:
            continue
        elif (
            rec == "HET"
            and (line[12], line[13:17].strip(), line[17].strip()) in deleted | rename.keys()
        ):
            continue
        elif (
            rec in {"HETNAM", "HETSYN", "FORMUL"}
            and (line[12:15] if rec == "FORMUL" else line[11:14]).strip() in deleted_names
        ):
            continue
        elif rec == "SITE" and line[11:14] in obsolete_sites:
            continue
        elif rec == "SEQRES" and seq_changes:
            start = (int(line[7:10]) - 1) * 13
            for j in range(len(line[19:].split())):
                replacement = seq_changes.get((line[11], start + j))
                if replacement:
                    col = 19 + j * 4
                    line = line[:col] + replacement + line[col + 3 :]
        # Standard PDB headers with residue names separate from their keys.
        fields = {
            "HELIX": ((15, 19, 21), (27, 31, 33)),
            "SHEET": ((17, 21, 22), (28, 32, 33), (45, 49, 50), (60, 64, 65)),
            "SITE": tuple((c - 4, c, c + 1) for c in (22, 33, 44, 55)),
            "CISPEP": ((11, 15, 17), (25, 29, 31)),
        }
        for col, ch, num in fields.get(rec, ()):
            k = line[ch : ch + 1], line[num : num + 4].strip(), line[num + 4 : num + 5].strip()
            if k in rename:
                line = line[:col] + rename[k] + line[col + 3 :]
        output.append(line)
    for i, line in enumerate(output):
        if line.startswith("MASTER"):
            kinds = [row[:6].strip() for row in output]
            counts = [
                kinds.count(n) for n in ("REMARK", "", "HET", "HELIX", "SHEET", "TURN", "SITE")
            ]
            counts[1] = 0
            counts.extend(
                [
                    sum(n.startswith(("ORIGX", "SCALE", "MTRIX")) for n in kinds),
                    kinds.count("ATOM") + kinds.count("HETATM"),
                    kinds.count("TER"),
                    kinds.count("CONECT"),
                    kinds.count("SEQRES"),
                ]
            )
            output[i] = "MASTER    " + "".join(f"{n:5d}" for n in counts) + "\n"
    edited = "".join(output).encode("ascii")
    if upstream is not None or removal_metadata or variants:
        upstream = upstream or DatRecord()
        kept_atoms = {
            (a.chain_id, a.sequence_number, a.insertion_code, a.name): a
            for a in _parse_source(edited)[1]
        }
        retained = []
        for entry in upstream.added_atoms:
            a = kept_atoms.get(
                (entry["chain"], entry["resid"], entry["icode"].strip(), entry["atom"])
            )
            if a is not None:
                retained.append({**entry, "resname": a.residue_name})
        overrides = {}
        for label, v in (upstream.variant_overrides or {}).items():
            parts = label.split(":")
            if tuple((parts + [""])[:3]) not in deleted | rename.keys():
                overrides[label] = v
        overrides.update(
            {f"{chain}:{number}:": variant for (chain, number), variant in variants.items()}
        )
        upstream = replace(
            upstream,
            added_atoms=[],
            residue_summary={},
            variant_overrides=overrides or None,
            removed_residues=(list(upstream.removed_residues or []) + removal_metadata) or None,
        )
        upstream.merge(DatRecord(added_atoms=retained))
    edits = dict(
        substitutions=[
            dict(site=k, old=groups[k][0].residue_name, new=n) for k, n in rename.items()
        ],
        stripped_residues=[dict(site=k, name=groups[k][0].residue_name) for k in sorted(deleted)],
        discarded_serials=sorted(dropped),
        requested_variants={f"{c}:{n}:": v for (c, n), v in variants.items()},
    )
    return edited, upstream, edits, set(rename.values())
