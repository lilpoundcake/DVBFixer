"""Private deposited-assembly RFD3 input preparation for the natural-gap cohort."""
import hashlib
import string
from collections import defaultdict
from dataclasses import asdict, replace
from pathlib import Path

from scripts.mac_reconstruction_comparison import save, target_axis

from dvbfixer.altloc_selection import select_altlocs
from dvbfixer.biological_assembly import parse_biological_assemblies, render_biological_assembly
from dvbfixer.model.diffusion import observed_completion as completion
from dvbfixer.model.diffusion.contract import ArtifactReference
from dvbfixer.model.diffusion.input_geometry import assess_input_geometry
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.model.diffusion_cli import build_cli_diffusion_request
from dvbfixer.renumber import _AA3TO1, parse_seqres


def key(line):
    return line[21], line[22:26].strip(), line[26].strip(), line[12:16].strip()


def xyz(line):
    return [float(line[i:i+8]) for i in (30, 38, 46)]


def coordinates(lines):
    return [l for l in lines if l.startswith(("ATOM  ", "HETATM"))]


def endpoints(line):
    return key(line), (line[51], line[52:56].strip(), line[56].strip(), line[42:46].strip())


def prepare(source, root, *, extra_fixed_components=(), context_mode="coordinated",
            preparation_evidence=None):
    """Derive masks from SEQRES/coordinates; never consult a case identifier or saved proposal."""
    data = source.read_bytes()
    lines = data.decode().splitlines(True)
    assembly = parse_biological_assemblies(lines)["1"]
    text = "".join(render_biological_assembly(lines, assembly, list(string.ascii_uppercase)))
    (root/"assembly.pdb").write_text(text)
    selected, report = select_altlocs(text, source_sha256=hashlib.sha256(text.encode()).hexdigest())
    save(root/"altloc.json", report)
    if selected is None:
        raise ValueError("unresolved alternate states")
    lines = selected.splitlines(True)
    if context_mode not in ("coordinated", "full", "clean"):
        raise ValueError(f"Unknown context mode: {context_mode}")
    if context_mode == "clean":
        polymer_names = {n for names in parse_seqres(lines).values() for n in names}
        removed = [l for l in coordinates(lines) if l.startswith("HETATM") and l[17:20].strip() not in polymer_names]
        serials = {int(l[6:11]) for l in removed}
        keys = {key(l) for l in removed}
        clean = []
        for l in lines:
            if l.startswith(("ATOM  ","HETATM","ANISOU","SIGATM","SIGUIJ")) and int(l[6:11]) in serials:
                continue
            if l.startswith("LINK") and keys.intersection(endpoints(l)):
                continue
            if l.startswith("CONECT"):
                ns = [int(l[i:i+5]) for i in range(6,len(l.rstrip()),5) if l[i:i+5].strip()]
                kept = [v for v in ns if v not in serials]
                if ns[0] in serials or len(kept)<2:
                    continue
                if kept!=ns:
                    l = "CONECT"+"".join(f"{n:5d}" for n in kept)+"\n"
            clean.append(l)
        save(root/"removed-context.json", removed)
        lines = clean
    links = [l for l in lines if l.startswith("LINK")]
    local = [l for l in links if l[59:65].strip() == l[66:72].strip() == "1555"]
    water = set()
    for l in local:
        names = [l[17:20].strip(), l[47:50].strip()]
        if "HOH" in names and set(names) & {"CO", "ZN", "MG"}:
            water.add(endpoints(l)[names.index("HOH")][:3])
    exclude = set()
    zero = []
    for l in coordinates(lines):
        occ = float(l[54:60])
        if context_mode=="coordinated" and l[17:20] == "HOH" and key(l)[:3] not in water:
            exclude.add(int(l[6:11]))
        elif occ == 0 and l.startswith("ATOM  "):
            exclude.add(int(l[6:11]))
            zero.append(l)
        elif l.startswith("HETATM") and l[17:20].strip() not in {"CO","ZN","SO4","GDP","MSE","HOH",*extra_fixed_components}:
            raise ValueError(f"unassessed heterogen: {l[17:20]}")
        elif not 0 < occ <= 1:
            raise ValueError("unsupported occupancy")
    retained = []
    for l in lines:
        if l.startswith(("ATOM  ","HETATM","ANISOU","SIGATM","SIGUIJ")) and int(l[6:11]) in exclude:
            continue
        if l.startswith("CONECT"):
            ns = [int(l[i:i+5]) for i in range(6,len(l.rstrip()),5) if l[i:i+5].strip()]
            if exclude.intersection(ns):
                raise ValueError("excluded atom has explicit CONECT")
        if not l.startswith("MASTER"):
            retained.append(l)
    # MSE's MET parent is used only for the sequence/placement service. Source
    # and model coordinates below retain the original SE atom and residue name.
    seq = parse_seqres(lines)
    nucleotides = {"DA","DC","DG","DT","DI","A","C","G","U","I"}
    na_chains = {c for c,names in seq.items() if names and set(names)<=nucleotides}
    targets = {c:"".join("M" if n=="MSE" else _AA3TO1[n] for n in names)
               for c,names in seq.items() if c not in na_chains}
    poly = []
    for l in retained:
        if l.startswith("SEQRES") and l[11] in na_chains:
            continue
        if l.startswith(("ATOM  ","HETATM","TER   ")) and l[21] in na_chains:
            continue
        if l.startswith(("ATOM  ","HETATM")) and l[76:78].strip() in {"H","D"}:
            continue
        if l.startswith("HETATM") and l[17:20]=="MSE":
            name = " SD " if l[12:16].strip()=="SE" else l[12:16]
            element = " S" if name==" SD " else l[76:78]
            poly.append("ATOM  "+l[6:12]+name+l[16]+"MET"+l[20:76]+element+l[78:])
        elif l.startswith(("ATOM  ","SEQRES","TER   ","END   ")):
            poly.append(l)
    src = root/"protein-placement.pdb"
    src.write_text("".join(poly))
    req = build_cli_diffusion_request(src,targets,seeds=(17,),profile="research-natural-full-context",no_terminal=True)
    b = src.read_bytes()
    missing = completion.missing_observed_atoms(req,b)
    additions = []
    if preparation_evidence is not None:
        import json
        from dvbfixer.model.diffusion.input_preparation import audit_composed_preparation
        evidence = Path(preparation_evidence)
        if (evidence/"request-before.json").read_text() != req.to_json():
            raise ValueError("Preparation evidence does not match the new request")
        req = type(req).from_json((evidence/"request-prepared.json").read_text())
        prepared_protein = (evidence/"prepared.pdb").read_bytes()
        audit_composed_preparation(req,b,prepared_protein,json.loads((evidence/"input-repair.json").read_text()))
        path = root/"protein-prepared.pdb"
        path.write_bytes(prepared_protein)
        req = replace(req,normalized_pdb=ArtifactReference(path.name,hashlib.sha256(prepared_protein).hexdigest()))
        updated_lines = {key(l):l for l in coordinates(prepared_protein.decode().splitlines(True))}
        original_lines = {key(l):l for l in coordinates(poly)}
        additions = [l for k,l in updated_lines.items() if k not in original_lines]
        moves = {k:l[30:54] for k,l in updated_lines.items() if k in original_lines and original_lines[k][30:54]!=l[30:54]}
        retained = [l[:30]+moves[key(l)]+l[54:] if l.startswith("ATOM  ") and key(l) in moves else l for l in retained]
    elif missing:
        completion._eligible(req,b,missing)
        additions = completion._rebuild(req,b,missing)
        for stage in ("raw","refined"):
            built = completion._insert(b,additions)
            path = root/f"template-{stage}.pdb"
            path.write_bytes(built)
            updated = replace(req, normalized_pdb=ArtifactReference(path.name,hashlib.sha256(built).hexdigest()),
                              fixed_atoms=(*req.fixed_atoms,*missing))
            findings = assess_input_geometry(updated,built)
            save(root/f"template-{stage}.json",[asdict(f) for f in findings])
            if not any(f.severity.value=="ERROR" for f in findings):
                req = updated
                break
            if stage=="refined":
                raise ValueError("remaining severe prepared protein geometry")
            additions, refinement = completion._refine_additions(req,b,built,missing)
            save(root/"template-refinement.json", refinement)
    (root/"request.json").write_text(req.to_json())
    # Assign new serials outside the original source range (including ligands).
    serial = max(int(l[6:11]) for l in coordinates(lines))
    byres = defaultdict(list)
    for l in additions:
        serial += 1
        byres[key(l)[:3]].append(l[:6]+f"{serial:5d}"+l[11:].rstrip()+"\n")
    last = {key(l)[:3]:i for i,l in enumerate(retained) if l.startswith(("ATOM  ","ANISOU"))}
    after = {last[k]:ls for k,ls in byres.items()}
    prepared = "".join(l+"".join(after.get(i,())) for i,l in enumerate(retained))
    (root/"prepared.pdb").write_text(prepared)
    source_rows = coordinates(prepared.splitlines(True))
    residues = defaultdict(list)
    context = defaultdict(list)
    na = defaultdict(dict)
    deposited_h = []
    for l in source_rows:
        if l[76:78].strip() in {"H","D"}:
            deposited_h.append(l)
            continue
        if l[21] in na_chains and l[17:20].strip() in nucleotides:
            na[l[21]].setdefault(key(l)[:3],[]).append(l)
            continue
        group = residues if l.startswith("ATOM  ") or l[17:20]=="MSE" else context
        group[key(l)[:3]].append(l)
    axis = target_axis(req)
    # RFD3 labels the assembled protein chains A, B, ... even when the
    # deposited assembly uses nonconsecutive IDs (e.g. A and C).
    reserved = set(axis) | na_chains | set(string.ascii_uppercase[:len(axis)+len(na)])
    alphabet = [c for c in string.ascii_uppercase+string.ascii_lowercase+string.digits if c not in reserved]
    shared = context_mode=="full" and len(context)>len(alphabet)
    if len(context)>len(alphabet) and not shared:
        raise ValueError("native ligand chain capacity exceeded")
    ligand_ids = []
    masks, rows, model_lines, contigs, serial_map, translated = {}, [], [], [], {}, {}
    def append_atom(l, native_chain, native_num, owner):
        k = key(l)
        rows.append(dict(atom=k,resname=l[17:20].strip(),element=l[76:78].strip(),owner=owner,
                         occupancy=float(l[54:60]),xyz=xyz(l),native_component=f"{native_chain}{native_num}",
                         native_chain=native_chain))
        translated[k[:3]] = native_chain, native_num
        if owner!="gap":
            serial_map[int(l[6:11])] = len(rows)
        model_lines.append(l[:6]+f"{len(rows):5d}"+l[11:21]+native_chain+f"{native_num:4d} "+l[27:])
    generated = defaultdict(list)
    for a in req.generated_atoms:
        generated[a.chain,a.residue_number,a.insertion_code].append(a.atom_name)
    template = {key(l) for l in additions}
    passthrough = []
    for target in req.target_sequences:
        c = target.chain
        rs = axis[c]
        nums = [int(v.residue_number) for v in rs]
        if min(nums)<1 or nums!=list(range(nums[0],nums[0]+len(nums))) or any(v.insertion_code for v in rs):
            nums = list(range(1,len(rs)+1))
        contigs.append(f"{c}{nums[0]}-{nums[-1]}")
        for letter,v,num in zip(target.sequence,rs,nums,strict=True):
            k = c,v.residue_number,v.insertion_code
            observed = residues.get(k,[])
            masks[f"{c}{num}"] = "ALL" if observed else ""
            if observed:
                for l in observed:
                    if key(l)[3]=="OXT":
                        if v!=rs[-1]:
                            raise ValueError("nonterminal OXT")
                        passthrough.append(key(l))
                        continue
                    owner = "template" if key(l) in template else "observed"
                    append_atom(("ATOM  "+l[6:]) if l[17:20]=="MSE" else l,c,num,owner)
            else:
                name = next(n for n in CANONICAL_HEAVY_ATOMS if _AA3TO1[n]==letter)
                if set(generated[k]) != set(CANONICAL_HEAVY_ATOMS[name]):
                    raise ValueError("incomplete generated residue")
                for atom in CANONICAL_HEAVY_ATOMS[name]:
                    l = (f"ATOM      0 {atom:4s} {name:3s} {c}{int(v.residue_number):4d}{v.insertion_code or ' '}   "
                         f"{0:8.3f}{0:8.3f}{0:8.3f}{1:6.2f}{0:6.2f}          {atom[0]:>2s}\n")
                    append_atom(l,c,num,"gap")
        model_lines.append("TER\n")
    for chain, by_residue in na.items():
        if [ls[0][17:20].strip() for ls in by_residue.values()] != list(seq[chain]):
            raise ValueError(f"Incomplete nucleic acid context on chain {chain}")
        contigs.append(f"{chain}1-{len(by_residue)}")
        for num,ls in enumerate(by_residue.values(),1):
            masks[f"{chain}{num}"] = "ALL"
            for l in ls:
                append_atom(l,chain,num,"nucleic")
        model_lines.append("TER\n")
    for pos,(k,records) in enumerate(context.items()):
        c = alphabet[0] if shared else alphabet[pos]
        num = pos+1 if shared else int(k[1])
        for l in records:
            append_atom(l,c,num,"context")
        ligand_ids.append(f"{c}{num}")
        masks[ligand_ids[-1]]="ALL"
        model_lines.append("TER\n")
    native_links = []
    for l in local:
        a,b = endpoints(l)
        ca,num_a = translated[a[:3]]
        cb,nb = translated[b[:3]]
        native_links.append(l[:21]+ca+f"{num_a:4d} "+l[27:51]+cb+f"{nb:4d} "+l[57:])
    source_serials = {int(l[6:11]):key(l) for l in source_rows}
    external = {frozenset(endpoints(l)) for l in links if l not in local}
    for l in retained:
        if l.startswith("CONECT"):
            ns = [int(l[i:i+5]) for i in range(6,len(l.rstrip()),5) if l[i:i+5].strip()]
            if ns[0] not in serial_map:
                continue
            others = [v for v in ns[1:] if v in serial_map and frozenset((source_serials[ns[0]],source_serials[v])) not in external]
            if others:
                model_lines.append("CONECT"+"".join(f"{serial_map[v]:5d}" for v in [ns[0],*others])+"\n")
    dest = root/"conditioning.pdb"
    dest.write_text("".join(native_links+model_lines)+"END\n")
    spec = dict(input=str(dest),contig=",/0,".join(contigs),select_fixed_atoms=masks,
                select_unfixed_sequence=False,plddt_enhanced=True,
                cif_parser_args=dict(remove_waters=False,convert_mse_to_met=False))
    if ligand_ids:
        spec["ligand"] = ",".join(ligand_ids)
        if shared:
            spec["allow_ligand_on_existing_chain"] = True
    save(root/"input.json",{"internal_only":spec})
    save(root/"axis.json",rows)
    save(root/"preparation.json",dict(source_sha256=hashlib.sha256(data).hexdigest(),
         selected_zero_records=zero,added_atoms=[asdict(a) for a in missing],
          generated_atoms=len(req.generated_atoms),retained_water=sum(records[0][17:20]=="HOH" for records in context.values()),
         excluded_water_residues=sorted({key(l)[:3] for l in coordinates(lines)
                                         if l[17:20]=="HOH" and int(l[6:11]) in exclude}),
          terminal_OXT_preserved_outside_native_axis=passthrough,
          fixed_nucleic_chains=sorted(na),deposited_hydrogens_outside_native_axis=[key(l) for l in deposited_h],
         crystal_image_links=[l for l in links if l not in local]))
