"""Adapter for the opt-in, checkout-backed chemical reconstruction engine."""

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS


def _arguments(args):
    if args.ff == ["1jst-deposited-atp"]:
        if (not args.keep_water or not args.keep_heterogens or args.atom_naming != "standard"
                or not args.heterogen_h or args.propka or args.protassign or args.ph != 7
                or args.single_gaps or args.occupied_component or args.free_c_end or args.observed_fragments
                or args.damaged_his_hip or args.mutate or args.rename or args.cap_termini or args.smiles
                or args.sulfate_prmtop or args.no_infer_conect or args.his_default != "HIE"
                or args.cys_ss_pka != 99.99):
            raise ValueError("1jst-deposited-atp requires --keep-water --no-propka --no-protassign, "
                             "pH 7 and unmodified standard input; uses fixed LEaP template states")
        if {name for name, _, _ in args.ccd} != {"ATP", "TPO", "MN"} or len(args.ccd) != 3:
            raise ValueError("1jst-deposited-atp requires pinned ATP, TPO and MN dictionaries")
        flags = ["--clean-conect"] if args.clean_conect else []
        for name, cif, digest in args.ccd:
            flags.extend(["--ccd", name, str(Path(cif).resolve(strict=True)), digest])
        return flags
    if (args.atom_naming != "standard" or not args.propka or not args.protassign
            or args.his_default != "HIE" or args.cys_ss_pka != 99.99
            or args.ff not in (["auto"], ["amber+glycam"]) or args.cap_termini or not args.heterogen_h):
        raise ValueError("chemical-reconstruction requires standard atom names, auto or amber+glycam, "
                         "the default PROPKA/Reduce settings, heterogen H and uncapped termini")
    if not args.keep_heterogens and (args.ccd or args.sulfate_prmtop):
        raise ValueError("cannot parameterize a ligand while stripping heterogens")
    if args.ff == ["amber+glycam"]:
        if (not args.ccd or args.sulfate_prmtop or args.single_gaps or args.occupied_component
                or args.free_c_end or args.observed_fragments or args.damaged_his_hip or args.mutate or args.rename or args.smiles
                or args.no_infer_conect):
            raise ValueError("amber+glycam requires pinned sugar CCDs and unmodified linked chemistry")
        flags = ["--ph", str(args.ph)]
        if args.keep_water:
            flags.append("--keep-water")
        if args.clean_conect:
            flags.append("--clean-conect")
        for name, cif, digest in args.ccd:
            flags.extend(["--ccd", name, str(Path(cif).resolve(strict=True)), digest])
        return flags
    states = sorted(CANONICAL_HEAVY_ATOMS.keys() - {"HIS"})
    if args.damaged_his_hip:
        states.append("HIP")
    flags = ["--sidechain-only", "--whole-protein-ph", str(args.ph), "--states", *states]
    flags.append("--keep-water" if args.keep_water else "--drop-water")
    if not args.keep_heterogens:
        flags.append("--strip-heterogens")
    if args.rename:
        flags.append("--standardize")
    if args.single_gaps:
        flags.append("--single-gaps")
    if args.observed_fragments:
        flags.append("--observed-fragments")
    if args.clean_conect:
        flags.append("--clean-conect")
    for spec in args.mutate:
        flags.extend(["--mutate", spec])
    for end in args.free_c_end:
        flags.extend(["--free-c-end", end])
    for site in args.occupied_component:
        flags.extend(["--occupied-component", site])
    if args.sulfate_prmtop:
        flags.extend(["--sulfate-prmtop", str(Path(args.sulfate_prmtop).resolve(strict=True))])
    if args.ccd:
        flags.extend(["--parametrize-ligands", "--local-terminal"])
    for name, cif, digest in args.ccd:
        flags.extend(["--ccd", name, str(Path(cif).resolve(strict=True)), digest])
    return flags


def _publish(source, target):
    """Make a complete file visible without replacing another run's output."""
    with tempfile.NamedTemporaryFile(dir=target.parent) as staged:
        with source.open("rb") as inp:
            shutil.copyfileobj(inp, staged)
        staged.flush()
        os.link(staged.name, target)


def run(args, input_path, output_path, dat_path):
    try:
        flags = _arguments(args)
        configured = os.environ.get("DVBFIXER_RECONSTRUCTION_ROOT")
        module = Path(__file__).resolve()
        root = Path(configured) if configured else module.parents[3]
        if not configured and root / "src/dvbfixer/prepare/reconstruction.py" != module:
            raise ValueError("wheel installation: set DVBFIXER_RECONSTRUCTION_ROOT to the "
                             "absolute path of a matching trusted dvbfixer source checkout")
        if not root.is_absolute() or not (root / "scripts/reconstruct_missing_atoms.py").is_file():
            raise ValueError("set DVBFIXER_RECONSTRUCTION_ROOT to the absolute path of a matching "
                             "trusted dvbfixer source checkout (including its CCD fixtures and FF)")
        outputs = [(dat_path, "output.dat")]
        runner = "reconstruct_missing_atoms"
        if args.ff == ["amber+glycam"]:
            runner = "chemical_reconstruction_glycam"
            outputs.append((output_path.with_suffix(".templates.json"), "templates.json"))
        elif args.ff == ["1jst-deposited-atp"]:
            runner = "chemical_reconstruction_jst"
            outputs.extend([(output_path.with_suffix(".prmtop"), "system.prmtop"),
                            (output_path.with_suffix(".index-to-serial.json"), "index-to-serial.json")])
        outputs.append((output_path, "output.pdb"))
        if len({p.resolve() for p, _ in outputs}) != len(outputs) or any(
            os.path.lexists(p) for p, _ in outputs
        ):
            raise ValueError("chemical-reconstruction needs distinct, new output paths")
        # Reserve one run per output. A failed/interrupted run is evidence, never reused.
        work = Path(tempfile.mkdtemp(prefix=output_path.name + ".reconstruction-", dir=output_path.parent))
        stage = work.resolve() / "run"
        print(f"Chemical reconstruction evidence: {stage}", flush=True)
        if args.altloc_policy:
            from dvbfixer.altloc_selection import select_altlocs

            with input_path.open("rb") as stream:
                raw = stream.read(16 * 1024 * 1024 + 1)
            if len(raw) > 16 * 1024 * 1024:
                raise ValueError("input exceeds reconstruction limit")
            selected, selection = select_altlocs(raw.decode("ascii"), source_sha256=hashlib.sha256(raw).hexdigest(),
                                                 policy=args.altloc_policy)
            (work / "altloc-selection.json").write_text(json.dumps(selection, indent=2))
            if selected is None:
                raise ValueError("unresolved alternate states; see altloc-selection.json")
            if selected.encode("ascii") != raw:
                if input_path.with_suffix(".dat").exists():
                    raise ValueError("alternate selection changes a structure with pre-existing .dat ownership")
                input_path = work / "selected.pdb"
                input_path.write_bytes(selected.encode("ascii"))
        # Only the operator-selected checkout is importable as the runner. Do not
        # discover Python code from the input directory or the caller's PYTHONPATH.
        bootstrap = ("import runpy,sys; root=sys.argv.pop(1); "
                     "sys.path[:0]=[root,root+'/src']; "
                     f"runpy.run_module('scripts.{runner}',run_name='__main__')")
        result = subprocess.run([sys.executable, "-I", "-c", bootstrap, str(root),
                                 str(input_path.resolve()), str(stage), *flags], cwd=root)
        decision = json.loads((stage / "decision.json").read_text())
        if result.returncode or decision["status"] != "accepted":
            raise ValueError(decision.get("reason", "runner failed whole-system validation"))
        bundle = stage / "accepted"
        # The PDB is the completion signal; publish its associated ownership first.
        published = []
        try:
            for path, name in outputs:
                _publish(bundle / name, path)
                published.append(path)
        except BaseException:
            for path in reversed(published):
                path.unlink()
            raise
        print(f"Saved prepared structure: {output_path}\nSaved restraint data: {dat_path}")
        for path, _ in outputs[1:-1]:
            print(f"Saved system input: {path}")
    except (OSError, ValueError) as exc:
        raise SystemExit(f"ERROR: chemical-reconstruction: {exc}") from exc
