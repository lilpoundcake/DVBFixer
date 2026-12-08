"""Adapter for the opt-in, checkout-backed chemical reconstruction engine."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS


def _arguments(args):
    if (args.atom_naming != "standard" or not args.propka or not args.protassign
            or args.his_default != "HIE" or args.cys_ss_pka != 99.99
            or args.ff != ["auto"] or args.cap_termini or not args.heterogen_h):
        raise ValueError("chemical-reconstruction requires standard atom names, ff19SB (auto), "
                         "the default PROPKA/Reduce settings, heterogen H and uncapped termini")
    if not args.keep_heterogens and (args.ccd or args.sulfate_prmtop):
        raise ValueError("cannot parameterize a ligand while stripping heterogens")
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
        if output_path.resolve() == dat_path.resolve() or any(
            os.path.lexists(p) for p in (output_path, dat_path)
        ):
            raise ValueError("chemical-reconstruction needs two distinct, new PDB and .dat output paths")
        # Reserve one run per output. A failed/interrupted run is evidence, never reused.
        work = Path(tempfile.mkdtemp(prefix=output_path.name + ".reconstruction-", dir=output_path.parent))
        stage = work.resolve() / "run"
        print(f"Chemical reconstruction evidence: {stage}", flush=True)
        # Only the operator-selected checkout is importable as the runner. Do not
        # discover Python code from the input directory or the caller's PYTHONPATH.
        bootstrap = ("import runpy,sys; root=sys.argv.pop(1); "
                     "sys.path[:0]=[root,root+'/src']; "
                     "runpy.run_module('scripts.reconstruct_missing_atoms',run_name='__main__')")
        result = subprocess.run([sys.executable, "-I", "-c", bootstrap, str(root),
                                 str(input_path.resolve()), str(stage), *flags], cwd=root)
        decision = json.loads((stage / "decision.json").read_text())
        if result.returncode or decision["status"] != "accepted":
            raise ValueError(decision.get("reason", "runner failed whole-system validation"))
        bundle = stage / "accepted"
        # The PDB is the completion signal; publish its associated ownership first.
        _publish(bundle / "output.dat", dat_path)
        try:
            _publish(bundle / "output.pdb", output_path)
        except BaseException:
            dat_path.unlink()
            raise
        print(f"Saved prepared structure: {output_path}\nSaved restraint data: {dat_path}")
    except (OSError, ValueError) as exc:
        raise SystemExit(f"ERROR: chemical-reconstruction: {exc}") from exc
