"""dvbfixer — unified CLI for PDB structure preparation tools."""

from __future__ import annotations

import sys
from importlib import import_module

from dvbfixer.command_registry import COMMAND_REGISTRY, get_command

COMMANDS: dict[str, str] = {command.name: command.description for command in COMMAND_REGISTRY}


def print_help() -> None:
    print("dvbfixer — PDB structure preparation tools\n")
    print("Usage: dvbfixer <command> [options]\n")
    print("Commands:")
    for cmd, desc in COMMANDS.items():
        print(f"  {cmd:<12s}  {desc}")
    print("\n  --version     Show version")
    print("  --log-file PATH  Append all output to PATH while retaining the terminal")
    print("  --timings        Show stage timings on stderr")
    print("  --timings-json PATH  Write stage timings to a new JSON file")
    print("\nBatch mode (runs a command independently on each structure;")
    print("continues after per-file failures by default):")
    print("  --input-dir DIR      Process every .pdb/.ent/.cif/.mmcif structure in DIR")
    print("  --output-dir DIR     Batch output directory")
    print("  --recursive          Include subdirectories")
    print("  --fail-fast          Stop after the first failed structure")
    print("  --batch-workers N    Local file workers (2–4 for POSIX diagnose/rename/puppet; default 1)")
    print("\nRun 'dvbfixer <command> --help' for command-specific options.")


def _diagnose_json_stdout(argv: list[str]) -> bool:
    """Select presentation only; the command parser still validates arguments.

    Honor equals syntax, argparse long-option abbreviations, last-value wins
    and the end-of-options delimiter without importing scientific parsers.
    """
    output_format: str | None = None
    for index, argument in enumerate(argv):
        if argument == "--":
            break
        option, separator, value = argument.partition("=")
        if option.startswith("--") and len(option) > 2 and "--format".startswith(option):
            output_format = (
                value if separator else (argv[index + 1] if index + 1 < len(argv) else None)
            )
    return output_format == "json"


def main() -> None:
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        print_help()
        sys.exit(0)

    if sys.argv[1] == "--version":
        from dvbfixer import __version__

        print(f"dvbfixer {__version__}")
        sys.exit(0)

    command = sys.argv[1]
    argv = sys.argv[2:]

    from dvbfixer.batch import extract_batch_options

    batch_options, argv = extract_batch_options(argv)

    if command not in COMMANDS:
        print(f"Unknown command: {command}\n", file=sys.stderr)
        print_help()
        sys.exit(1)

    from dvbfixer.runtime import run_header, tee_output
    from dvbfixer.timings import measure, stage

    informational = any(arg in ("-h", "--help") for arg in argv)
    if not informational and command in {"model", "homology", "zbs"} and any(
        arg.partition("=")[0] == "--modeller-workers"
        for arg in argv
    ):
        # POSIX spawn's process-wide resource tracker outlives tee_output.
        # Start it before redirecting stderr or the tee will never see EOF.
        import os

        if os.name == "posix":
            from multiprocessing import resource_tracker

            resource_tracker.ensure_running()
    with tee_output(
        None if informational else batch_options.log_file,
        # Wrapped help text can contain words such as "ERROR findings".
        structured_stdout=informational or (
            command == "diagnose" and not batch_options.input_dir and _diagnose_json_stdout(argv)
        ),
    ), measure(command, not informational and batch_options.timings,
               None if informational else batch_options.timings_json):
        with stage("import"):
            command_spec = get_command(command)
            cmd_main = import_module(command_spec.module).main

        def normalized_main(arguments: list[str]) -> object:
            with stage("execute"):
                if not command_spec.normalize_cif:
                    return cmd_main(arguments)
                from dvbfixer.structure_input import run_with_normalized_inputs

                return run_with_normalized_inputs(command, cmd_main, arguments)

        if not informational:
            print(run_header(command), file=sys.stderr)
        if batch_options.input_dir:
            from dvbfixer.batch import run_directory

            run_directory(command, normalized_main, batch_options, argv)
        else:
            if batch_options.output_dir or batch_options.recursive or batch_options.fail_fast:
                raise SystemExit("--output-dir, --recursive, and --fail-fast require --input-dir")
            normalized_main(argv)


if __name__ == "__main__":
    main()
