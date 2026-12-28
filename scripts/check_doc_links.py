"""Check tracked Markdown and the documented CLI example subset, offline."""

from __future__ import annotations

import re
import shlex
import subprocess
from pathlib import Path

from check_user_docs import FENCE, ROOT, check_links, prose_lines

SEPARATORS = {";", "|", "&&", "||"}


def declared_options(text: str) -> set[str]:
    """Read argparse declaration columns, excluding wrapped help prose."""
    return {
        option for line in text.splitlines() if line.startswith("  -")
        for option in re.findall(r"--[\w-]+", line[2:].split("  ", 1)[0])
    }


def shell_lines(text: str):
    marker = ""
    shell = False
    pending = ""
    for number, line in enumerate(text.splitlines(), 1):
        fence = FENCE.match(line)
        if fence:
            token, rest = fence.groups()
            if not marker:
                marker = token
                shell = rest.strip() in {"bash", "sh", "shell"}
            elif token.startswith(marker) and not rest.strip():
                marker = pending = ""
                shell = False
            continue
        if not shell:
            continue
        if not pending:
            start = number
        if line.endswith("\\"):
            pending += line[:-1]
            continue
        yield start, pending + line
        pending = ""


def check_examples(page: Path, text: str, flags: dict[str, set[str]]) -> list[str]:
    """Check literal invocations in shell fences without evaluating any shell code."""
    errors = []
    for number, line in shell_lines(text):
        if "dvbfixer" not in line:
            continue
        location = f"{page}:{number}"
        lexer = shlex.shlex(line, posix=True, punctuation_chars=";&|")
        lexer.whitespace_split = True
        try:
            tokens = list(lexer)
        except ValueError as exc:
            errors.append(f"{location}: {exc}")
            continue
        start = 0
        for end, token in enumerate([*tokens, ";"]):
            if token not in SEPARATORS:
                continue
            args = tokens[start:end]
            start = end + 1
            if not args or args[0] != "dvbfixer":
                continue
            if len(args) < 2 or args[1].startswith(("-", "$")):
                continue
            command = args[1]
            if command not in flags:
                errors.append(f"{location}: missing reference for {command}")
                continue
            for index, arg in enumerate(args[2:], 2):
                if arg == "--":
                    break
                option, sep, value = arg.partition("=")
                if option.startswith("--") and option not in flags[command]:
                    errors.append(f"{location}: unknown {command} option {option}")
                if command == "top" and (option == "--output" or option.startswith("-o")):
                    output = args[index + 1] if index + 1 < len(args) else ""
                    if option.startswith("-o") and len(option) > 2:
                        output = arg[2:]
                    elif sep:
                        output = value
                    if not output or output.startswith("-") or output.endswith("/") or output in {".", ".."}:
                        errors.append(f"{location}: top requires an output filename")
    return errors


def main() -> int:
    paths = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT).decode().split("\0")
    files = {Path(p) for p in paths if p and (ROOT / p).is_file()}
    tracked = {p.as_posix() for p in files}
    tracked.update(parent.as_posix() for p in files for parent in p.parents)
    pages = sorted(p for p in files if p.suffix.lower() == ".md")
    flags = {
        p.stem: declared_options((ROOT / p).read_text(encoding="utf-8"))
        for p in pages if p.parent == Path("docs/reference") and p.stem != "index"
    }
    errors = []
    graph = {}
    for page in pages:
        text = (ROOT / page).read_text(encoding="utf-8")
        destinations: set[str] = set()
        errors.extend(check_links(ROOT, page, prose_lines(text), tracked, destinations))
        graph[page.as_posix()] = destinations
        if page.parent == Path("docs/commands") or page.as_posix() in {
            "README.md", "BEST_PRACTICES.md", "docs/pipelines.md", "docs/batch-mode.md",
            "docs/cif-input.md", "docs/quick-start.md",
        }:
            errors.extend(check_examples(page, text, flags))
    reached = set()
    pending = {"README.md"}
    while pending:
        page_name = pending.pop()
        reached.add(page_name)
        pending.update(graph.get(page_name, set()) - reached)
    for name in sorted(graph.keys() - reached):
        if not name.startswith(".github/"):
            print(f"Navigation warning: {name} is unreachable from README.md")
    for name in graph:
        if re.fullmatch(r"docs/adr/\d+-.+\.md", name) and name not in graph.get("docs/adr/README.md", set()):
            errors.append(f"{name}: missing from ADR index")
    if errors:
        print("\n".join(errors))
        return 1
    print(f"Checked local links in {len(pages)} tracked Markdown pages and CLI examples.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
