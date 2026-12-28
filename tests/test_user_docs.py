"""Lightweight regression checks for user documentation validation."""

from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("check_user_docs", ROOT / "scripts/check_user_docs.py")
assert SPEC is not None and SPEC.loader is not None
docs = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(docs)


def test_anchors_ignore_fences_and_handle_duplicate_unicode_headings() -> None:
    assert docs.heading_anchors(
        "# Title\n\n## `--ff` choices: Cα → Å\n\n## Repeat\n\n## Repeat\n\n"
        "```text\n## Not a heading\n```\n\n<a id=\"old-anchor\"></a>\n"
    ) == {"title", "--ff-choices-cα--å", "repeat", "repeat-1", "old-anchor"}


def test_links_fragments_and_json(tmp_path: Path) -> None:
    (tmp_path / "other page.md").write_text("# Other\n\n## `--ff`\n", encoding="utf-8")
    (tmp_path / "page.md").write_text(
        '# Page\n\n[link](other%20page.md#--ff)\n\n```json\n{"ok": true}\n```\n',
        encoding="utf-8",
    )
    assert docs.check_page(tmp_path, Path("page.md")) == []
    (tmp_path / "page.md").write_text(
        '# Page\n\n[link](other%20page.md#absent)\n\n```json\n{...}\n```\n',
        encoding="utf-8",
    )
    errors = docs.check_page(tmp_path, Path("page.md"))
    assert any("missing heading anchor" in error for error in errors)
    assert any("invalid JSON" in error for error in errors)


def test_fences_tables_and_missing_reference(tmp_path: Path) -> None:
    (tmp_path / "page.md").write_text(
        "# Page\n\n| Option | Use |\n|---|---|\n| `a\\|b` | x |\n"
        "| a | b | c |\n\n[missing][ref]\n\n```text\n# not H1\n",
        encoding="utf-8",
    )
    errors = docs.check_page(tmp_path, Path("page.md"))
    assert any("unclosed code fence" in error for error in errors)
    assert any("table has 3 cells" in error for error in errors)
    assert any("undefined reference" in error for error in errors)
    assert not any("H1" in error for error in errors)


def test_reference_links_and_duplicate_anchor_collisions(tmp_path: Path) -> None:
    assert docs.heading_anchors("# Foo\n\n## Foo\n\n## Foo-1\n") == {"foo", "foo-1", "foo-1-1"}
    (tmp_path / "page.md").write_text(
        "# Page\n\n[Go][local]\n\n[local]: #page\n\n[remote](https://example.com/a_(b))\n",
        encoding="utf-8",
    )
    assert docs.check_page(tmp_path, Path("page.md")) == []


def test_table_pipes_inside_code_still_need_escaping() -> None:
    assert len(docs.table_cells('| `a|b` | x |')) == 3
    assert len(docs.table_cells(r'| `a\|b` | x |')) == 2
    assert len(docs.table_cells('| a ||')) == 2


def test_inline_code_is_not_a_link_and_heading_levels_are_checked(tmp_path: Path) -> None:
    (tmp_path / "page.md").write_text(
        "# Page\n\n`[not a link](missing.md)` and `[linkage][sugar]`.\n\n### Skipped\n",
        encoding="utf-8",
    )
    errors = docs.check_page(tmp_path, Path("page.md"))
    assert len(errors) == 1
    assert "heading level skipped" in errors[0]


def test_maintained_user_documentation() -> None:
    assert docs.main() == 0


def test_untracked_files_cannot_mask_broken_links(tmp_path: Path) -> None:
    (tmp_path / "receipt.json").write_text("{}")
    prose = docs.prose_lines("[receipt](receipt.json)\n[case](Receipt.json)")
    errors = docs.check_links(tmp_path, Path("index.md"), prose, {"receipt.json"})
    assert errors == ["index.md:2: target not in Git: Receipt.json"]
    assert len(docs.check_links(tmp_path, Path("index.md"), prose, set())) == 2


def test_cli_examples_detect_unknown_options_and_directory_outputs(monkeypatch) -> None:
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from check_doc_links import check_examples

    text = (
        "```bash\n"
        "dvbfixer top input.pdb \\\n  --output=gmx/ --ff amber --bogus\n"
        "dvbfixer top input.pdb -o gmx/topol.top  # --ignore-comments\n"
        "```\n"
    )
    errors = check_examples(Path("guide.md"), text, {"top": {"--output", "--ff"}})
    assert errors == [
        "guide.md:2: top requires an output filename",
        "guide.md:2: unknown top option --bogus",
    ]


def test_indented_chained_commands_and_option_declarations(monkeypatch) -> None:
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from check_doc_links import check_examples, declared_options

    flags = declared_options("  -o OUTPUT, --output OUTPUT\n  --ff FF    see --no-\n")
    assert flags == {"--output", "--ff"}
    text = "  ```sh\n  dvbfixer top a -o --ff amber && \\\n  dvbfixer top a --output= --no-\n  ```"
    errors = check_examples(Path("guide.md"), text, {"top": flags})
    assert len(errors) == 3
    assert "unknown top option --no-" in errors[-1]


def test_oneq_profiles_match_deployment_examples() -> None:
    deployment = ROOT / "deploy/oneq"
    matrix = (ROOT / "docs/profiles.md").read_text()
    recipe = (deployment / "Dockerfile").read_text()
    for profile in ("full", "demo", "cli"):
        assert f"FROM {profile} AS oneq-{profile}" in recipe
        assert f"| `{profile}` |" in matrix
    for profile in ("full", "demo"):
        env = (deployment / f"{profile}.env.example").read_text()
        assert f"DVBFIXER_SERVER_PROFILE=oneq-{profile}" in env
        assert f"`oneq-{profile}`" in matrix
    assert "oneq-pilot" not in recipe + matrix


def test_maintenance_receipts_are_identified_by_digest() -> None:
    import re

    maintenance = ROOT / "docs/maintenance"
    manifest = (maintenance / "evidence.sha256").read_text().splitlines()
    assert all(re.fullmatch(r"[a-f0-9]{64}  [\w.-]+", line) for line in manifest)
    references = {
        name for page in maintenance.glob("*.md")
        for name in re.findall(r"\[external evidence\]\(README.md#external-evidence\): `([^`]+)`",
                               page.read_text())
    }
    assert references
    assert sorted(references) == sorted(line.split()[1] for line in manifest)


def test_readme_uses_interactive_profile_installation_without_explicit_prefixes() -> None:
    readme = (ROOT / "README.md").read_text()
    install = readme.split("## Install\n", 1)[1].split("## First structure\n", 1)[0]
    assert "python3 scripts/install_dvbfixer.py\n" in install
    assert "**Standard**" in install and "**Desktop**" in install
    assert "--prefix" not in readme
    assert "micromamba activate" not in readme
    assert "micromamba create" not in install
    assert "pip install -e" not in install
    assert "dvbfixer gui\n" in readme
    detailed = (ROOT / "docs/installation.md").read_text()
    assert "--prefix" in detailed
    assert detailed.index("## Standard/Desktop source-checkout helper") < detailed.index(
        "## Manual installation and source development"
    )


def test_manual_profile_activation_matches_generated_environment_names() -> None:
    import re

    for profile in ("standard", "desktop"):
        spec = (ROOT / f"environments/{profile}.yml").read_text()
        name = re.search(r"^name: (.+)$", spec, re.MULTILINE)
        assert name is not None
        text = (ROOT / ("docs/installation.md" if profile == "standard" else "gui/README.md")).read_text()
        assert f"micromamba create -f environments/{profile}.yml\nmicromamba activate {name[1]}\n" in text


def test_every_registered_command_has_a_consistent_user_entry() -> None:
    # Import metadata only, never the scientific command parsers in this lane.
    from dvbfixer.command_registry import COMMAND_REGISTRY

    index = (ROOT / "docs/commands/index.md").read_text()
    for command in COMMAND_REGISTRY:
        path = ROOT / f"docs/commands/{command.name}.md"
        text = path.read_text()
        assert text.startswith(f"# `dvbfixer {command.name}`\n"), path
        assert "[User guide](../README.md)" in text, path
        assert f"[CLI reference](../reference/{command.name}.md)" in text, path
        assert "## Quick start" in "\n".join(text.splitlines()[:40]), path
        assert f"]({command.name}.md)" in index, path
