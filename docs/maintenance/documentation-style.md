# User documentation style

The public manual starts at [docs/README.md](../README.md). Keep instructions
task-oriented and English, matching the program's option and control labels.
Architecture, research, deployment, and agent contracts serve different readers;
link to them for advanced details rather than inserting them into a first run.

## Page structure

- One H1; command pages use ``# `dvbfixer command` ``.
- Navigation directly below the title: user guide, relevant index, reference.
- Explain purpose and when to choose another tool.
- Put a working minimal example before advanced implementation details.
- Identify required input, resulting files, dependencies, and limitations.
- Separate optional paths from the main runnable sequence.
- End with related tasks; preserve existing paths/anchors where practical.

Command guides explain decisions and common scenarios. Exact flags/defaults are
generated in `docs/reference/`; do not maintain another exhaustive option catalog.
Update generated pages through `scripts/gen_cli_reference.py`, never by hand.

## Examples and formatting

- Use fenced `bash`, `json`, `python`, or `text` blocks; no shell prompt prefixes.
- Keep explanations outside copied commands. Use explicit outputs in pipelines
  so the next command consumes a file actually produced by the preceding one.
- Label placeholders before the block. Mark JSON fragments as `text`; `json`
  fences must parse. Do not present a partial FASTA as a real complete sequence.
- Use `--no-solvent` in short minimize/ZBS examples and explain the vacuum scope.
- Avoid version-history paragraphs in user introductions and unsupported claims
  such as "arbitrary ligand", "higher quality", or "MD ready" without evidence.
- Keep tables short and decision-oriented. Escape literal pipes in tables,
  including inside code spans. Leave blank lines around headings and between paragraphs and lists.
- Use short paragraphs, sentence-case section headings for new sections, and
  consistent labels. Keep legacy linked headings when renaming would break anchors.
  Do not add decorative emoji or rely on color to communicate warnings.
- Distinguish naming, protonation, reconstruction, parameterization, and relaxation.

## Validation

From the repository root:

```bash
python scripts/check_user_docs.py
pytest tests/test_user_docs.py -q
python scripts/gen_cli_reference.py --check
python scripts/gen_gui_spec.py --check
python scripts/check_agent_docs.py
```

The lightweight checker enforces style on maintained guides. The repository
check below validates local links and Markdown anchors across all tracked
Markdown, including generated references and historical pages. It checks
literal `dvbfixer` commands in shell fences in the command guides, recipes,
quick start, batch and CIF guides, README and best practices against the
generated long options and checks `top` output filenames. Add new pages
to Git before checking. Machine-local evidence belongs in a documented
[external evidence index](README.md#external-evidence). These checks run offline.
The link checker also requires each numbered ADR in the decision index and
reports pages unreachable from the root README. Review the weekly
[external link report](../../.github/workflows/documentation-links.yml) in
GitHub Actions. Check redirects, rate limits and access restrictions manually
before replacing a URL.

```bash
python scripts/check_doc_links.py
```

Before finishing, inspect rendered heading hierarchy, tables, nested lists and
code fences, including narrow windows. Smoke-test representative documented CLI
examples using tracked fixtures; do not claim all scientific recipes ran unless
they actually did.
