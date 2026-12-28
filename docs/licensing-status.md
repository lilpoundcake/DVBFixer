# Licensing and distribution policy

The November 2026 review covered source delivery and local installation.
Its conclusions do not establish third-party clearance for a built image.

## What DVBFixer distributes

- **Original code:** BSD-3-Clause, copyright 2026 Stanislav Skripkin.
  Commercial use and proprietary derivatives are permitted under that grant.
- **Primary delivery:** the source repository and existing Standard/Desktop
  installer. The installer obtains dependencies from their respective sources
  into the user's environment; it does not grant licenses to those dependencies.
- **Force fields:** the existing tracked sets remain included. Upstream headers,
  citations and notices are preserved; known local changes are identified in
  [bundled-data attribution](../THIRD_PARTY_NOTICES/FORCE-FIELDS.md).
  They are **not relicensed under the project's BSD grant**.
- **Wheel:** supported as a Python packaging mechanism, not a separate end-user
  installation solution or an additional publication target for this task.
  Existing wheel support and data inclusion are unchanged.
- **OneQ:** the repository includes build instructions for Full, Demo and CLI.
  Operators building these images assemble additional third-party software.
  Compare the [profiles](profiles.md) and review the
  [OneQ inventory](../deploy/oneq/INVENTORY.md) before building, hosting,
  transferring or publishing an image.
- **MODELLER and model weights:** the source checkout and DVBFixer wheel omit
  these binaries and weights. Local Standard/Desktop and OneQ Full/CLI install
  MODELLER even when key configuration is deferred. Demo omits MODELLER.
  Confirm installation and use rights first, including coverage for every
  service user. Supply OneQ `KEY_MODELLER` only as a runtime secret.

## What users need to know

| Component | Practical rule |
|---|---|
| DVBFixer original code | Retain the BSD copyright, license and disclaimer. No author notification is required for ordinary commercial use. |
| MODELLER | Obtain a license appropriate to academic/commercial/service use. A configured key is not permission to redistribute MODELLER. |
| Open Babel / ACPYPE | GPL obligations remain relevant to distributing combined applications. Installing dependencies separately is not an automatic legal exemption, and mere co-installation is not proof of incompatibility. Do not promise a BSD-only or freely closable complete stack. |
| Force fields and other data | Preserve their attribution and applicable terms. Widespread use in GROMACS/OpenMM supports normal scientific practice, but does not itself establish a license for every modified file. Unknown permission is not a finding of a prohibition. |
| Reduce | Preserve selected notices and the UCSF acknowledgement. Its custom condition for modified versions is not replaced by a generic BSD/Apache label. |
| Diffusion models | Use the [exact code/weight terms](model-licenses.md), not the project's BSD license or another model version's terms. |

GPLv2/v3 permit commercial use and are not AGPL. Ordinary server use alone does
not create an AGPL-style server-source publication obligation. Local container
construction and redistribution of a ready-made image are different actions;
containers are not categorically forbidden by GPL. Restricted software and
data terms still apply in the selected use/distribution context.

## Scope of the November 2026 review

The [completion record](research/licensing-completion-2026-11-02.json) covers
the source-plus-installer route. For OneQ, the declaration inventory hashes
`deploy/oneq/cpu-linux-64.lock` as a pending review input. It does not enumerate
the image contents or verify redistribution rights.

Unresolved historical FF permissions and GPL combined-work interpretation remain
recorded in the [evidence review](research/dependency-license-review-2026-11-02.md).

If the project later distributes a prebuilt environment, restricted binaries,
checkpoints or a proprietary combined application, assess that concrete artifact
and its notice/source/permission requirements before publishing it. Reassess
changed dependency/model/data versions; do not inherit clearance from old hashes.

## Maintenance checklist

For a dependency, FF, model or asset update: preserve upstream notices, record
the actual version/source and known modifications, update model/data terms where
needed, run `python scripts/gen_license_inventory.py`, and run its `--check`
plus the license tests. Never label a scanner result as legal approval. A future
release artifact must carry its declared notices; an optional wheel is not an
exception to attribution requirements.

See [LICENSE](../LICENSE), [notices](../THIRD_PARTY_NOTICES/README.md),
[installation](installation.md) and the
[completion record](research/licensing-completion-2026-11-02.json).
