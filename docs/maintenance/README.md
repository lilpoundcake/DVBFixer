# Maintenance records and external evidence

[User guide](../README.md) · [Documentation style](documentation-style.md)

These are historical records of work on a particular checkout. The paths, sizes
and approvals describe that machine at the recorded date. Reassess the current
host and obtain fresh authorization before performing any cleanup.

## Records

- [Storage audit](storage-audit-2026-11-22.md), [first cleanup](storage-cleanup-batch-1.md)
  and [second proposal](storage-cleanup-batch-2.md)
- [Research catalogue](research-data-catalogue.md), [branch review](branch-review.md),
  [log archival trial](research-log-pilot.md) and [1HE8 draft](joint-gap-1he8-experiment-draft.md)
- [APFS preparation](apfs-dedup-preparation.md), [execution](apfs-dedup-execution.md)
  and [Python cache cleanup](python-cache-cleanup.md)
- [Original documentation plan](docs-plan.md), [link tracking](docs-links-todo.md)
  and [local validation history](validation.md)

## External evidence

The original JSON, JSONL, TSV and compressed reports contain machine-specific
inventories and paths. They remain with the operator of the audited checkout.
Links in these records identify entries in the [checksum list](evidence.sha256).
Only filenames and SHA-256 digests are distributed here. The digests record the
copies present during the documentation review; they cannot establish earlier
custody or guarantee future availability.

Request the named files from the repository maintainer through an approved
private channel. Review the data for sensitive paths and third-party material
before sharing. To verify a complete set, put the original files together
with a copy of `evidence.sha256` in a separate directory and run there:

```bash
shasum -a 256 -c evidence.sha256
```

For a single file, compare `shasum -a 256 FILE` with its exact filename entry.
Verify compressed files before extraction. If a file is missing or differs,
record that evidence as unavailable and contact the operator. A fresh audit
describes current storage and cannot regenerate a historical receipt.
