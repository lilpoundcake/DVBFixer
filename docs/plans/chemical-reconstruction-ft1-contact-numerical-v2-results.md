# Exact contact in the numerical FT1 profile: synthetic unit results

The [prospective protocol](chemical-reconstruction-ft1-contact-numerical-v2.md)
was committed at `276f166`; the run used `71476f8`. All nine pinned v1 manifests
were authenticated and read before v2 construction. Input, plan and runtime
bytes matched; all constructed local, assembled and gauged seed coordinates
matched the corresponding v1 records. Every v2 bundle passed independent readback.

Both orientations of each listed candidate had the same outcome. For every
**pass**, the initial geometry had no findings, SLSQP returned status 0, and
raw and independently rounded (0.001 Å) geometry had no findings. For every
**refusal**, no complete seed reached the optimizer and neither final audit
was executed.

| Synthetic input | Labels | Passing candidates | Remaining candidates and reason |
|---|---:|---|---|
| Regular 5 | 2 | 0 | — |
| Regular 6 | 2 | 0 | — |
| Fused 5/6 | 6 | 2 | 0, 1: unsupported bounded faces |
| Fused 6/6 | 6 | 2 | 0, 1: unsupported bounded faces |
| Heterogeneous 6/6 | 6 | 2 | 0, 1: unsupported bounded faces |
| Three-face tree | 16 | **6** | 0–5, 7: unsupported bounded faces |
| Inconsistent triangle | 2 | none | 0: strict target-polygon inequality |
| K4 | 8 | none | 0–3: cyclic weak dual |
| Centre-outside triangle | 2 | none | 0: minor-arc family refusal |

**12/50** passed all three geometry audits and solver success; **38/50** were
refused before optimization. Only the two orientations of three-face candidate
6 changed disposition, from seed shape refusal to pass. Each recorded one major
iteration. For all other 48 labels, including the ten previously accepted
outputs, the complete branch and iteration sidecar bytes match v1. The original
v1 refusals remain unchanged. No protein placement or native RMSD was measured.

Local evidence: `tmp/chemical-reconstruction-cycle-solver-v1/ft1-contact-v2-numerical-01/`.
`comparison.json` (SHA-256 `528dd742192e007d6c9665eb9362284026bf0c48227cb2008b460b8f40645fc4`)
lists every label's old/new seed findings, solver status, iteration count, raw
and rounded findings, both manifest pins and byte comparisons.
