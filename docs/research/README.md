# Research and verification records

Start with the [user guide](../README.md) for supported commands and the
[plan index](../plans/README.md) for open work. These reports describe specific
inputs, revisions, devices and acceptance criteria. Paths under `tmp/` and
`.artifacts/` refer to retained external evidence; a checkout alone cannot
replay those runs. A passing geometry check cannot establish the unknown
experimental conformation of a missing segment.

## Diffusion evidence

| Question | Record and scope |
|---|---|
| What was compared originally? | [Confirmatory study](diffusion-confirmatory-results.md): Protenix 220/231 and MODELLER 169/231 in the tested cohort. MODELLER remains the default. |
| Did the public wrapper reproduce that result? | [Frozen Protenix replay](linux-protenix-public-replay-results.md): all 231 independently revalidated, 219 accepted, 12 rejected. One status changed (`9eho`); pass-rate noninferiority held, RMSD advantage was inconclusive. |
| Did the deployment checks pass? | [Original local A100 evidence](linux-protenix-local-deployment-evidence.md) records two matching repeats. [Later Linux verification](../installation-profile-acceptance.md#final-linux-acceptance-before-return-to-mac-2026-10-30) failed the unchanged historical v6 PDB hash even with the original source. Final OCI image testing and GitHub workflow dispatch remain separate. |
| Which Protpardelle results apply to new requests? | [cc94 deployment](../../deploy/protpardelle-1c/cc94.md), [9CQD CUDA comparison](9cqd-cc94-multichain-comparison.md) and [native Apple follow-up](../installation-profile-acceptance.md#native-completion-follow-up-after-daaf850-2026-10-30). MPS is experimental and case-tested; broader qualification remains open. |
| What did cc89 establish? | [Historical Apple cohort](apple-silicon-diffusion-full-231-results.md), [input correction](cc89-input-representation-audit.md), [CUDA](cc89-public-cuda-acceptance.md) and [Apple](cc89-public-apple-acceptance.md) integration records cover distinct cc89 configurations. Explicit frozen replay only; no transfer of scores or rotary intervention to cc94. |
| How are outputs assessed? | [Reference metrics](diffusion-reference-metrics.md), [workflow integration](diffusion-workflow-integration.md), [anchor studies](gap-portfolios-and-anchor-calibration.md) and [private portfolio publication](portfolio-publication-and-anchor-symmetry.md). Private research results do not enable public options. |

## Other research

- [Linux expansion baseline](linux-diffusion-expansion-baseline.md) and
  [expanded clean-protein cohort](clean-protein-expanded.md) with its
  [results](clean-protein-expanded-results.md)
- [Reconstruction backends](reconstruction-and-modeling-backends.md) and
  [whole-complex relaxation proposal](whole-complex-relaxation.md)
- [Stereochemical diagnostics](stereo-diagnostic-criteria.md) and
  [Probe follow-up](probe-xtb-followup.md)
- [Performance studies](performance.md) and [MODELLER timings](modeller-performance.md)
- [Third-party license audit](third-party-license-audit.md) and
  [dependency review](dependency-license-review-2026-11-02.md)
