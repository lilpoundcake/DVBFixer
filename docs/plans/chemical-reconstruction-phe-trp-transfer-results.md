# PHE and TRP geometric-start transfer results

[Protocol](chemical-reconstruction-phe-trp-transfer.md), runner `a37d366`.
All six prospective sites were admitted. The table gives selected rounded,
exact-name fixed-frame RMSD (Å) and the number of admissible labels in
parentheses. No old start passed at any site before optimization.

| Target | Old final | Geometric start | Geometric final |
|---|---:|---:|---:|
| 1PGB A/PHE30 | — (0) | 1.89961 (12) | 1.89951 (13) |
| 1CSP A/PHE9 | 5.39890 (4) | 0.89107 (12) | 0.89111 (16) |
| 1R69 A/PHE44 | 0.29376 (2) | 1.84489 (12) | 1.84504 (16) |
| 1PGB A/TRP43 | 5.97657 (4) | 1.11600 (16) | 1.11600 (16) |
| 1CSP A/TRP8 | 2.85404 (4) | 5.20192 (16) | 5.20192 (16) |
| 1R69 A/TRP58 | 2.15595 (3) | 0.49433 (10) | 0.49433 (16) |
| Separate control: 1AKI A/PHE3 | 5.29925 (2) | 2.24615 (12) | 2.24596 (16) |

PHE final coverage increased from 2/3 to 3/3, with one improvement and one
worsening on matched sites. TRP final coverage stayed 3/3, with two
improvements and one worsening. In aggregate, geometric starts alone covered
6/6; optimization from those starts added no residue. Independently selected
start and final RMSDs differed by less than 0.00015 Å on every prospective
site, although accepted label counts sometimes increased. The separate known
failure control improved but is not part of the prospective accuracy tally.
These results support construction of admissible poses, not uniform native
accuracy or a change to the default backend.

Evidence: `tmp/chemical-reconstruction-cycle-solver-v1/phe-trp-transfer-01/`.
Completion SHA-256 `4c08ebbea48dd84bd394cd0769964d889a57bfc372f5d845a9ca046483a0b6b7`.
