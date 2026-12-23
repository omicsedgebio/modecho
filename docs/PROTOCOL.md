# Protocol: can we tell a real modification link from a signal echo?

Status: **draft** (2026-12-23). It is locked by a commit after the file check (preflight) and before any modification rate or link is computed from these data.

## Question

Two marks are called together on the same RNA molecules. Is that real, or did one mark disturb the signal of its neighbour?

## Data

Diensthuber et al., *NAR* 2026 (doi:10.1093/nar/gkag349), ENA PRJEB91026, run ERR15201772. Four synthetic RNAs ("curlcakes"), SQK-RNA004, Dorado 0.8.0, v5.1 models. m6A and pseudouridine (Ψ) at 0, 12.5, 25, 50, 75 and 100%, three replicates each. Barcodes are in `experiment/samples.py`; the duplicate set the authors excluded (16–18) is not used.

- **Unlinked pairs:** the 12.5–75% samples. Modified bases were mixed in at random during synthesis, so two sites on one molecule are independent. Any link is false.
- **Linked pairs, strong:** half 0% and half 100% molecules. Every site is modified together.
- **Linked pairs, moderate:** half 25% and half 75% molecules.

**Split by sequence:** calibrate on constructs 2244 and 2459; test on 2595 and 2709.

**Seen before writing this:** file names, tags, modification codes and read lengths of part of barcode 46. No rates.

## Methods compared

| Name | Rule |
|---|---|
| Usual test | log odds ratio above zero, Benjamini–Hochberg 5% |
| 5-nt rule | the usual test, ignoring pairs closer than 5 nt |
| ModEcho | log odds ratio above what unlinked RNA shows at that distance, Benjamini–Hochberg 5% |

A call is a probability ≥ 0.5. A pair needs ≥ 100 molecules with calls at both sites, and each site must be called in 10–90% of them. Pairs are 1–50 nt apart: near is ≤ 4, far is 5–50. The main analysis uses 500 molecules per construct; 200 and 2,000 are reported as sensitivity checks.

## Gates (each modification judged separately)

| Gate | Pass if |
|---|---|
| G1 problem exists | the usual test links ≥ 20% of near unlinked pairs |
| G2 few false links | ModEcho links ≤ 5% of unlinked pairs, near and far |
| G3 keeps real neighbours | ModEcho finds ≥ 80% of strong near links (the 5-nt rule finds none, by definition) |

Fewer than 100 test pairs in a group gives "not enough data", not a pass.

## Decision

- **Both or one PASS:** go to stage 2, natural RNA. Its dataset and gate are fixed in a separate protocol first.
- **G1 fails for both:** echoes do not create false links here. Stop and publish that.
- **G2 or G3 fails for both:** no method claim. Publish the measurement and recommend the 5-nt rule if it performs better.

## Limits, stated before the result

- Only links between marks of the **same type** can be tested; each sample has one modification.
- Strong links are the easiest case. Moderate links are reported but do not decide.
- Random incorporation is assumed. If some molecules took up more modified bases than others, sites would be slightly linked at every distance, and the calibration would absorb it.
- The models are v5.1. Newer models need a repeat.
- Synthetic RNA is not natural RNA. A pass here does not show the problem is common in cells.
