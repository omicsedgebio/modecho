# Protocol: are "mutually exclusive" RNA modifications real, or a sequencing artefact?

Status: **locked** (2026-12-23, draft 3). Locked after the file check (preflight) and before any modification rate or association was computed from these data. Any later change is listed as a deviation, with its reason.

## Question

Studies report modification pairs that avoid each other on the same RNA molecule ("mutually exclusive"), and pairs that go together ("linked"). Several bases sit in the nanopore at once, so one mark can **hide** a real mark next door (false exclusion) or **trigger** a false call there (false link).

1. **Main question:** in RNA whose marks are independent by design, how often do standard tests report exclusion between nearby marks?
2. **Method question:** can close pairs be judged correctly instead of being thrown away?

## Prior work

- Ettenger & Fleming (bioRxiv 2026.09.11.751006, human rRNA) saw false exclusion within about 10 nt. They adjust for read quality and overall modification level, and do not interpret exclusion between closer pairs. This is the main baseline.
- ORCA (*Nat Commun* 2026) leaves out pairs within 4 nt because of signal interference and reports many mutually exclusive groups within 20 nt.
- CHEUI (*Nat Commun* 2024) drops pairs closer than 5 nt in part of its analysis.
- What was not found: a measurement of false exclusion and false links on RNA with known answers. "Not found" does not mean it does not exist.

## Data

Diensthuber et al., *NAR* 2026 (doi:10.1093/nar/gkag349), ENA PRJEB91026, run ERR15201772. Four synthetic RNAs ("curlcakes"), SQK-RNA004, Dorado 0.8.0, v5.1 models. Pseudouridine (Ψ) at 0, 12.5, 25, 50, 75 and 100%, three replicates each. Barcodes are in `experiment/samples.py`.

**Ψ only:** the dataset also has m6A samples, but their files in this archive hold Ψ calls and no m6A calls. Testing m6A would mean calling the raw signal again, which would be a separate test with its own plan.

- **Independent pairs:** the 12.5–75% samples. Modified bases were mixed in at random during synthesis, so every link or exclusion is false.
- **Linked pairs, strong:** half 0% and half 100% molecules, so all sites go together.
- **Linked pairs, moderate:** half 25% and half 75% molecules.
- **Truly exclusive pairs:** none available. See Limits.

**Split by sequence:** calibrate on constructs 2244 and 2459; test on 2595 and 2709.

**One download:** the file check also saves each sample's calls, so the slow archive is read only once. It reports tags and read counts, not rates. The analysis refuses to start until this protocol is locked, or if any needed file is missing.

**File check result** (run 51476749463): all 18 samples needed are complete, each with all four constructs and at least 2,107 molecules per construct (Ψ samples: at least 8,237). The run itself ended with an error, because one m6A sample (barcode 26) could not be read. It is not used here.

**Seen before writing this:** file names, tags, modification codes, read counts, and read lengths of part of barcode 46. No rates. In a different synthetic dataset, we had seen that marks cause false calls next door; the 10% marks below were chosen knowing that.

## Methods compared

| Name | Rule |
|---|---|
| Usual test | log odds ratio differs from zero, two-sided, Benjamini–Hochberg 5% |
| Adjusted | Ettenger & Fleming: Mantel–Haenszel odds ratio across five read-quality groups crossed with five overall-modification groups; q < 0.01 and odds ratio ≥ 1.3 or ≤ 0.77 |
| Adjusted + 10 nt | the same, with pairs ≤ 10 nt apart not judged |
| Share rule | ORCA's published cut-off, applied to modification calls. ORCA itself estimates the shares from raw signal, so this tests the cut-off, not the ORCA software |
| ModEcho | log odds ratio beyond the level seen in independent RNA at that distance, two-sided, Benjamini–Hochberg 5% |

The baselines are our re-implementations from the papers' Methods. Where a text leaves a choice open, `experiment/baselines.py` says what we chose.

**Settings.** Calls with less than 0.7 confidence count as unknown. A pair needs ≥ 100 molecules with calls at both sites, each modified in 10–90% of them. Pairs are 1–50 nt apart: near is ≤ 10, far is 11–50. Up to 2,000 molecules per construct. Sensitivity checks: 500 and 200 molecules, and a 0.5 confidence cut-off. Results are also reported for every distance group (1, 2, 3, 4, 5–6, 7–10, 11–20, 21–50 nt).

## Main result

Share of near independent pairs that the usual test calls exclusive, with a 95% interval from resampling 100-nt stretches of sequence.

| Answer | Rule |
|---|---|
| Common | share ≥ 10% and the interval lies above 5% |
| Rare | the interval lies below 5%, **and** the average artefact is weaker than an odds ratio of 0.77 at every near distance |
| Unclear | anything else |

## Method gates

| Gate | Pass if |
|---|---|
| G1 problem exists | the usual test gives a false link or exclusion for ≥ 10% of near independent pairs |
| G2 few false calls | ModEcho gives a false link or exclusion for ≤ 5% of independent pairs, near and far |
| G3 keeps real neighbours | ModEcho finds ≥ 80% of strong near links (the 10-nt rule finds none, by definition) |

Fewer than 100 test pairs in a group gives "not enough data", not a pass.

## Decision

- **Common:** go to stage 2. Re-examine published exclusive pairs in natural RNA, under a separate protocol fixed first.
- **Rare:** with this Ψ model, this artefact does not explain exclusion between nearby Ψ marks. Publish that.
- **Unclear:** say so, and make no claim either way.
- **G1 to G3 all pass:** build the tool for Ψ.
- **G2 or G3 fails:** no method claim. Publish the measurement and recommend the best simple rule.

## Limits, stated before the result

- **Real exclusion cannot be tested here.** No public RNA with known exclusive pairs was found, so ModEcho's ability to find real exclusion is shown only in simulation.
- Only **Ψ with Ψ** is tested. A result here says nothing about m6A or other marks.
- Links between different marks cannot be tested, because each sample has one modification. Published exclusions often involve two types, such as m6A and m5C, so a result here does not transfer to them.
- Strong links are the easiest case. Moderate links are reported but do not decide.
- Random incorporation is assumed. If some molecules took up more modified bases than others, sites would be slightly linked at every distance.
- The models are v5.1 and the published studies used other callers. Finding false exclusion here shows it can happen, not that a given published pair is wrong.

## Changes between drafts (all before any rates were seen)

**Draft 3** drops m6A, because the files hold no m6A calls. Settings, cut-offs and gates are unchanged. There is now one chance to pass instead of two.

**Draft 2:** Draft 1 tested false links only, against a 5-nt rule. Draft 2 tests both directions, makes exclusion the main question, uses the September 2026 preprint as the baseline, widens "near" from 4 to 10 nt, lowers G1 from 20% to 10% because near now covers more distances, raises the main depth from 500 to 2,000 molecules because exclusion is harder to detect than linkage, and treats uncertain calls as unknown.
