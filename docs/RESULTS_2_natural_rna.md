# Second result: false alarms on natural RNA

Run [51495549374](https://github.com/omicsedgebio/modecho/actions/runs/51495549374) on 2026-12-24, at commit `29cd11b`, following the [locked test plan 2](PROTOCOL_2_natural_rna.md) with no deviations. Human ribosomal RNA (rRNA) from MCF7 cells. In a "false pair", at least one site is not a known pseudouridine (Ψ), so a reported link or exclusion counts as a false alarm.

## Answers (replicate 2, false pairs 4–50 nt apart, 396 pairs)

| Gate | Result |
|---|---|
| N1: false alarms ≤ 5%, upper end of the interval ≤ 10% | **Pass.** 1.5% (6 pairs; 95% interval 0.3–3.1%) |
| N2: gives an answer for ≥ 80% | **Pass.** 96.5% |

## All samples

Share of false pairs reported as linked or exclusive:

| Sample | Distance | Pairs | Usual test | Published adjustment | ModEcho | ModEcho gives an answer |
|---|---|---|---|---|---|---|
| Natural, replicate 2 | 4–50 nt | 396 | 6.6% | 6.8% | 1.5% | 96.5% |
| Natural, replicate 1 | 4–50 nt | 377 | 4.8% | 7.2% | 0.8% | 96.3% |
| Lab-made copy, replicate 2 | 4–50 nt | 61 | 0% | 6.6% | 0% | 98.4% |
| Lab-made copy, replicate 1 | 4–50 nt | 60 | 1.7% | 6.7% | 0% | 100% |
| Natural, replicate 2 | 1–3 nt | 71 | 49.3% | 29.6% | 1.4% | **2.8%** |
| Natural, replicate 1 | 1–3 nt | 68 | 50.0% | 35.3% | 1.5% | **1.5%** |

## Known Ψ–Ψ pairs

- 32 pairs could be tested in both replicates, including pairs 1–3 nt apart. For none of them did one replicate report a link and the other not.
- Two were reported as linked in both: 18S 1244–1248 and 28S 4972–5001. Position 1248 carries a different, heavily modified form (m1acp3Ψ), so what the software sees there may not be ordinary Ψ.
- Five more were reported as linked, but could be tested in only one replicate.
- These are not claims about biology. The true links are not known.

## What limits this result

- **From 4 nt on, the usual test does fairly well here.** It gave a false answer for 6.6% of pairs against 1.5% for ModEcho. The intervals (3.9–9.6% and 0.3–3.1%) do not overlap, but the gain is modest.
- **Below 4 nt, where the usual test is wrong half the time, ModEcho gives almost no answers.** It prevents false claims there but does not resolve them.
- rRNA is not messenger RNA. This does not show that ModEcho is useful on messenger RNA.
- Six false alarms is a small number, and a real Ψ missing from the published list would count as one.
- Same laboratory, chemistry and model version as the first test. Both replicates are from one cell line.

## What follows, by the plan

ModEcho's low false-alarm rate also holds on human rRNA, so work on the viewer and the preprint can continue.
