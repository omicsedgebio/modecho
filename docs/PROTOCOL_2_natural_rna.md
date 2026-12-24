# Test plan 2: does ModEcho stay honest on natural RNA?

Status: **locked** (2026-12-23). Locked before any link or exclusion was computed from these data. Any later change is listed as a deviation, with its reason.

## Question

The [first test](RESULTS.md) used synthetic RNA. Natural RNA has other sequences, other marks nearby, and reads that are often short pieces.

1. **Main question:** on natural RNA, how often does ModEcho report a link or exclusion between two sites that are not both pseudouridine (Ψ)? Any such answer is a false alarm.
2. **Second question:** for pairs of known Ψ sites, does ModEcho give an answer, and the same answer in both replicates?

## Data

Human ribosomal RNA (rRNA) from MCF7 cells, same study as the first test (Diensthuber et al., *NAR* 2026, ENA PRJEB91026), Ψ calls from the same model version.

| Sample | Run | Role |
|---|---|---|
| Natural, replicate 2 | ERR15201787 | decides the main question |
| Lab-made copy without marks, replicate 2 | ERR15201789 | reported beside it |
| Natural, replicate 1 | ERR15201786 | second question only |
| Lab-made copy, replicate 1 | ERR15201788 | reported only |

Known sites: the authors' list of human rRNA marks (`ref/annotations/Human_rRNA_Consensus-Filt-3.bed`, repository version `f370070`), with 92 Ψ sites.

**Pairs that cannot be a real Ψ–Ψ link ("false pairs"):** at least one of the two sites is not on the Ψ list. Sites listed with another mark, such as Um, are left out, because the call there may reflect that mark.

## Seen before writing this

From replicate 1 only: how many sites vary enough to test, and how many pairs that leaves. No link or exclusion was computed. For replicate 2: file names, software details and which modification was called.

| Replicate 1 | Natural | Lab-made copy |
|---|---|---|
| Known Ψ sites with enough reads | 92 of 92 | 92 of 92 |
| Known Ψ sites that vary (called in 10–90% of molecules) | 57 | 6 |
| Testable known Ψ–Ψ pairs, 1–3 / 4–10 / 11–50 nt apart | 5 / 8 / 28 | 0 / 0 / 0 |
| Other testable pairs, 1–3 / 4–10 / 11–50 nt apart (sites with other marks not yet left out) | 77 / 96 / 321 | 14 / 7 / 53 |

This count exposed a fault: limiting reads per RNA left long RNAs with too few reads at each position. The tool now limits depth at each position instead. That change was made before this plan and before any link was computed.

## Method

The `modecho` command with its default settings, on each file separately. The false-signal level stays the one measured on synthetic RNA. Nothing is refitted. The usual test and the published adjustment (see the first plan) are run on the same molecules. ModEcho and the usual test judge each file as a whole; the published adjustment judges each RNA separately, as in the first test. The code is `experiment/natural.py`.

## Answers

The main question uses false pairs 4–50 nt apart, because ModEcho mostly answers "cannot tell" below 4 nt. Pairs 1–3 nt apart are reported separately. Intervals come from resampling 100-nt stretches of sequence.

| Gate | Pass if |
|---|---|
| N1 few false alarms | ModEcho reports a link or exclusion for ≤ 5% of false pairs, and the upper end of the 95% interval is ≤ 10% |
| N2 gives answers | ModEcho answers something other than "cannot tell" for ≥ 80% of false pairs |

Fewer than 100 false pairs gives "not enough data", not a pass.

**Reported, not decisive:** the usual test and the published adjustment on the same pairs; the same results by distance; false pairs split by whether the non-Ψ site is also called in the lab-made copy; every known Ψ–Ψ pair with its label in both replicates.

## Decision

- **N1 and N2 pass:** say that ModEcho's low false-alarm rate also holds on human rRNA. Continue towards the viewer and the preprint.
- **N1 fails:** say so on the README. The false signal must then be measured on natural sequences before anything else is built.
- **N1 passes, N2 fails:** the tool is safe but not useful on this RNA. Say so.
- **Ψ–Ψ pairs:** labels are described as "seen in both replicates" or not. No biological claim, because the true links are not known.

## Limits, stated before the result

- **rRNA is not messenger RNA.** It is far more abundant and has many more Ψ sites close together. A pass does not show that ModEcho is useful on messenger RNA, where two Ψ sites this close may be rare.
- The false-pair rule trusts the published list. A real Ψ missing from it would be counted as a false alarm.
- A link between two false calls can have a real cause, such as a difference between rRNA gene copies. It still counts as a false alarm, because the tool would report it as a link between marks.
- There are few known Ψ–Ψ pairs, about 40, so the second question is descriptive.
- Same laboratory, chemistry and model version as the first test.
