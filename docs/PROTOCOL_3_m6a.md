# Test plan 3: are links and exclusions between m6A marks real, or a sequencing artefact?

Status: **locked** (2026-12-24). Locked before the full set of reads was called and before any link or exclusion between m6A sites was computed. Any later change is listed as a deviation, with its reason.

## Why m6A

m6A is the most common mark inside human messenger RNA. In one human cell line (chromosome 19 only) we counted about 180 m6A pairs close enough to test, against about 20 pseudouridine (Ψ) pairs. About 86% of those m6A pairs are 11 to 50 nt apart.

## Questions

1. **Main question:** in RNA whose m6A was placed at random, how often does the usual test report a false link or a false exclusion?
2. **Method question:** does ModEcho remove those false answers and still find real links?
3. **Is it useful for messenger RNA?** Are there still false answers at 11 to 50 nt, where most natural pairs are?

## Data

The same study and sequencing run as the [first test](PROTOCOL.md) (Diensthuber et al., *NAR* 2026, ENA ERR15201772): four synthetic RNAs with m6A at 0, 12.5, 25, 50, 75 and 100%, three samples each.

The public files hold no m6A calls, so we make them from the raw signal.

| Step | Fixed choice |
|---|---|
| Raw signal | the raw files numbered 8 and 7 of the run (about 44 GB) |
| Which reads | up to 2,050 per sample and RNA, picked by a hash of the read name; every unmodified read available. The list is in `experiment/m6a_reads.tsv.gz` |
| Which sample a read is from | the authors' own files |
| Software | Dorado 2.2.0 |
| Models | `rna004_130bps_sup@v5.2.0` with `inosine_m6A_2OmeA@v1` and `pseU_2OmeU@v1` |

Version 5.2.0 was chosen over the newer 6.0.0 because the public messenger RNA files we would look at next appear to use it. A result holds for this version only.

The list holds 127,389 reads. Every m6A sample has at least 1,646 reads for each RNA, and most have 2,050. The three unmodified samples together have 1,372, 1,417, 867 and 1,962 for RNAs 2244, 2459, 2595 and 2709.

**Groups**

- **Independent pairs:** the 12.5 to 75% samples. m6A was mixed in at random, so every link or exclusion is false.
- **Strong links:** half unmodified and half 100% molecules, so all sites go together.
- **Moderate links:** half 25% and half 75% molecules.

**Split by sequence:** calibrate on RNAs 2244 and 2459, test on 2595 and 2709.

## Seen before writing this

- From a [trial](../notebooks/m6a_trial_colab.ipynb) on 1,827 reads: how often m6A is called at each level, on the two calibration RNAs only. With this model: 1.3% at 0, 12.9% at 25, 27.2% at 50, 48.4% at 75 and 61.4% at 100%.
- Read counts per sample, and how many pairs the RNA sequences allow at each distance.
- The full Ψ result. The rules below are the same as for Ψ.
- No link or exclusion between m6A sites, and no m6A rate on the two test RNAs.

## Method and settings

Methods, settings and scoring are those of the [first plan](PROTOCOL.md), using the same code: the usual test, the two published adjustments, the share rule and ModEcho; confidence 0.7; at least 100 molecules per pair; each site modified in 10 to 90% of them; near is 1 to 10 nt and far is 11 to 50 nt; up to 2,000 molecules per set.

Different from the first plan:

- **Unmodified RNA is scarce.** The three unmodified samples are pooled, and the same pool is used with each of the three 100% samples. Both halves of a linked set have the same size.
- **Sensitivity checks** use 1,000 and 500 molecules, and a confidence of 0.5.
- **DRACH sites** (the sequence pattern where natural m6A sits) are also reported on their own.

## Answers and gates

**False exclusion among near pairs, usual test:** common if at least 10% and the 95% interval lies above 5%; rare if the interval lies below 5% and the average artefact is weaker than an odds ratio of 0.77 at every near distance; otherwise unclear.

| Gate | Pass if |
|---|---|
| G1 problem exists | the usual test gives a false answer for ≥ 10% of near independent pairs |
| G2 few false calls | ModEcho gives a false answer for ≤ 5% of independent pairs, near and far |
| G3 keeps real neighbours | ModEcho finds ≥ 80% of strong near links |
| Far problem | the usual test gives a false answer for ≥ 10% of far independent pairs |

Fewer than 100 pairs in a group gives "not enough data", not a pass.

## Decision

| Result | What we do |
|---|---|
| G1 fails | The usual test is good enough for m6A here. Publish that. Do not add m6A to the tool |
| G1 passes, G2 or G3 fails | Publish the measurement. Do not add m6A to the tool |
| G1 to G3 pass, no far problem | Add m6A for close pairs only, and say plainly that most m6A pairs in messenger RNA do not need it |
| G1 to G3 pass, far problem | Add m6A for close and far pairs, then write a plan for messenger RNA |

The sensitivity checks, the DRACH result and the moderate links are reported and do not change the decision.

## Limits, stated before the result

- **Real exclusion cannot be tested.** There is no public RNA with known exclusive m6A pairs that we know of.
- **The RNA is unlike messenger RNA.** m6A sits at any A, far more densely than in nature, so a false signal here may be stronger than in a cell.
- **DRACH pairs are few:** the test RNAs hold at most 18 near and 99 far DRACH pairs. The same pairs are measured again in each sample, so the counts look larger than the evidence is.
- **The 12.5% samples may add little.** The model misses part of the m6A, so many of their sites will fall below the 10% rule.
- The three strong-link sets share their unmodified half, so they are not fully separate repeats.
- Links between m6A and other marks are not tested. Ψ calls are saved for later work and are not used here.
- One lab, one sequencing run and one model version.
