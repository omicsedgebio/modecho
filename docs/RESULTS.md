# First real-data result: pseudouridine (Ψ)

Run [51491979977](https://github.com/omicsedgebio/modecho/actions/runs/51491979977) on 2026-12-24, at commit `9f19ab6`, following the [locked test plan](PROTOCOL.md) with no deviations. Marks in the "independent" RNA were placed at random, so every link or exclusion found there is false.

## Answers

| Question | Answer |
|---|---|
| Is false exclusion common among close Ψ pairs (1–10 nt)? | **Unclear.** The usual test called 5.6% of them exclusive (95% interval 5.0–6.3%). The plan needed at least 10% for "common" and an interval below 5% for "rare". |
| G1: is there a problem to solve? | **Pass.** The usual test gave a false answer for 19.5% of close pairs: 13.9% false links and 5.6% false exclusions. |
| G2: does ModEcho give few false calls? | **Pass.** 1.1% of close pairs and 1.9% of far pairs (limit 5%). |
| G3: does ModEcho keep strong, real links? | **Pass.** It found 90.6% of close ones (needed 80%). |

## By distance

| Distance (nt) | Usual test: false links | Usual test: false exclusions | ModEcho: any false call | ModEcho: strong links found | ModEcho: moderate links found |
|---|---|---|---|---|---|
| 1 | 43.0% | 14.9% | 0.3% | 57.1% | 2.8% |
| 2 | 37.8% | 11.1% | 0.2% | 82.7% | 4.3% |
| 3 | 14.9% | 13.7% | 0.4% | 90.6% | 7.1% |
| 4 | 8.7% | 8.6% | 0.7% | 95.3% | 19.3% |
| 5–6 | 7.4% | 3.3% | 1.3% | 95.5% | 23.9% |
| 7–10 | 6.1% | 0.9% | 1.5% | 96.0% | 38.4% |
| 11–20 | 6.1% | 0.1% | 2.0% | 96.6% | 46.1% |
| 21–50 | 5.7% | 0.0% | 1.9% | 96.4% | 47.4% |

## What limits this result

- **Marks 1–3 nt apart mostly get "cannot tell".** This was counted after the planned analysis. ModEcho gave no verdict for more than 99% of independent pairs 1–2 nt apart and 61% at 3 nt, but under 1% from 4 nt on. The few false calls at 1–3 nt come from holding back, not from telling the difference.
- **ModEcho misses most moderate links at close range.** It found 23.8% of them within 10 nt, and 2.8% between neighbouring bases. Very close to a mark it is cautious rather than sharp.
- **The false signal varies a lot from pair to pair** within 3 nt, in both directions. Its average is therefore close to "no effect" at 3 nt even though false calls are common there. The plan's "rare" rule looks at that average, so it can understate the problem.
- **Fewer molecules change the picture.** With 500 molecules per RNA instead of 2,000, the usual test gave a false answer for 4.6% of close pairs, so G1 would not pass and false exclusion would read "rare". With 200 there were too few pairs to judge. Counting less certain calls (0.5 instead of 0.7) moved false exclusion from "unclear" to "rare" (4.2%).
- **The published adjustment cannot be compared fairly on real links here.** It corrects for a molecule's overall modification level, and our linked samples were made by mixing molecules with different levels, so it removes those links by design. On independent RNA the comparison is fair: it gave false answers for 12.4% of close pairs.
- One mark, one model version, one sequencing run, and synthetic RNA. Real exclusion was not tested.

## What follows, by the plan

- No claim that false exclusion is common or rare.
- All three gates pass, so a tool for Ψ is worth building.
- The follow-up on published exclusive pairs in natural RNA was tied to a "common" answer, so it does not start on this result.
