<h1 align="center">ModEcho</h1>

<p align="center"><b>Do two marks on an RNA molecule really affect each other, or did the sequencer make it look that way?</b></p>

<p align="center">
<img alt="status: early development" src="https://img.shields.io/badge/status-early%20development-b0501c"/>
<a href="https://github.com/omicsedgebio/modecho/actions/workflows/tests.yml"><img alt="tests" src="https://github.com/omicsedgebio/modecho/actions/workflows/tests.yml/badge.svg"/></a>
<a href="LICENSE"><img alt="license: MIT" src="https://img.shields.io/badge/license-MIT-33568f"/></a>
</p>

## The problem

RNA molecules carry small chemical **marks**. Scientists look for marks that go together, or avoid each other, because that can hint at how cells control their genes.

Nanopore sequencers can read these marks on single molecules, but marks that sit close together can confuse the reading:

<p align="center"><img src="docs/img/problem.svg" width="880" alt="Left: two real marks sit close together but the sequencer reports only one, so they seem to avoid each other. Right: there is one real mark but the sequencer reports a second, false one, so two marks seem to go together."/></p>

## How ModEcho works

<p align="center"><img src="docs/img/how-it-works.svg" width="880" alt="Three steps. 1: use RNA whose marks were placed at random, so no two are truly connected. 2: measure the false signal at each distance. 3: compare your pair with it; only what goes beyond the false signal counts."/></p>

## What it tells you

<p align="center"><img src="docs/img/answers.svg" width="880" alt="Five answers. Link beyond artefact: they go together, beyond the false signal. Exclusion beyond artefact: they avoid each other, beyond the false signal. Artefact explains it: the false signal explains it. No association: no connection seen. Cannot tell: not enough evidence to say."/></p>

"Artefact" means a false signal made by the measurement, not by biology.

## Where the project is now

<p align="center"><img src="docs/img/progress.svg" width="880" alt="Step 1, build the method: done, works on simulated data. Step 2, lock the test plan before seeing any result: done. Step 3, test on real sequencing data: done. Step 4, publish the result whatever it shows: we are here."/></p>

**First real test, on RNA with known answers:**

| Marks up to 10 bases apart | Usual test | ModEcho |
|---|---|---|
| Wrongly says "linked" or "avoiding" | 19.5% of pairs | 1.1% of pairs |
| Finds strong, real links | 97.5% | 90.6% |

ModEcho still misses most weaker links at this distance. [Full result](docs/RESULTS.md) · [Test plan, fixed beforehand](docs/PROTOCOL.md)

**Second test, on human ribosomal RNA:**

| Marks 4 to 50 bases apart | Usual test | ModEcho |
|---|---|---|
| False alarms | 6.6% of pairs | 1.5% of pairs |

Closer than 4 bases, the usual test was wrong about half the time, and ModEcho almost always said "cannot tell". [Full result](docs/RESULTS_2_natural_rna.md) · [Test plan, fixed beforehand](docs/PROTOCOL_2_natural_rna.md)

**Next test:** the same question for m6A, the most common mark inside human messenger RNA. [Test plan, fixed beforehand](docs/PROTOCOL_3_m6a.md)

**Please don't use ModEcho for conclusions yet:** it has passed two tests, on one mark, and has not been tried on messenger RNA.

## Try it

```bash
pip install git+https://github.com/omicsedgebio/modecho
modecho reads.bam transcripts.fa -o pairs.tsv
```

**You need** nanopore direct RNA reads with pseudouridine calls from Dorado v5.1.0, aligned to transcript sequences (not a genome), sorted and indexed.

**You get** one row per pair of marks, with the molecule counts behind it:

| transcript | position_a | position_b | molecules | odds_ratio | artefact_odds_ratio | label |
|---|---|---|---|---|---|---|
| cc6m_2244 | 38 | 40 | 242 | 1.66 | 1.6 | cannot tell |
| cc6m_2244 | 38 | 46 | 261 | 1.13 | 1.1 | no association |

An odds ratio above 1 means the marks are seen together more than chance, below 1 less than chance. `artefact_odds_ratio` is the average false signal at that distance.

## Good to know

- Tested so far on one mark only: pseudouridine (Ψ).
- Marks 1 to 3 bases apart mostly get "cannot tell": the false signal is too variable there.
- ModEcho does not find marks. It checks marks that other software has already found.
- We found no public RNA with marks known to avoid each other, so that answer has only been checked in simulation.

## Test data

Public data from Diensthuber et al., *Nucleic Acids Research* 2026 ([paper](https://doi.org/10.1093/nar/gkag349), ENA PRJEB91026).
