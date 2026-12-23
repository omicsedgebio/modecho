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

<p align="center"><img src="docs/img/progress.svg" width="880" alt="Step 1, build the method: done, works on simulated data. Step 2, lock the test plan before seeing any result: we are here. Step 3, test on real sequencing data: not done. Step 4, publish the result whatever it shows: not done."/></p>

**Please don't use ModEcho for conclusions yet.** It has not been tested on real sequencing data. The [test plan](docs/PROTOCOL.md) says what will count as success or failure.

## Try it

There is no ready-made command yet. You can install the code and run its checks on simulated data:

```bash
git clone https://github.com/omicsedgebio/modecho
cd modecho
pip install -e '.[dev]'
pytest
```

## Good to know

- ModEcho does not find marks. It checks marks that other software has already found.
- We found no public RNA with marks known to avoid each other, so that answer has only been checked in simulation.
- It has not been tested on RNA from living cells. For research use only.

## Data and licence

The test will use public data from Diensthuber et al., *Nucleic Acids Research* 2026 ([paper](https://doi.org/10.1093/nar/gkag349), ENA accession PRJEB91026). The code is under the [MIT licence](LICENSE).
