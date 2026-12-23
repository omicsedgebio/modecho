# ModEcho

**Two RNA modifications show up together on the same molecule. Are they really linked, or is one just an echo of the other?**

> **Status: early development.** The method works on simulated data. The test on real sequencing data has not been run, so please don't use it for conclusions yet.

## The problem

Nanopore direct RNA sequencing reads modifications such as m6A on single molecules. Several bases sit in the pore at once, so one modified base also changes the signal of its neighbours and can cause a false call next door. On that molecule, the real mark and its echo look like a pair.

```text
what is there     ───●─────────     one real mark
what is called    ───●─○───────     the mark and its echo
what it looks like   └─┘            "these two are linked"
```

## What ModEcho does

It measures how strongly unlinked sites *appear* linked at each distance, using RNA where modifications were placed at random. A pair must beat that level to count.

| Label | Meaning |
|---|---|
| supported | stronger than an echo would explain |
| echo explains it | looks linked, but no more than unlinked RNA does |
| no link | no association seen |
| cannot tell | too few molecules, or no calibration at this distance |

## Try it

```bash
git clone https://github.com/omicsedgebio/modecho
cd modecho
pip install -e '.[dev]'
pytest
```

## How it will be tested

The plan, data and pass marks are in [docs/PROTOCOL.md](docs/PROTOCOL.md). They are fixed before the data are analysed, and the result will be published either way.

## Limits

- Not a modification caller: it checks calls you already have.
- Not tested on natural RNA.
- Research use only.

## Data and licence

Test data: Diensthuber et al., *Nucleic Acids Research* 2026, [doi:10.1093/nar/gkag349](https://doi.org/10.1093/nar/gkag349), ENA PRJEB91026. Code: MIT.
