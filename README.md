# ModEcho

**Two RNA modifications seem to avoid each other, or to go together, on the same molecule. Is that biology, or the sequencer?**

> **Status: early development.** The method works on simulated data. The test on real sequencing data has not been run, so please don't use it for conclusions yet.

## The problem

Nanopore direct RNA sequencing reads modifications such as m6A on single molecules. Several bases sit in the pore at once, so one mark can disturb how its neighbour is read, in two ways:

```text
                     really there     what is called    what it looks like
a mark hides one     ──●──●──────     ──●─────────      "these two avoid each other"
a mark fakes one     ──●─────────     ──●──○──────      "these two go together"
```

## What ModEcho does

It measures how strongly **independent** marks appear associated at each distance, using RNA where marks were placed at random. A pair must go beyond that level to count.

| Label | Meaning |
|---|---|
| link beyond artefact | found together more than the artefact explains |
| exclusion beyond artefact | found together less than the artefact explains |
| artefact explains it | looks associated, but no more than independent marks do |
| no association | nothing seen |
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
- Finding real exclusion has only been shown in simulation, because no RNA with known exclusive pairs was found.
- Not tested on natural RNA. Research use only.

## Data and licence

Test data: Diensthuber et al., *Nucleic Acids Research* 2026, [doi:10.1093/nar/gkag349](https://doi.org/10.1093/nar/gkag349), ENA PRJEB91026. Code: MIT.
