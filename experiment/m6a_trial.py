"""Does calling m6A ourselves work, and what would the full job cost?

    python -m experiment.m6a_trial CALLS.bam REF.fa LABELS.tsv SECONDS OUT.json

A trial, not a test: it reports how often m6A is called at each known level, on the two calibration RNAs only, and never
looks at pairs of sites. The other two RNAs stay unseen for a later, locked test.
"""

import json
import sys
from collections import Counter
from itertools import pairwise
from pathlib import Path

import pysam

from experiment.samples import TEST, TRAIN, UNMODIFIED
from modecho.reads import load_molecules

M6A_LEVELS = {12.5: (19, 20, 21), 25: (22, 23, 24), 50: (25, 26, 27), 75: (28, 29, 30), 100: (31, 32, 33)}
LEVEL = {b: level for level, reps in M6A_LEVELS.items() for b in reps} | dict.fromkeys(UNMODIFIED, 0)


def read_labels(path):
    """{read id: barcode}"""
    rows = (line.split("\t") for line in Path(path).read_text().splitlines())
    return {read_id: int(barcode) for read_id, barcode in rows}


def summarise(bam_path, sequences, labels, seconds):
    by_level, usable, called = {}, Counter(), 0
    with pysam.AlignmentFile(bam_path, check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary:
                continue
            called += 1
            if read.is_unmapped or read.is_reverse or read.query_name not in labels:
                continue
            level = LEVEL[labels[read.query_name]]
            usable[level] += 1
            if read.reference_name in TRAIN:
                by_level.setdefault(level, {}).setdefault(read.reference_name, []).append(read)
    out = {"reads_called": called, "seconds": seconds, "seconds_per_read": seconds / max(called, 1), "levels": {}}
    for level in sorted(by_level):
        modified = known = molecules = 0
        for contig, reads in by_level[level].items():
            calls = load_molecules(reads, sequences[contig], "A", "a").calls()
            molecules += len(calls)
            modified += int((calls == 1).sum())
            known += int((calls >= 0).sum())
        out["levels"][str(level)] = {
            "usable_reads_all_rnas": usable[level],
            "molecules_measured": molecules,
            "m6A_called": modified / known if known else None,
            "sites_with_a_clear_call": known,
        }
    shares = [v["m6A_called"] for v in out["levels"].values() if v["m6A_called"] is not None]
    out["rises_with_level"] = len(shares) >= 3 and all(a < b for a, b in pairwise(shares))
    return out


def main(argv):
    bam, fasta, labels, seconds, output = argv
    with pysam.FastxFile(fasta) as records:
        sequences = {r.name: r.sequence for r in records if r.name in TRAIN + TEST}
    result = summarise(bam, sequences, read_labels(labels), float(seconds))
    Path(output).write_text(json.dumps(result, indent=1))
    print(f"{result['reads_called']} reads called, {result['seconds_per_read']:.3f} s each")
    print("real m6A level   called as m6A   molecules")
    for level, v in result["levels"].items():
        print(f"{level:>13}%   {100 * v['m6A_called']:>12.1f}%   {v['molecules_measured']:>9}")
    print("rises with the real level:", "yes" if result["rises_with_level"] else "NO")


if __name__ == "__main__":
    main(sys.argv[1:])
