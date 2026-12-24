"""Which sample and which RNA does each raw read belong to?

    python -m experiment.m6a_labels OUT_DIR BARCODE...

The raw files do not say. The authors' BAMs do, so we take the read names from them. Each BAM is fetched on its own from
the middle of the archive.
"""

import sys
import tempfile
from pathlib import Path

import pysam

from experiment.raw_slice import fetch, inflate_from_middle, tar_entry
from modecho.cli import usable

# barcode: (roughly where its BAM ends in the archive, in GB, from the log of run 51476749463; size in bytes)
WHERE = {
    1: (12.48, 31258865),
    2: (17.17, 18113977),
    3: (5.84, 20566085),
    19: (2.64, 1032644644),
    20: (8.11, 908852505),
    21: (5.82, 649162908),
    22: (6.24, 398149347),
    23: (17.00, 212953297),
    24: (6.51, 272341054),
    25: (10.84, 258732576),
    26: (16.25, None),  # that run could not read it, so it reported no size; the file itself is fine
    27: (4.64, 212005450),
    28: (4.98, 346921055),
    29: (13.10, 183348788),
    30: (12.45, 253321947),
    31: (5.17, 182634093),
    32: (10.08, 466851877),
    33: (11.43, 590022388),
}
SLACK = 14_000_000


def fetch_bam(barcode, path):
    end, size = WHERE[barcode]
    span = size or 540_000_000
    raw = inflate_from_middle(fetch(int(end * 1e9 - span - SLACK), span + 2 * SLACK, 4), 3_000_000)
    at, entry = tar_entry(raw, f"curlcake_mod_pool1/bam/pod5---bc_{barcode}_s.bam")
    body = raw[at + 512 : at + 512 + entry.size]
    if len(body) != entry.size or (size and size != entry.size):
        raise OSError(f"barcode {barcode}: incomplete")
    Path(path).write_bytes(body)


def read_names(path):
    """{read name: RNA} for reads the analysis could use, and whether the file could be read to the end."""
    names = {}
    with pysam.AlignmentFile(path) as bam:
        try:
            for read in bam.fetch(until_eof=True):
                if usable(read):
                    names[read.query_name] = read.reference_name
        except OSError:
            return names, False
    return names, True


def main(argv):
    out = Path(argv[0])
    for barcode in map(int, argv[1:]):
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            path = Path(tmp) / f"bc{barcode}.bam"
            fetch_bam(barcode, path)
            names, complete = read_names(str(path))
        (out / f"bc{barcode}.tsv").write_text("".join(f"{n}\t{rna}\n" for n, rna in sorted(names.items())))
        print(f"barcode {barcode}: {len(names)} reads{'' if complete else ', file damaged'}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
