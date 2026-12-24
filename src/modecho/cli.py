"""modecho reads.bam transcripts.fa > pairs.tsv"""

import argparse
import csv
import hashlib
import re
import sys
from collections import Counter
from contextlib import nullcontext
from importlib.resources import files

import numpy as np
import pysam

from .links import link_pairs, pool
from .null import ArtefactLevel, distance_bin, label_pairs
from .reads import load_molecules

BASE, CODE = "T", "17802"  # pseudouridine, the only mark with a measured false-signal level so far
CALIBRATION = files("modecho") / "calibration" / "pseU_v5.1.0.json"
TESTED_MODEL = r"rna004_130bps_(hac|sup)@v5\.1\.0_pseU@v1"
MAX_DISTANCE = 50
MAX_TRANSCRIPT = 200_000  # the longest human transcripts are about 100 kb; anything longer is a chromosome
COLUMNS = (
    *("transcript", "position_a", "position_b", "distance", "molecules", "both", "only_a", "only_b", "neither"),
    *("odds_ratio", "artefact_odds_ratio", "label"),
)


def pseudouridine_models(header) -> set[str]:
    return set(re.findall(r"rna\d+[^\s,;]*?pseU[^\s,;]*", str(header)))


def check_model(header, allow_untested):
    """An error text if the file used another model, a warning if it does not say, otherwise nothing."""
    models = pseudouridine_models(header)
    if not models:
        return None, "the file does not record its pseudouridine model. Results are only tested for v5.1.0."
    other = sorted(m for m in models if not re.fullmatch(TESTED_MODEL, m))
    if not other:
        return None, None
    message = f"calls come from {', '.join(other)}, but the false signal was measured with v5.1.0."
    if allow_untested:
        return None, message + " Labels may be wrong."
    return message + " Use --allow-untested-model to run anyway.", None


def usable(read):
    return not (read.is_unmapped or read.is_reverse or read.is_secondary or read.is_supplementary)


def name_hash(read):
    return hashlib.sha1(read.query_name.encode()).digest()


def choose_reads(bam, transcript, limit):
    """About `limit` molecules at every position, in a random-looking order that is the same on every run.

    Reads are often pieces of a transcript. Counting reads per transcript would leave long ones nearly empty, so a read
    is skipped only if the stretch it covers is already deep enough.
    """
    spans = sorted((name_hash(r), r.reference_start, r.reference_end) for r in bam.fetch(transcript) if usable(r))
    depth, chosen = np.zeros(bam.get_reference_length(transcript), dtype=int), set()
    for name, start, end in spans:
        if np.median(depth[start:end]) < limit:
            depth[start:end] += 1
            chosen.add(name)
    return [r for r in bam.fetch(transcript) if usable(r) and name_hash(r) in chosen]


def pairs_in_blocks(calls, positions, min_reads, block=500):
    """Same pairs as link_pairs on the whole transcript, without holding every site-by-site table at once."""
    parts = []
    for start in range(0, len(positions), block):
        own = positions[start : start + block]
        end = np.searchsorted(positions, own[-1] + MAX_DISTANCE, side="right")
        found = link_pairs(calls[:, start:end], positions[start:end], MAX_DISTANCE, min_reads)
        keep = found.pos_a <= own[-1]
        parts.append(type(found)(*(value[keep] for value in vars(found).values())))
    return pool(parts)


def rows(transcripts, pairs, level, labels):
    artefact = np.exp(np.array(level.mu)[distance_bin(pairs.distance)])
    neither = pairs.n - pairs.both - pairs.only_a - pairs.only_b
    for k in range(len(pairs)):
        counts = (int(x[k]) for x in (pairs.n, pairs.both, pairs.only_a, pairs.only_b, neither))
        yield (
            transcripts[k],
            pairs.pos_a[k] + 1,
            pairs.pos_b[k] + 1,
            pairs.distance[k],
            *counts,
            f"{np.exp(pairs.log_or[k]):.3g}",
            f"{artefact[k]:.3g}",
            labels[k],
        )


def parser():
    p = argparse.ArgumentParser(
        prog="modecho",
        description="For each pair of pseudouridine sites on the same RNA molecules: is the link, or the avoidance, "
        "more than the sequencer's own false signal?",
        epilog="Tested on synthetic RNA with Dorado v5.1.0 calls only. Not for medical use.",
    )
    p.add_argument("bam", help="reads aligned to transcripts, sorted and indexed, with modification tags (MM/ML)")
    p.add_argument("fasta", help="the transcript sequences the reads were aligned to")
    p.add_argument("-o", "--output", help="where to write the table (default: the screen)")
    p.add_argument("-t", "--transcript", action="append", help="only this transcript; can be repeated")
    p.add_argument("--min-reads", type=int, default=100, help="molecules with calls at both sites (default: 100)")
    p.add_argument("--depth", type=int, default=2000, help="molecules used at each position, about (default: 2000)")
    p.add_argument("--allow-untested-model", action="store_true", help="run on calls from another model")
    return p


def analyse(bam, fasta, args):
    """All pairs in the file, judged together so that the 5% false-discovery limit covers the whole table."""
    lengths = dict(zip(bam.references, bam.lengths, strict=True))
    mapped = {s.contig: s.mapped for s in bam.get_index_statistics()}
    if unknown := sorted(set(args.transcript or ()) - set(lengths)):
        raise ValueError(f"not in the BAM: {', '.join(unknown)}")
    wanted = args.transcript or [t for t in bam.references if mapped[t] >= args.min_reads]
    if any(lengths[t] > MAX_TRANSCRIPT for t in wanted):
        raise ValueError("the reads are aligned to a genome. Align them to transcript sequences instead.")
    names, parts, molecules, wanted_set = [], [], 0, set(wanted)
    with pysam.FastxFile(fasta) as records:
        for record in records:
            if record.name not in wanted_set:
                continue
            if len(record.sequence) != lengths[record.name]:
                raise ValueError(f"{record.name} has a different length in the FASTA and the BAM")
            wanted_set.discard(record.name)
            m = load_molecules(choose_reads(bam, record.name, args.depth), record.sequence, BASE, CODE)
            molecules += len(m.prob)
            if len(m.prob):
                parts.append(pairs_in_blocks(m.calls(), m.positions, args.min_reads))
                names += [record.name] * len(parts[-1])
    if wanted_set:
        raise ValueError(f"{len(wanted_set)} transcripts are missing from the FASTA, such as {sorted(wanted_set)[0]}")
    if wanted and not molecules:
        raise ValueError("no pseudouridine calls (T+17802 in the MM tag) were found")
    return names, pool(parts) if parts else None


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        with pysam.AlignmentFile(args.bam) as bam:
            if not bam.has_index():
                raise ValueError(f"no index. Run: samtools index {args.bam}")
            error, warning = check_model(bam.header, args.allow_untested_model)
            if error:
                raise ValueError(error)
            if warning:
                print(f"modecho: warning: {warning}", file=sys.stderr)
            names, pairs = analyse(bam, args.fasta, args)
    except (OSError, ValueError) as problem:
        raise SystemExit(f"modecho: {problem}") from None
    level = ArtefactLevel.load(CALIBRATION)
    labels = label_pairs(pairs, level) if pairs else []
    with open(args.output, "w", newline="") if args.output else nullcontext(sys.stdout) as out:
        table = csv.writer(out, delimiter="\t", lineterminator="\n")
        table.writerow(COLUMNS)
        if pairs:
            table.writerows(rows(names, pairs, level, labels))
    print(f"modecho: {len(labels)} pairs judged", file=sys.stderr)
    for label, count in Counter(labels).most_common():
        print(f"  {count:>8}  {label}", file=sys.stderr)


if __name__ == "__main__":
    main()
