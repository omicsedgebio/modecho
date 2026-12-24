"""Call m6A from raw signal, one small piece at a time, so a run that stops can pick up where it was.

    python -m experiment.m6a_calls choose LABEL_DIR WORK_DIR READS.tsv.gz      which reads to call (done once)
    python -m experiment.m6a_calls run SAVE_DIR WORK_DIR DORADO MODEL_DIR REF.fa [HOW_MANY_PIECES]
    python -m experiment.m6a_calls collect SAVE_DIR REF.fa OUT_DIR

Nothing here computes or prints a modification rate or looks at pairs of sites. That is experiment.m6a, which runs only
once docs/PROTOCOL_3_m6a.md is locked.
"""

import gzip
import hashlib
import json
import subprocess
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pysam

from experiment.extract import read_fasta, usable
from experiment.m6a_trial import LEVEL
from experiment.raw_slice import (
    PIECE,
    RAW_FILES,
    SPARE,
    batch_starts,
    copy_reads,
    fetch_ends,
    fetch_piece,
    lay_out,
    read_rows,
)
from experiment.samples import TEST, TRAIN
from modecho.reads import load_molecules

READS = Path(__file__).with_name("m6a_reads.tsv.gz")
PER_RNA = 2050  # molecules per sample and RNA: the plan uses 2,000, and a few are always lost
BASE_MODEL = "rna004_130bps_sup@v5.2.0"
MARK_MODELS = (f"{BASE_MODEL}_inosine_m6A_2OmeA@v1", f"{BASE_MODEL}_pseU_2OmeU@v1")
MARKS = {"m6A": ("A", "a"), "pseU": ("T", "17802")}  # Ψ calls are saved for later work; the plan does not use them
TRIES = 5


class Index:
    """Where every read and every batch of signal sits in one raw file. Fetched once, then kept on disk."""

    def __init__(self, raw_file, work):
        number = RAW_FILES.index(raw_file)
        saved, laid_out = Path(work) / f"ends{number}", Path(work) / f"index{number}.pod5"
        if not saved.exists():
            retry(fetch_ends, raw_file, saved)
        self.raw_file, self.ends = raw_file, saved.read_bytes()
        lay_out(laid_out, raw_file.size, self.ends)
        self.starts, self.rows = batch_starts(laid_out)
        ids, first, last = read_rows(laid_out)
        self.batches = {i: (int(a) // self.rows, int(b) // self.rows) for i, a, b in zip(ids, first, last, strict=True)}

    def pieces(self):
        return range(0, len(self.starts) - 1, PIECE)


def retry(function, *args):
    for attempt in range(TRIES):
        try:
            return function(*args)
        except (OSError, ValueError) as error:
            if attempt == TRIES - 1:
                raise
            print(f"  trying again: {error}", flush=True)
            time.sleep(10 * (attempt + 1))


def choose(label_dir, available):
    """{read id: barcode}: for each sample and RNA, the reads with the smallest hashes. A choice blind to the signal."""
    chosen = {}
    for barcode in LEVEL:
        by_rna = {}
        for line in (Path(label_dir) / f"bc{barcode}.tsv").read_text().splitlines():
            read_id, rna = line.split("\t")
            if read_id in available:
                by_rna.setdefault(rna, []).append(read_id)
        for rna in TRAIN + TEST:
            ranked = sorted(by_rna.get(rna, []), key=lambda i: hashlib.sha1(i.encode()).hexdigest())
            chosen |= dict.fromkeys(ranked[:PER_RNA], barcode)
    return chosen


def read_choice(path=READS):
    with gzip.open(path, "rt") as fh:
        return {read_id: int(barcode) for read_id, barcode in (line.split("\t") for line in fh)}


def prepare(index, first, chosen, work, name):
    """Fetch one piece and keep its chosen reads. Returns (small raw file, reads kept, reads lost)."""
    last = min(first + PIECE + SPARE, len(index.starts) - 1)
    here = [i for i in chosen if first <= index.batches.get(i, (-1, 0))[0] < min(first + PIECE, last)]
    whole = [i for i in here if index.batches[i][1] < last]
    partial, small = Path(work) / f"{name}.partial.pod5", Path(work) / f"{name}.pod5"
    retry(fetch_piece, index.raw_file, index.starts, first, last, partial, index.ends)
    small.unlink(missing_ok=True)  # our own leftover from an interrupted run
    copied = copy_reads(partial, small, whole)
    partial.unlink()
    return small, copied, len(here) - copied


def call_marks(dorado, models, raw, ref, bam, log):
    marks = ",".join(str(Path(models) / m) for m in MARK_MODELS)
    command = [dorado, "basecaller", str(Path(models) / BASE_MODEL), str(raw), "--reference", str(ref)]
    command += ["--modified-bases-models", marks, "--modified-bases-threshold", "0"]
    with open(bam, "wb") as out, open(log, "wb") as err:
        done = subprocess.run(command, stdout=out, stderr=err)
    if done.returncode:
        raise RuntimeError(f"Dorado stopped: {Path(log).read_text(errors='replace')[-2000:]}")


def run(save, work, dorado, models, ref, limit=None):
    save, work = Path(save), Path(work)
    save.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    chosen = read_choice()
    jobs = []
    for number, raw_file in enumerate(RAW_FILES):
        index = Index(raw_file, work)
        jobs += [(index, first, f"file{number}_batch{first:04d}") for first in index.pieces()]
    (save / "pieces.txt").write_text(str(len(jobs)))
    left = [job for job in jobs if not (save / f"{job[2]}.json").exists()][:limit]
    print(f"{len(jobs)} pieces in all, {len(left)} to do now", flush=True)
    started = time.time()
    with ThreadPoolExecutor(1) as background:  # fetch the next piece while the GPU works on this one
        waiting = [background.submit(prepare, i, first, chosen, work, name) for i, first, name in left[:1]]
        for k, (_, _, name) in enumerate(left):
            small, kept, lost = waiting.pop().result()
            if k + 1 < len(left):
                index, first, following = left[k + 1]
                waiting.append(background.submit(prepare, index, first, chosen, work, following))
            begun = time.time()
            bam = work / f"{name}.bam"
            call_marks(dorado, models, small, ref, bam, work / f"{name}.log")
            (save / f"{name}.bam").write_bytes(bam.read_bytes())
            record = {"reads": kept, "lost": lost, "seconds": round(time.time() - begun), "bytes": bam.stat().st_size}
            (save / f"{name}.json").write_text(json.dumps(record))  # written last: it marks the piece as finished
            small.unlink()
            bam.unlink()
            minutes = (time.time() - started) / 60
            print(
                f"{k + 1}/{len(left)} {name}: {kept} reads, {lost} lost, {minutes:.0f} min so far, "
                f"about {minutes / (k + 1) * (len(left) - k - 1):.0f} to go",
                flush=True,
            )


def collect(save, ref, out):
    """One matrix of calls per mark, sample and RNA, in the form the analysis reads."""
    save, out = Path(save), Path(out)
    records = {p.stem: json.loads(p.read_text()) for p in sorted(save.glob("file*.json"))}
    expected = int((save / "pieces.txt").read_text())
    if len(records) != expected:
        raise SystemExit(f"{len(records)} of {expected} pieces are finished. Run the step before this one again.")
    chosen, sequences, groups = read_choice(), read_fasta(ref), {}
    for name, record in records.items():
        if (save / f"{name}.bam").stat().st_size != record["bytes"]:
            raise SystemExit(f"{name}.bam is incomplete")
        with pysam.AlignmentFile(save / f"{name}.bam", check_sq=False) as bam:
            for read in bam.fetch(until_eof=True):
                if usable(read) and read.query_name in chosen and read.reference_name in TRAIN + TEST:
                    groups.setdefault((chosen[read.query_name], read.reference_name), []).append(read.to_string())
            header = bam.header
    out.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    for (barcode, rna), texts in sorted(groups.items()):
        reads = [pysam.AlignedSegment.fromstring(t, header) for t in texts]
        for mark, (base, code) in MARKS.items():
            m = load_molecules(reads, sequences[rna], base, code)
            np.savez_compressed(
                out / f"{mark}.bc{barcode}.{rna}.npz", prob=m.prob, positions=m.positions, identity=m.identity
            )
            counts[f"{mark}.bc{barcode}.{rna}"] = len(m.prob)
    totals = {k: sum(r[k] for r in records.values()) for k in ("reads", "lost", "seconds")}
    (out / "report.json").write_text(json.dumps({"pieces": len(records), **totals, "molecules": counts}, indent=1))
    print(f"{len(records)} pieces, {totals['reads']} reads, {totals['lost']} lost, {len(counts)} matrices")


def main(argv):
    task, *args = argv
    if task == "choose":
        labels, work, output = args
        available = set().union(*(Index(f, work).batches for f in RAW_FILES))
        chosen = choose(labels, available)
        with open(output, "wb") as raw, gzip.GzipFile("", "wb", 9, raw, mtime=0) as fh:  # same bytes on every run
            fh.write("".join(f"{i}\t{b}\n" for i, b in sorted(chosen.items())).encode())
        print(len(available), "reads in the two raw files,", len(chosen), "chosen")
    elif task == "run":
        run(*args[:5], limit=int(args[5]) if len(args) > 5 else None)
    elif task == "collect":
        collect(*args)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
