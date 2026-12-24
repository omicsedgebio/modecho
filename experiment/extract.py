"""Stream the archive once, report what each wanted BAM holds, and save its calls as probability matrices.

    python -m experiment.extract REF.fa OUT_DIR

The BAMs sit in front of ~470 GB of raw signal, so we stop reading as soon as every wanted BAM has been seen.
The reports hold tags and read counts only. Nothing here computes or prints a modification rate; that happens in
experiment.analyze, which the workflow runs only once the protocol is locked. Each barcode is saved as soon as it is
done, so a run that is cut short still leaves what it finished.
"""

import hashlib
import json
import re
import sys
import tarfile
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pysam

from experiment.download import ResumingReader
from experiment.samples import CALLS, LEVELS, UNMODIFIED, URL, wanted_barcodes
from modecho.reads import load_molecules

MAX_READS = 3000  # per construct and barcode


def read_fasta(path):
    seqs = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        else:
            seqs[name] += line.strip().upper().replace("U", "T")
    return seqs


def stream_bams(fileobj, out_dir, wanted):
    """Write wanted BAMs to out_dir, yielding (barcode, path). Fails if the archive ends or raw signal starts first."""
    left = set(wanted)
    with tarfile.open(fileobj=fileobj, mode="r|gz") as tar:
        for member in tar:
            m = re.search(r"bc_(\d+)_s\.bam$", member.name)
            if m and int(m[1]) in left:
                path = Path(out_dir) / f"bc{int(m[1])}.bam"
                with open(path, "wb") as fh:
                    src = tar.extractfile(member)
                    while block := src.read(1 << 20):
                        fh.write(block)
                if path.stat().st_size != member.size:
                    raise OSError(f"{path}: incomplete")
                left.discard(int(m[1]))
                yield int(m[1]), path
                if not left:
                    return
            elif member.name.endswith(".pod5"):
                break
    raise RuntimeError(f"barcodes not found before the raw signal: {sorted(left)}")


def mods_for(barcode):
    if barcode in UNMODIFIED:
        return list(CALLS)
    return [mod for mod, levels in LEVELS.items() if any(barcode in reps for reps in levels.values())]


def usable(read):
    return not (read.is_unmapped or read.is_reverse or read.is_secondary or read.is_supplementary)


def preflight(barcode, path):
    codes, reads = Counter(), Counter()
    with pysam.AlignmentFile(path) as bam:  # opening checks the end-of-file marker
        for r in bam.fetch(until_eof=True):
            if usable(r):
                reads[r.reference_name] += 1
                tag = r.get_tag("MM") if r.has_tag("MM") else ""
                codes.update(re.findall(r"([A-Z][+-][^,;]+)", tag))
    return {"barcode": barcode, "reads": dict(reads), "codes": dict(codes)}


def matrices(barcode, path, ref, out_dir):
    ids = {}
    with pysam.AlignmentFile(path) as bam:
        for r in bam.fetch(until_eof=True):
            if usable(r):
                ids.setdefault(r.reference_name, []).append(hashlib.sha1(r.query_name.encode()).hexdigest())
    # smallest hashes: a random-looking choice that is the same on every run
    cut = {c: sorted(h)[:MAX_READS][-1] for c, h in ids.items()}
    chosen = {c: [] for c in ids}
    with pysam.AlignmentFile(path) as bam:
        for r in bam.fetch(until_eof=True):
            if usable(r) and hashlib.sha1(r.query_name.encode()).hexdigest() <= cut[r.reference_name]:
                chosen[r.reference_name].append(r)
    shapes = {}
    for contig, reads in chosen.items():
        for mod in mods_for(barcode):
            m = load_molecules(reads, ref[contig], *CALLS[mod])
            path = Path(out_dir) / f"{mod}.bc{barcode}.{contig}.npz"
            np.savez_compressed(path, prob=m.prob, positions=m.positions, identity=m.identity)
            shapes[f"{mod}.{contig}"] = m.prob.shape
    return shapes


def work(job):
    barcode, path, ref, out_dir = job
    report_path = Path(out_dir) / f"report.bc{barcode}.json"
    try:
        report = preflight(barcode, path) | {"bam_bytes": Path(path).stat().st_size}
        report_path.write_text(json.dumps(report))  # saved first, so it survives a problem in the matrices
        report["shapes"] = matrices(barcode, path, ref, out_dir)
        report_path.write_text(json.dumps(report))
        return report
    finally:
        Path(path).unlink()  # our own temporary copy; frees disk for the next BAM


def main(argv):
    ref, out_dir = read_fasta(argv[0]), Path(argv[1])
    out_dir.mkdir(parents=True, exist_ok=True)
    source = ResumingReader(URL)
    try:
        with ProcessPoolExecutor() as pool:
            jobs, start = [], time.time()
            wanted = wanted_barcodes()
            for b, p in stream_bams(source, out_dir, wanted):
                jobs.append(pool.submit(work, (b, p, ref, out_dir)))
                minutes = (time.time() - start) / 60
                print(f"{len(jobs)}/{len(wanted)} bc{b} at {source.offset / 1e9:.2f} GB, {minutes:.0f} min", flush=True)
            report = [j.result() for j in jobs]
    finally:
        source.close()
        print(f"read {source.offset / 1e9:.1f} GB, problems: {dict(source.problems)}")
    (out_dir / "preflight.json").write_text(json.dumps(sorted(report, key=lambda r: r["barcode"]), indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
