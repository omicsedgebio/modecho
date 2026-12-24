"""Does ModEcho stay honest on natural RNA? (docs/PROTOCOL_2_natural_rna.md)

python -m experiment.natural fetch BAM_DIR
python -m experiment.natural score BAM_DIR REF.fa KNOWN.bed OUT.json
"""

import json
import sys
import tarfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pysam

from experiment.analyze import block_interval
from experiment.baselines import adjusted_test
from experiment.download import ResumingReader
from modecho import cli
from modecho.links import EXCLUSION, LINK, NONE, link_pairs, pool, usual_test
from modecho.null import BIN_EDGES, CANNOT_TELL, ArtefactLevel, distance_bin, label_direction, label_pairs
from modecho.reads import load_molecules

ARCHIVE = "https://ftp.sra.ebi.ac.uk/vol1/run/ERR152"
SAMPLES = {
    "natural_2": "ERR15201787/h.sapiens_MCF7_wt_rep2",
    "copy_2": "ERR15201789/h.sapiens_MCF7_ivt_rep2",
    "natural_1": "ERR15201786/h.sapiens_MCF7_wt_rep1",
    "copy_1": "ERR15201788/h.sapiens_MCF7_ivt_rep1",
}
DEPTH, MIN_READS = 2000, 100  # the command's defaults
JUDGED_FROM = 4  # nt; closer pairs are reported but do not decide
FALSE_MAX, UPPER_MAX, ANSWERED_MIN, MIN_PAIRS = 0.05, 0.10, 0.80, 100
BLOCK, SEED = 100, 20261224


def fetch(sample, folder):
    """Save the BAM, which is the first file in the archive, and stop before the raw signal."""
    path = Path(folder) / f"{sample}.bam"
    source = ResumingReader(f"{ARCHIVE}/{SAMPLES[sample]}.tar.gz", connections=3, chunk=16 << 20)
    try:
        with tarfile.open(fileobj=source, mode="r|gz") as tar:
            member = next(m for m in tar if m.name.endswith((".bam", ".pod5")))
            if not member.name.endswith(".bam"):
                raise RuntimeError(f"{sample}: raw signal comes before any BAM")
            src = tar.extractfile(member)
            with open(path, "wb") as fh:
                while block := src.read(1 << 20):
                    fh.write(block)
        if path.stat().st_size != member.size:
            raise OSError(f"{path}: incomplete")
    finally:
        source.close()
    pysam.index(str(path))
    print(f"{sample}: {member.name}, {member.size} bytes, problems: {dict(source.problems)}", flush=True)


def read_known(path):
    """{(transcript, 0-based position): mark}"""
    lines = (line.split() for line in Path(path).read_text().splitlines())
    return {(chrom, int(start)): mark for chrom, start, _end, mark, *_ in lines}


def judge(bam_path, sequences):
    """Every method's decision for the same pairs. ModEcho and the usual test judge the whole file at once."""
    names, parts, adjusted, site_rate = [], [], [], {}
    with pysam.AlignmentFile(bam_path) as bam:
        for name in bam.references:
            reads = cli.choose_reads(bam, name, DEPTH)
            m = load_molecules(reads, sequences[name], cli.BASE, cli.CODE)
            calls = m.calls()
            seen = (calls >= 0).sum(0)
            for p, n, k in zip(m.positions.tolist(), seen, (calls == 1).sum(0), strict=True):
                if n >= MIN_READS:
                    site_rate[name, p] = float(k / n)
            pairs = link_pairs(calls, m.positions, cli.MAX_DISTANCE, MIN_READS)
            parts.append(pairs)
            adjusted.append(adjusted_test(calls, m.positions, m.identity, pairs))
            names += [name] * len(pairs)
    pairs = pool(parts)
    labels = label_pairs(pairs, ArtefactLevel.load(cli.CALIBRATION))
    made = {"modecho": label_direction(labels), "usual": usual_test(pairs), "adjusted": np.concatenate(adjusted)}
    return np.array(names), pairs, labels, made, site_rate


def kinds(names, pairs, known):
    """'real' if both sites are known pseudouridines, 'other mark' if a site carries another mark, else 'false'."""
    out = []
    for name, *sites in zip(names, pairs.pos_a.tolist(), pairs.pos_b.tolist(), strict=True):
        marks = [known.get((name, p), "") for p in sites]
        if any(mark and "Ψ" not in mark for mark in marks):
            out.append("other mark")
        else:
            out.append("real" if all(marks) else "false")
    return np.array(out)


def summary(mask, pairs, names, labels, made, rng):
    out = {"pairs": int(mask.sum())}
    if not mask.any():
        return out
    out["labels"] = dict(Counter(labels[mask].tolist()))
    out["answered"] = float((labels[mask] != CANNOT_TELL).mean())
    blocks = np.array([f"{n}:{p // BLOCK}" for n, p in zip(names[mask], pairs.pos_a[mask].tolist(), strict=True)])
    for method, decision in made.items():
        d = decision[mask]
        out[method] = {
            "link": float((d == LINK).mean()),
            "exclusion": float((d == EXCLUSION).mean()),
            "either": float((d != NONE).mean()),
            "either_ci95": block_interval(d != NONE, blocks, rng),
        }
    return out


def conclude(false_pairs):
    if false_pairs["pairs"] < MIN_PAIRS:
        return {"verdict": "NOT ENOUGH DATA"}
    alarms = false_pairs["modecho"]
    gates = {
        "N1 few false alarms": alarms["either"] <= FALSE_MAX and alarms["either_ci95"][1] <= UPPER_MAX,
        "N2 gives answers": false_pairs["answered"] >= ANSWERED_MIN,
    }
    return {"gates": gates, "verdict": "PASS" if all(gates.values()) else "FAIL"}


def score(folder, sequences, known):
    rng = np.random.default_rng(SEED)
    judged = {s: judge(str(Path(folder) / f"{s}.bam"), sequences) for s in SAMPLES}
    out, real = {}, {}
    for sample, (names, pairs, labels, made, _) in judged.items():
        kind, far = kinds(names, pairs, known), pairs.distance >= JUDGED_FROM
        false, bins = kind == "false", distance_bin(pairs.distance)
        out[sample] = {
            "false_pairs": summary(false & far, pairs, names, labels, made, rng),
            "false_pairs_close": summary(false & ~far, pairs, names, labels, made, rng),
            "false_pairs_by_distance": {
                f"{BIN_EDGES[b]}-{BIN_EDGES[b + 1] - 1}": summary(false & (bins == b), pairs, names, labels, made, rng)
                for b in range(len(BIN_EDGES) - 1)
            },
            "left_out_other_mark": int((kind == "other mark").sum()),
        }
        if sample.startswith("natural"):
            # was the call at every non-pseudouridine site also made in the copy, which carries no marks at all?
            copy_rate = judged[sample.replace("natural", "copy")][4]
            in_copy = np.array(
                [
                    all(copy_rate.get((n, p), 0) >= 0.10 for p in sites if (n, p) not in known)
                    for n, *sites in zip(names, pairs.pos_a.tolist(), pairs.pos_b.tolist(), strict=True)
                ],
                dtype=bool,
            )
            out[sample]["false_pairs_also_in_copy"] = summary(false & far & in_copy, pairs, names, labels, made, rng)
            out[sample]["false_pairs_natural_only"] = summary(false & far & ~in_copy, pairs, names, labels, made, rng)
            for k in np.flatnonzero(kind == "real"):
                pair = real.setdefault((str(names[k]), int(pairs.pos_a[k]) + 1, int(pairs.pos_b[k]) + 1), {})
                pair[sample] = {"label": labels[k], "odds_ratio": float(np.exp(pairs.log_or[k])), "n": int(pairs.n[k])}
    out["known_pairs"] = [
        {"transcript": t, "position_a": a, "position_b": b, **found} for (t, a, b), found in sorted(real.items())
    ]
    return out | conclude(out["natural_2"]["false_pairs"])


def main(argv):
    if argv[0] == "fetch":
        Path(argv[1]).mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor() as pool_:
            list(pool_.map(lambda s: fetch(s, argv[1]), SAMPLES))
        return
    _, folder, fasta, bed, output = argv
    with pysam.FastxFile(fasta) as records:
        sequences = {r.name: r.sequence for r in records}
    result = score(folder, sequences, read_known(bed))
    Path(output).write_text(json.dumps(result, indent=1, ensure_ascii=False))
    print(json.dumps({"verdict": result["verdict"], "gates": result.get("gates")}))
    for sample in SAMPLES:
        for part in ("false_pairs", "false_pairs_close"):
            print(sample, part, json.dumps(result[sample][part]))


if __name__ == "__main__":
    main(sys.argv[1:])
