"""The locked m6A test (docs/PROTOCOL_3_m6a.md): the pseudouridine test again, on m6A.

    python -m experiment.m6a MATRIX_DIR REF.fa OUT.json

Methods, settings, cut-offs and scoring come unchanged from experiment.analyze. New here: which samples are used, how
the linked sets are mixed, and a separate look at DRACH sites, where natural messenger RNA carries its m6A.
"""

import json
import re
import sys
from pathlib import Path

import numpy as np

from experiment.analyze import MIN_PAIRS, PROBLEM_MIN, RANDOM_LEVELS, SEED, conclude, false_share, load, rates, sample
from experiment.extract import read_fasta
from experiment.m6a_trial import M6A_LEVELS
from experiment.samples import TEST, TRAIN, UNMODIFIED
from modecho.links import link_pairs, pool
from modecho.null import fit_artefact
from modecho.reads import Molecules, stack

MAIN = {"depth": 2000, "confidence": 0.7}
SENSITIVITY = (
    {"depth": 1000, "confidence": 0.7},
    {"depth": 500, "confidence": 0.7},
    {"depth": 2000, "confidence": 0.5},
)
DRACH = re.compile("(?=[AGT][AG]AC[ACT])")
PLAN = Path(__file__).parents[1] / "docs" / "PROTOCOL_3_m6a.md"


def missing_files(folder):
    barcodes = [*UNMODIFIED, *(b for reps in M6A_LEVELS.values() for b in reps)]
    names = [f"m6A.bc{b}.{c}.npz" for b in barcodes for c in TRAIN + TEST]
    return [name for name in names if not (Path(folder) / name).is_file()]


def independent_sets(folder, contigs, depth, rng):
    for contig in contigs:
        for level in RANDOM_LEVELS:
            for barcode in M6A_LEVELS[level]:
                yield contig, sample(rng, load(folder, "m6A", barcode, contig), depth)


def linked_sets(folder, contigs, depth, rng, low, high):
    """Half the molecules from a low level, half from a high one. Unmodified RNA is scarce, so its three samples are
    pooled and the same pool is used with each fully modified sample. Both halves always have the same size."""
    for contig in contigs:
        if low == 0:
            lows = [stack(*(load(folder, "m6A", b, contig) for b in UNMODIFIED))] * len(M6A_LEVELS[high])
        else:
            lows = [load(folder, "m6A", b, contig) for b in M6A_LEVELS[low]]
        for a, barcode in zip(lows, M6A_LEVELS[high], strict=True):
            b = load(folder, "m6A", barcode, contig)
            half = min(depth // 2, len(a.prob), len(b.prob))
            yield contig, stack(sample(rng, a, half), sample(rng, b, half))


def drach_only(sets, sequences):
    for contig, m in sets:
        sites = {hit.start() + 2 for hit in DRACH.finditer(sequences[contig])}
        keep = np.isin(m.positions, sorted(sites))
        yield contig, Molecules(m.prob[:, keep], m.positions[keep], m.identity)


def problem(group):
    """Does the usual test give a false answer for at least 10% of these pairs?"""
    if group["pairs"] < MIN_PAIRS:
        return "NOT ENOUGH DATA"
    return "YES" if false_share(group, "usual") >= PROBLEM_MIN else "NO"


def evaluate(folder, sequences, depth, confidence):
    rng = np.random.default_rng(SEED)
    training = [link_pairs(m.calls(confidence), m.positions) for _, m in independent_sets(folder, TRAIN, depth, rng)]
    level = fit_artefact(pool(training))
    independent = list(independent_sets(folder, TEST, depth, rng))
    out = {
        "settings": {"depth": depth, "confidence": confidence},
        "artefact": {"mu": level.mu, "tau": level.tau, "n_pairs": level.n_pairs},
        "independent": rates(independent, confidence, level, rng),
        "linked_strong": rates(linked_sets(folder, TEST, depth, rng, 0, 100), confidence, level, rng),
        "linked_moderate": rates(linked_sets(folder, TEST, depth, rng, 25, 75), confidence, level, rng),
        "independent_drach": rates(drach_only(independent, sequences), confidence, level, rng),
    }
    out |= conclude(out)
    out["problem_far"] = problem(out["independent"]["far"])
    out["problem_far_drach"] = problem(out["independent_drach"]["far"])
    return out


def decide(main):
    """The plan's decision table."""
    if main["verdict"] == "NOT ENOUGH DATA":
        return "no answer: not enough data"
    gates = main["gates"]
    if not gates["G1 problem exists"]:
        return "the usual test is good enough for m6A here: publish that, do not add m6A"
    if not all(gates.values()):
        return "there is a problem but ModEcho does not solve it: publish the measurement, do not add m6A"
    if main["problem_far"] == "YES":
        return "add m6A to the tool, for close pairs and for pairs 11-50 nt apart"
    return "add m6A to the tool, for close pairs only: beyond 10 nt the usual test is good enough"


def main(argv):
    if "Status: **locked**" not in PLAN.read_text():
        raise SystemExit("The m6A test plan is not locked yet, so nothing was analysed.")
    folder, fasta, output = argv
    if missing := missing_files(folder):
        raise SystemExit(f"{len(missing)} files missing, no analysis: {missing}")
    sequences = read_fasta(fasta)
    results = [evaluate(folder, sequences, **s) for s in (MAIN, *SENSITIVITY)]
    decision = decide(results[0])
    Path(output).write_text(json.dumps({"decision": decision, "m6A": results}, indent=1))
    for r in results:
        print(r["settings"], "false exclusion", r["false_exclusion"], "| method", r["verdict"], r.get("gates"))
        for truth in ("independent", "independent_drach", "linked_strong", "linked_moderate"):
            for where in ("near", "far"):
                group = r[truth][where]
                shares = "  ".join(
                    f"{m} {100 * group[m]['link']:.1f}/{100 * group[m]['exclusion']:.1f}" for m in group if m != "pairs"
                )
                print(f"   {truth} {where}: {group['pairs']} pairs, % link/exclusion: {shares}")
    print("DECISION:", decision)


if __name__ == "__main__":
    main(sys.argv[1:])
