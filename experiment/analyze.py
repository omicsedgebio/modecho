"""Score the usual test, the 5-nt rule and ModEcho on held-out constructs (docs/PROTOCOL.md).

    python -m experiment.analyze MATRIX_DIR OUT.json
"""

import json
import sys
from pathlib import Path

import numpy as np

from experiment.samples import LEVELS, TEST, TRAIN, UNMODIFIED
from modecho.links import Pairs, link_pairs
from modecho.null import SUPPORTED, fit_null, label_pairs, naive_linked

DEPTH, SENSITIVITY = 500, (200, 2000)
RANDOM_LEVELS = (12.5, 25, 50, 75)
NEAR = 4
MIN_PAIRS = 100
FALSE_MAX, PROBLEM_MIN, RECALL_MIN = 0.05, 0.20, 0.80


def load(folder, mod, barcode, contig):
    with np.load(Path(folder) / f"{mod}.bc{barcode}.{contig}.npz") as f:
        return f["calls"], f["positions"]


def sample(rng, calls, n):
    return calls[rng.permutation(len(calls))[:n]]


def random_sets(folder, mod, contigs, depth, rng):
    """Pairs that are not linked: marks were placed at random during synthesis."""
    for contig in contigs:
        for level in RANDOM_LEVELS:
            for bc in LEVELS[mod][level]:
                calls, pos = load(folder, mod, bc, contig)
                yield link_pairs(sample(rng, calls, depth), pos)


def mixed_sets(folder, mod, contigs, depth, rng, low, high):
    """Pairs that are linked: half the molecules come from a low-level sample, half from a high-level one."""
    for contig in contigs:
        lows = UNMODIFIED if low == 0 else LEVELS[mod][low]
        for a, b in zip(lows, LEVELS[mod][high], strict=True):
            (x, pos), (y, _) = load(folder, mod, a, contig), load(folder, mod, b, contig)
            yield link_pairs(np.vstack([sample(rng, x, depth // 2), sample(rng, y, depth // 2)]), pos)


def pool(sets) -> Pairs:
    sets = list(sets)
    return Pairs(*(np.concatenate([getattr(s, f) for s in sets]) for f in ("pos_a", "pos_b", "n", "log_or", "se")))


def rates(sets, null):
    """Share of pairs each method calls linked, for near (<= 4 nt) and far (5-50 nt) pairs."""
    hits = {k: {"usual": 0, "cutoff5": 0, "modecho": 0, "pairs": 0} for k in ("near", "far")}
    for p in sets:
        if not len(p):
            continue
        usual, ours, near = naive_linked(p), label_pairs(p, null) == SUPPORTED, p.distance <= NEAR
        for name, mask in (("near", near), ("far", ~near)):
            hits[name]["pairs"] += int(mask.sum())
            hits[name]["usual"] += int(usual[mask].sum())
            hits[name]["cutoff5"] += int((usual & ~near)[mask].sum())
            hits[name]["modecho"] += int(ours[mask].sum())
    out = {}
    for k, h in hits.items():
        n = h.pop("pairs")
        out[k] = {"pairs": n, **{method: count / n if n else None for method, count in h.items()}}
    return out


def verdict(r):
    unlinked, strong = r["unlinked"], r["linked_strong"]
    if min(unlinked["near"]["pairs"], unlinked["far"]["pairs"], strong["near"]["pairs"]) < MIN_PAIRS:
        return {"verdict": "NOT ENOUGH DATA"}
    gates = {
        "G1 problem exists": unlinked["near"]["usual"] >= PROBLEM_MIN,
        "G2 few false links": max(unlinked[k]["modecho"] for k in ("near", "far")) <= FALSE_MAX,
        "G3 keeps real neighbours": strong["near"]["modecho"] >= RECALL_MIN,
    }
    return {"gates": gates, "verdict": "PASS" if all(gates.values()) else "FAIL"}


def evaluate(folder, mod, depth, seed=20261223):
    rng = np.random.default_rng(seed)
    null = fit_null(pool(random_sets(folder, mod, TRAIN, depth, rng)))
    out = {
        "null": {"mu": null.mu, "tau": null.tau, "n_pairs": null.n_pairs},
        "unlinked": rates(random_sets(folder, mod, TEST, depth, rng), null),
        "linked_strong": rates(mixed_sets(folder, mod, TEST, depth, rng, 0, 100), null),
        "linked_moderate": rates(mixed_sets(folder, mod, TEST, depth, rng, 25, 75), null),
    }
    return out | verdict(out)


def main(argv):
    results = {m: {str(d): evaluate(argv[0], m, d) for d in (DEPTH, *SENSITIVITY)} for m in LEVELS}
    Path(argv[1]).write_text(json.dumps(results, indent=1))
    for mod, r in results.items():
        main_run = r[str(DEPTH)]
        print(mod, main_run["verdict"])
        for k in ("unlinked", "linked_strong", "linked_moderate"):
            print("  ", k, json.dumps(main_run[k]))


if __name__ == "__main__":
    main(sys.argv[1:])
