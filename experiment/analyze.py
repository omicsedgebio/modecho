"""Score each method on held-out RNA with known answers (docs/PROTOCOL.md).

    python -m experiment.analyze MATRIX_DIR OUT.json
"""

import json
import sys
from pathlib import Path

import numpy as np

from experiment.baselines import PORE_WINDOW, adjusted_test, outside_pore_window, share_rule
from experiment.samples import LEVELS, TEST, TRAIN, UNMODIFIED, wanted_barcodes
from modecho.links import EXCLUSION, LINK, link_pairs, pool, usual_test
from modecho.null import BIN_EDGES, distance_bin, fit_artefact, label_direction, label_pairs
from modecho.reads import Molecules, stack

SEED = 20261223
MAIN = {"depth": 2000, "confidence": 0.7}
SENSITIVITY = ({"depth": 500, "confidence": 0.7}, {"depth": 200, "confidence": 0.7}, {"depth": 2000, "confidence": 0.5})
RANDOM_LEVELS = (12.5, 25, 50, 75)
NEAR = PORE_WINDOW
MIN_PAIRS = 100
FALSE_MAX, PROBLEM_MIN, RECALL_MIN = 0.05, 0.10, 0.80
COMMON, RARE, SMALL_OR = 0.10, 0.05, 0.77
BLOCK, RESAMPLES = 100, 2000


def load(folder, mod, barcode, contig) -> Molecules:
    with np.load(Path(folder) / f"{mod}.bc{barcode}.{contig}.npz") as f:
        return Molecules(f["prob"], f["positions"], f["identity"])


def missing_files(folder):
    """Files the protocol needs that are absent: a partial set must not give an answer."""
    names = [f"{mod}.bc{b}.{c}.npz" for mod in LEVELS for b in sorted(wanted_barcodes()) for c in TRAIN + TEST]
    return [name for name in names if not (Path(folder) / name).is_file()]


def sample(rng, molecules, n):
    return molecules.take(rng.permutation(len(molecules.prob))[:n])


def independent_sets(folder, mod, contigs, depth, rng):
    """Marks were placed at random during synthesis, so every association between two sites is false."""
    for contig in contigs:
        for level in RANDOM_LEVELS:
            for bc in LEVELS[mod][level]:
                yield contig, sample(rng, load(folder, mod, bc, contig), depth)


def linked_sets(folder, mod, contigs, depth, rng, low, high):
    """Half the molecules come from a low-level sample and half from a high-level one, so all sites go together."""
    for contig in contigs:
        lows = UNMODIFIED if low == 0 else LEVELS[mod][low]
        for a, b in zip(lows, LEVELS[mod][high], strict=True):
            halves = (sample(rng, load(folder, mod, bc, contig), depth // 2) for bc in (a, b))
            yield contig, stack(*halves)


def judge(molecules, confidence, level):
    """Every method's LINK / EXCLUSION / NONE decision for the same pairs."""
    calls = molecules.calls(confidence)
    pairs = link_pairs(calls, molecules.positions)
    adjusted = adjusted_test(calls, molecules.positions, molecules.identity, pairs)
    return pairs, {
        "usual": usual_test(pairs),
        "adjusted": adjusted,
        "adjusted_10nt": outside_pore_window(adjusted, pairs),
        "share_rule": share_rule(pairs),
        "modecho": label_direction(label_pairs(pairs, level)),
    }


def block_interval(flags, blocks, rng):
    """95% interval for a share, resampling 100-nt stretches of sequence: neighbouring pairs are not independent."""
    names, index = np.unique(blocks, return_inverse=True)
    hits, total = np.bincount(index, weights=flags), np.bincount(index)
    draw = rng.integers(0, len(names), (RESAMPLES, len(names)))
    low, high = np.percentile(hits[draw].sum(1) / total[draw].sum(1), [2.5, 97.5])
    return [float(low), float(high)]


def rates(sets, confidence, level, rng):
    """Share of pairs each method calls linked or exclusive, for near (<= 10 nt) and far (11-50 nt) pairs."""
    distance, blocks, decisions = [], [], {}
    for contig, molecules in sets:
        pairs, made = judge(molecules, confidence, level)
        distance.append(pairs.distance)
        blocks.extend(f"{contig}:{p // BLOCK}" for p in pairs.pos_a)
        for method, d in made.items():
            decisions.setdefault(method, []).append(d)
    distance, blocks = np.concatenate(distance), np.array(blocks)
    decisions = {m: np.concatenate(d) for m, d in decisions.items()}
    out = {}
    for name, mask in (("near", distance <= NEAR), ("far", distance > NEAR)):
        out[name] = {"pairs": int(mask.sum())}
        if not mask.any():
            continue
        for method, d in decisions.items():
            out[name][method] = {
                "link": float((d[mask] == LINK).mean()),
                "exclusion": float((d[mask] == EXCLUSION).mean()),
                "exclusion_ci95": block_interval(d[mask] == EXCLUSION, blocks[mask], rng),
            }
    # An artefact at 1-4 nt can be diluted in the 1-10 nt average, so the full distance curve is always reported.
    bins = distance_bin(distance)
    out["by_distance"] = [
        {
            "from_nt": BIN_EDGES[b],
            "to_nt": BIN_EDGES[b + 1] - 1,
            "pairs": int((bins == b).sum()),
            **{m: [float((d[bins == b] == way).mean()) for way in (LINK, EXCLUSION)] for m, d in decisions.items()},
        }
        for b in range(len(BIN_EDGES) - 1)
        if (bins == b).any()
    ]
    return out


def false_share(group, method):
    return group[method]["link"] + group[method]["exclusion"]


def conclude(r):
    independent, strong = r["independent"], r["linked_strong"]
    if min(independent["near"]["pairs"], independent["far"]["pairs"], strong["near"]["pairs"]) < MIN_PAIRS:
        return {"verdict": "NOT ENOUGH DATA", "false_exclusion": "NOT ENOUGH DATA"}
    near = independent["near"]["usual"]
    low, high = near["exclusion_ci95"]
    # Few detected exclusions can also mean too few molecules, so "rare" needs a small measured effect as well.
    near_effect = [m for m, start in zip(r["artefact"]["mu"], BIN_EDGES, strict=False) if start <= NEAR]
    small_effect = all(m > np.log(SMALL_OR) for m in near_effect)  # NaN (no calibration) counts as not shown
    if near["exclusion"] >= COMMON and low > RARE:
        answer = "COMMON"
    else:
        answer = "RARE" if high < RARE and small_effect else "UNCLEAR"
    gates = {
        "G1 problem exists": false_share(independent["near"], "usual") >= PROBLEM_MIN,
        "G2 few false calls": max(false_share(independent[k], "modecho") for k in ("near", "far")) <= FALSE_MAX,
        "G3 keeps real neighbours": strong["near"]["modecho"]["link"] >= RECALL_MIN,
    }
    return {"false_exclusion": answer, "gates": gates, "verdict": "PASS" if all(gates.values()) else "FAIL"}


def evaluate(folder, mod, depth, confidence):
    rng = np.random.default_rng(SEED)
    training = [
        link_pairs(m.calls(confidence), m.positions) for _, m in independent_sets(folder, mod, TRAIN, depth, rng)
    ]
    level = fit_artefact(pool(training))
    out = {
        "settings": {"depth": depth, "confidence": confidence},
        "artefact": {"mu": level.mu, "tau": level.tau, "n_pairs": level.n_pairs},
        "independent": rates(independent_sets(folder, mod, TEST, depth, rng), confidence, level, rng),
        "linked_strong": rates(linked_sets(folder, mod, TEST, depth, rng, 0, 100), confidence, level, rng),
        "linked_moderate": rates(linked_sets(folder, mod, TEST, depth, rng, 25, 75), confidence, level, rng),
    }
    return out | conclude(out)


def main(argv):
    if missing := missing_files(argv[0]):
        raise SystemExit(f"{len(missing)} files missing, no analysis: {missing}")
    results = {m: [evaluate(argv[0], m, **s) for s in (MAIN, *SENSITIVITY)] for m in LEVELS}
    Path(argv[1]).write_text(json.dumps(results, indent=1))
    for mod, (r, *_) in results.items():
        print(f"{mod}: false exclusion {r['false_exclusion']}; method {r['verdict']}; {r.get('gates')}")
        for truth in ("independent", "linked_strong", "linked_moderate"):
            for where in ("near", "far"):
                print("  ", truth, where, json.dumps(r[truth][where]))


if __name__ == "__main__":
    main(sys.argv[1:])
