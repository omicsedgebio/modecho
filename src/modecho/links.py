"""Measure how strongly two sites are associated on the same molecules, in either direction."""

import math
from dataclasses import dataclass, fields

import numpy as np

LINK, NONE, EXCLUSION = 1, 0, -1


@dataclass
class Pairs:
    """One entry per site pair. log_or > 0: found together more than chance. log_or < 0: found together less."""

    pos_a: np.ndarray
    pos_b: np.ndarray
    n: np.ndarray
    both: np.ndarray
    only_a: np.ndarray
    only_b: np.ndarray
    log_or: np.ndarray
    se: np.ndarray

    @property
    def distance(self) -> np.ndarray:
        return self.pos_b - self.pos_a

    def __len__(self) -> int:
        return len(self.n)


def pool(sets) -> Pairs:
    sets = list(sets)
    return Pairs(*(np.concatenate([getattr(s, f.name) for s in sets]) for f in fields(Pairs)))


def pair_tables(calls, i, j):
    """(both, only a, only b, neither) for site columns i and j, counting molecules with a call at both."""
    mod, seen = (calls == 1).astype(np.float64), (calls >= 0).astype(np.float64)
    n = (seen.T @ seen)[i, j]
    both = (mod.T @ mod)[i, j]
    mod_seen = mod.T @ seen
    a, b = mod_seen[i, j], mod_seen[j, i]
    return both, a - both, b - both, n - a - b + both


def link_pairs(calls, positions, max_distance=50, min_reads=100, min_rate=0.10) -> Pairs:
    """All pairs up to max_distance apart with >= min_reads molecules called at both sites.

    Both sites must be modified in min_rate to 1 - min_rate of those molecules: a site that never varies carries no
    information about association.
    """
    i, j = np.triu_indices(len(positions), k=1)
    near = positions[j] - positions[i] <= max_distance
    i, j = i[near], j[near]
    both, only_a, only_b, neither = pair_tables(calls, i, j)
    n = both + only_a + only_b + neither
    with np.errstate(divide="ignore", invalid="ignore"):
        rate_a, rate_b = (both + only_a) / n, (both + only_b) / n
        ok = (n >= min_reads) & (np.minimum(rate_a, rate_b) >= min_rate) & (np.maximum(rate_a, rate_b) <= 1 - min_rate)
    i, j, n, both, only_a, only_b, neither = (x[ok] for x in (i, j, n, both, only_a, only_b, neither))
    # +0.5 in each cell (Haldane-Anscombe) keeps the odds ratio finite when a cell is empty
    cells = [c + 0.5 for c in (both, only_a, only_b, neither)]
    log_or = np.log(cells[0] * cells[3] / (cells[1] * cells[2]))
    se = np.sqrt(sum(1 / c for c in cells))
    return Pairs(positions[i], positions[j], n, both, only_a, only_b, log_or, se)


def two_sided_p(z):
    return np.array([math.erfc(abs(x) / math.sqrt(2)) for x in np.asarray(z, dtype=float)])


def bh_adjust(p):
    p = np.asarray(p, dtype=float)
    if not len(p):
        return p
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty(len(p))
    out[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1)
    return out


def usual_test(pairs: Pairs, alpha=0.05):
    """LINK, EXCLUSION or NONE from asking only: does the association differ from zero?"""
    significant = bh_adjust(two_sided_p(pairs.log_or / pairs.se)) < alpha
    return np.where(significant, np.sign(pairs.log_or), NONE).astype(int)
