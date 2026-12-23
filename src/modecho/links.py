"""Measure how strongly two sites are linked on the same molecules."""

from dataclasses import dataclass

import numpy as np


@dataclass
class Pairs:
    """One entry per site pair. log_or is the log odds ratio; se its standard error."""

    pos_a: np.ndarray
    pos_b: np.ndarray
    n: np.ndarray
    log_or: np.ndarray
    se: np.ndarray

    @property
    def distance(self) -> np.ndarray:
        return self.pos_b - self.pos_a

    def __len__(self) -> int:
        return len(self.n)

    def subset(self, mask) -> "Pairs":
        return Pairs(self.pos_a[mask], self.pos_b[mask], self.n[mask], self.log_or[mask], self.se[mask])


def link_pairs(matrix, positions, max_distance=50, min_reads=100, min_rate=0.10) -> Pairs:
    """All site pairs up to max_distance apart, each covered by >= min_reads molecules with a call at both sites.

    Both sites must be called in between min_rate and 1 - min_rate of those molecules: a site that never varies
    carries no information about linkage.
    """
    mod = (matrix == 1).astype(np.float64)
    seen = (matrix >= 0).astype(np.float64)
    both = seen.T @ seen
    n11 = mod.T @ mod
    n1x = mod.T @ seen
    i, j = np.triu_indices(len(positions), k=1)
    near = positions[j] - positions[i] <= max_distance
    i, j = i[near], j[near]
    n, a = both[i, j], n11[i, j]
    row, col = n1x[i, j], n1x[j, i]
    with np.errstate(divide="ignore", invalid="ignore"):
        rate_a, rate_b = row / n, col / n
        ok = (n >= min_reads) & (np.minimum(rate_a, rate_b) >= min_rate) & (np.maximum(rate_a, rate_b) <= 1 - min_rate)
    i, j, n, a, row, col = (x[ok] for x in (i, j, n, a, row, col))
    # +0.5 in each cell (Haldane-Anscombe) keeps the odds ratio finite when a cell is empty
    c11, c10, c01, c00 = a + 0.5, row - a + 0.5, col - a + 0.5, n - row - col + a + 0.5
    log_or = np.log(c11 * c00 / (c10 * c01))
    se = np.sqrt(1 / c11 + 1 / c10 + 1 / c01 + 1 / c00)
    return Pairs(positions[i], positions[j], n, log_or, se)
