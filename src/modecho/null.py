"""Compare each link with what unlinked modifications look like at the same distance.

Calibration RNA carries modifications placed at random, so its pairs are truly unlinked. Any association seen there is
technical: signal echo between neighbours, or good and bad reads calling differently. For each distance bin we keep the
average technical association (mu) and how much it varies between sequence contexts (tau).
"""

import json
import math
from dataclasses import asdict, dataclass

import numpy as np

from .links import Pairs

BIN_EDGES = (1, 2, 3, 4, 5, 7, 11, 21, 51)  # 1, 2, 3, 4, 5-6, 7-10, 11-20, 21-50 nt
SUPPORTED, ECHO, NO_LINK, CANNOT_TELL = "supported", "echo explains it", "no link", "cannot tell"


@dataclass
class EchoNull:
    mu: list
    tau: list
    n_pairs: list

    def save(self, path):
        with open(path, "w") as fh:
            json.dump({"bin_edges": BIN_EDGES, **asdict(self)}, fh, indent=1)


def distance_bin(distance):
    return np.digitize(distance, BIN_EDGES) - 1


def fit_null(pairs: Pairs, min_pairs=20) -> EchoNull:
    """Random-effects mean and spread per distance bin (DerSimonian-Laird). Bins with too few pairs stay NaN."""
    bins = distance_bin(pairs.distance)
    mu, tau, count = [], [], []
    for b in range(len(BIN_EDGES) - 1):
        y, v = pairs.log_or[bins == b], pairs.se[bins == b] ** 2
        count.append(len(y))
        if len(y) < min_pairs:
            mu.append(float("nan"))
            tau.append(float("nan"))
            continue
        w = 1 / v
        fixed = (w * y).sum() / w.sum()
        q = (w * (y - fixed) ** 2).sum()
        tau2 = max(0.0, (q - (len(y) - 1)) / (w.sum() - (w**2).sum() / w.sum()))
        w = 1 / (v + tau2)
        mu.append(float((w * y).sum() / w.sum()))
        tau.append(math.sqrt(tau2))
    return EchoNull(mu, tau, count)


def upper_tail(z):
    return np.array([0.5 * math.erfc(x / math.sqrt(2)) for x in np.asarray(z, dtype=float)])


def bh_adjust(p):
    p = np.asarray(p, dtype=float)
    if not len(p):
        return p
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty(len(p))
    out[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1)
    return out


def naive_linked(pairs: Pairs, alpha=0.05):
    """The usual test: is the association above zero?"""
    return bh_adjust(upper_tail(pairs.log_or / pairs.se)) < alpha


def label_pairs(pairs: Pairs, null: EchoNull, alpha=0.05, detectable=2.0):
    """One label per pair.

    'cannot tell' means this distance has no calibration, or the pair is too noisy: a clear link (log odds ratio
    `detectable` above the technical level) would have under 80% power in a single one-sided 5% test. Power after
    multiple-testing correction is lower, so this is a minimum standard, not a guarantee.
    """
    bins = distance_bin(pairs.distance)
    mu, tau = np.array(null.mu)[bins], np.array(null.tau)[bins]
    calibrated = ~np.isnan(mu)
    sd = np.sqrt(pairs.se**2 + np.where(calibrated, tau, 0) ** 2)
    p = np.ones(len(pairs))
    p[calibrated] = upper_tail(((pairs.log_or - mu) / sd)[calibrated])
    supported = np.zeros(len(pairs), dtype=bool)
    supported[calibrated] = bh_adjust(p[calibrated]) < alpha
    informative = calibrated & (detectable / sd >= 1.645 + 0.842)
    labels = np.where(naive_linked(pairs, alpha), ECHO, NO_LINK).astype(object)
    labels[~informative] = CANNOT_TELL
    labels[supported] = SUPPORTED
    return labels
