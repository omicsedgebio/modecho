"""Compare each pair with what independent modifications look like at the same distance.

Calibration RNA carries modifications placed at random, so its pairs are truly independent. Any association seen there
is technical: a mark can trigger a false call next door (false link), hide a real mark next door (false exclusion), or
good and bad reads can call differently. For each distance bin we keep the average technical association (mu) and how
much it varies between sequence contexts (tau).
"""

import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from .links import EXCLUSION, LINK, NONE, Pairs, bh_adjust, two_sided_p, usual_test

BIN_EDGES = (1, 2, 3, 4, 5, 7, 11, 21, 51)  # 1, 2, 3, 4, 5-6, 7-10, 11-20, 21-50 nt
REAL_LINK, REAL_EXCLUSION = "link beyond artefact", "exclusion beyond artefact"
ARTEFACT, NO_ASSOCIATION, CANNOT_TELL = "artefact explains it", "no association", "cannot tell"


@dataclass
class ArtefactLevel:
    mu: list
    tau: list
    n_pairs: list

    def save(self, path):
        with open(path, "w") as fh:
            json.dump({"bin_edges": BIN_EDGES, **asdict(self)}, fh, indent=1)

    @classmethod
    def load(cls, path) -> "ArtefactLevel":
        saved = json.loads(Path(path).read_text())
        if tuple(saved["bin_edges"]) != BIN_EDGES:
            raise ValueError(f"{path} was made with other distance groups")
        return cls(saved["mu"], saved["tau"], saved["n_pairs"])


def distance_bin(distance):
    return np.digitize(distance, BIN_EDGES) - 1


def fit_artefact(pairs: Pairs, min_pairs=20) -> ArtefactLevel:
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
    return ArtefactLevel(mu, tau, count)


def label_pairs(pairs: Pairs, level: ArtefactLevel, alpha=0.05, detectable=2.0):
    """One label per pair, testing both directions.

    'cannot tell' means this distance has no calibration, or the pair is too noisy: an association of `detectable`
    (log odds ratio) beyond the artefact level would have under 80% power in a single two-sided 5% test. Power after
    multiple-testing correction is lower, so this is a minimum standard, not a guarantee.
    """
    bins = distance_bin(pairs.distance)
    mu, tau = np.array(level.mu)[bins], np.array(level.tau)[bins]
    calibrated = ~np.isnan(mu)
    sd = np.sqrt(pairs.se**2 + np.where(calibrated, tau, 0) ** 2)
    excess = np.where(calibrated, pairs.log_or - np.where(calibrated, mu, 0), 0)
    beyond = np.zeros(len(pairs), dtype=bool)
    beyond[calibrated] = bh_adjust(two_sided_p((excess / sd)[calibrated])) < alpha
    informative = calibrated & (detectable / sd >= 1.960 + 0.842)
    labels = np.where(usual_test(pairs, alpha) != NONE, ARTEFACT, NO_ASSOCIATION).astype(object)
    labels[~informative] = CANNOT_TELL
    # The label follows the pair's own direction. A pair can sit beyond the artefact level yet show no association
    # itself (a real effect cancelled by the artefact); that is not evidence we can name, so it stays 'cannot tell'.
    labels[beyond] = CANNOT_TELL
    labels[beyond & (excess > 0) & (pairs.log_or > 0)] = REAL_LINK
    labels[beyond & (excess < 0) & (pairs.log_or < 0)] = REAL_EXCLUSION
    return labels


def label_direction(labels):
    return np.select([labels == REAL_LINK, labels == REAL_EXCLUSION], [LINK, EXCLUSION], NONE)
