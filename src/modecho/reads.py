"""Turn a modBAM into a molecules x sites matrix of modification probabilities, then into calls."""

import re
from dataclasses import dataclass

import numpy as np

UNKNOWN, UNMODIFIED, MODIFIED = -1, 0, 1


@dataclass
class Molecules:
    """prob: 0-255 as stored in the BAM, or UNKNOWN. identity: how well each molecule matches the reference."""

    prob: np.ndarray
    positions: np.ndarray
    identity: np.ndarray

    def take(self, rows) -> "Molecules":
        return Molecules(self.prob[rows], self.positions, self.identity[rows])

    def calls(self, confidence=0.7) -> np.ndarray:
        """1 / 0 / UNKNOWN. Calls the model is less sure of than `confidence` count as unknown, not as unmodified."""
        p = (self.prob + 0.5) / 256
        out = np.full(self.prob.shape, UNKNOWN, dtype=np.int8)
        known = self.prob >= 0
        out[known & (p >= confidence)] = MODIFIED
        out[known & (p <= 1 - confidence)] = UNMODIFIED
        return out


def stack(*parts: Molecules) -> Molecules:
    return Molecules(
        np.vstack([p.prob for p in parts]), parts[0].positions, np.concatenate([p.identity for p in parts])
    )


def skipped_means_unknown(mm_tag: str, base: str, code: str) -> bool:
    """True if bases missing from the MM tag have no call ('?' mode) rather than an implicit 'unmodified'."""
    for part in mm_tag.split(";"):
        m = re.match(r"([A-Z])[+-](\d+|[a-z]+)([?.]?)", part)
        if m and m[1] == base and (m[2] == code or (m[2].isalpha() and code in m[2])):
            return m[3] == "?"
    return True  # this modification was never called on the read: everything is unknown


def read_probabilities(read, ref_seq: str, base: str, code: str) -> dict[int, int]:
    """{reference position: 0-255} at positions where reference and read both have `base`.

    Mismatched or deleted bases are left out: the model never looked at them, so they are unknown, not unmodified.
    """
    if not read.has_tag("MM"):
        return {}
    probs = {}
    for (b, _strand, c), calls in read.modified_bases.items():
        if b == base and str(c) == code:
            probs = {q: ml for q, ml in calls if ml >= 0}
    unknown = skipped_means_unknown(read.get_tag("MM"), base, code)
    out = {}
    seq = read.query_sequence
    for q, r in read.get_aligned_pairs(matches_only=True):
        if ref_seq[r] != base or seq[q] != base:
            continue
        if q in probs:
            out[r] = probs[q]
        elif not unknown:
            out[r] = 0
    return out


def alignment_identity(read) -> float:
    """Matching bases as a share of all alignment columns, gaps included."""
    if not read.has_tag("NM"):
        return float("nan")
    match, insertion, deletion, _skip, _soft, _hard, _pad, equal, mismatch, *_ = read.get_cigar_stats()[0]
    return 1 - read.get_tag("NM") / (match + insertion + deletion + equal + mismatch)


def load_molecules(reads, ref_seq: str, base: str, code: str) -> Molecules:
    """Forward primary alignments only: direct RNA is read from one strand."""
    ref_seq = ref_seq.upper().replace("U", "T")
    positions = np.array([i for i, b in enumerate(ref_seq) if b == base])
    column = {p: j for j, p in enumerate(positions)}
    rows, identity = [], []
    for read in reads:
        if read.is_unmapped or read.is_reverse or read.is_secondary or read.is_supplementary:
            continue
        found = read_probabilities(read, ref_seq, base, code)
        if not found:
            continue
        row = np.full(len(positions), UNKNOWN, dtype=np.int16)
        for p, v in found.items():
            row[column[p]] = v
        rows.append(row)
        identity.append(alignment_identity(read))
    prob = np.array(rows, dtype=np.int16) if rows else np.empty((0, len(positions)), dtype=np.int16)
    return Molecules(prob, positions, np.array(identity, dtype=float))
