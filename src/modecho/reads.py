"""Turn a modBAM into a reads x positions matrix of modification calls."""

import re

import numpy as np

UNKNOWN, UNMODIFIED, MODIFIED = -1, 0, 1


def skipped_means_unknown(mm_tag: str, base: str, code: str) -> bool:
    """True if bases missing from the MM tag have no call ('?' mode) rather than an implicit 'unmodified'."""
    for part in mm_tag.split(";"):
        m = re.match(r"([A-Z])[+-](\d+|[a-z]+)([?.]?)", part)
        if m and m[1] == base and (m[2] == code or (m[2].isalpha() and code in m[2])):
            return m[3] == "?"
    return True  # this modification was never called on the read: everything is unknown


def read_calls(read, ref_seq: str, base: str, code: str, threshold: float = 0.5) -> dict[int, int]:
    """{reference position: 0/1} at positions where reference and read both have `base`.

    Mismatched or deleted bases are left out: the model never looked at them, so they are unknown, not unmodified.
    """
    if not read.has_tag("MM"):
        return {}
    probs = {}
    for (b, _strand, c), calls in read.modified_bases.items():
        if b == base and str(c) == code:
            probs = {q: (ml + 0.5) / 256 for q, ml in calls}
    unknown = skipped_means_unknown(read.get_tag("MM"), base, code)
    out = {}
    seq = read.query_sequence
    for q, r in read.get_aligned_pairs(matches_only=True):
        if ref_seq[r] != base or seq[q] != base:
            continue
        if q in probs:
            out[r] = MODIFIED if probs[q] >= threshold else UNMODIFIED
        elif not unknown:
            out[r] = UNMODIFIED
    return out


def call_matrix(reads, ref_seq: str, base: str, code: str, threshold: float = 0.5):
    """(matrix int8 [reads x positions], positions). Forward primary alignments only: direct RNA has one strand."""
    ref_seq = ref_seq.upper().replace("U", "T")
    positions = np.array([i for i, b in enumerate(ref_seq) if b == base])
    column = {p: j for j, p in enumerate(positions)}
    rows = []
    for read in reads:
        if read.is_unmapped or read.is_reverse or read.is_secondary or read.is_supplementary:
            continue
        calls = read_calls(read, ref_seq, base, code, threshold)
        if not calls:
            continue
        row = np.full(len(positions), UNKNOWN, dtype=np.int8)
        for p, v in calls.items():
            row[column[p]] = v
        rows.append(row)
    matrix = np.array(rows, dtype=np.int8) if rows else np.empty((0, len(positions)), dtype=np.int8)
    return matrix, positions
