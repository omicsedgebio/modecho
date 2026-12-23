"""Curlcake samples in ENA ERR15201772 (Diensthuber et al., NAR 2026, Supplementary Table: barcode -> sample)."""

URL = "https://ftp.sra.ebi.ac.uk/vol1/run/ERR152/ERR15201772/curlcake_mod_pool1.tar.gz"
CALLS = {"m6A": ("A", "a"), "pseU": ("T", "17802")}
LEVELS = {
    "m6A": {12.5: (19, 20, 21), 25: (22, 23, 24), 50: (25, 26, 27), 75: (28, 29, 30), 100: (31, 32, 33)},
    "pseU": {12.5: (34, 35, 36), 25: (37, 38, 39), 50: (40, 41, 42), 75: (43, 44, 45), 100: (46, 47, 48)},
}
UNMODIFIED = (1, 2, 3)
TRAIN = ("cc6m_2244_T7_ecorv", "cc6m_2459_T7_ecorv")
TEST = ("cc6m_2595_T7_ecorv", "cc6m_2709_T7_ecorv")


def wanted_barcodes():
    return set(UNMODIFIED) | {b for levels in LEVELS.values() for reps in levels.values() for b in reps}
