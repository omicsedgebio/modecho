from array import array

import numpy as np
import pysam
import pytest

from modecho.links import EXCLUSION, LINK, Pairs, bh_adjust, link_pairs, pool, usual_test
from modecho.null import (
    ARTEFACT,
    CANNOT_TELL,
    REAL_EXCLUSION,
    REAL_LINK,
    ArtefactLevel,
    fit_artefact,
    label_pairs,
)
from modecho.reads import Molecules, load_molecules
from tests.simulate import molecules


def pairs_from(m: Molecules) -> Pairs:
    return link_pairs(m.calls(), m.positions)


def calibrate(rng, **artefact):
    return fit_artefact(pool(pairs_from(molecules(rng, n=2000, **artefact)) for _ in range(4)))


def test_odds_ratio_matches_hand_count():
    m = np.array([[1, 1]] * 40 + [[1, 0]] * 10 + [[0, 1]] * 20 + [[0, 0]] * 30 + [[1, -1]] * 50, dtype=np.int8)
    p = link_pairs(m, np.array([5, 8]))
    assert (p.n[0], p.both[0], p.only_a[0], p.only_b[0], p.distance[0]) == (100, 40, 10, 20, 3)
    assert p.log_or[0] == pytest.approx(np.log(40.5 * 30.5 / (10.5 * 20.5)))


def test_sites_that_never_vary_are_left_out():
    m = np.ones((200, 2), dtype=np.int8)
    m[:100, 0] = 0
    assert len(link_pairs(m, np.array([1, 2]))) == 0


def test_independent_sites_without_artefact_give_few_calls():
    assert (usual_test(pairs_from(molecules(np.random.default_rng(1)))) != 0).mean() < 0.02


@pytest.mark.parametrize(
    ("artefact", "fooled_into"), [({"echo": 0.3}, LINK), ({"hide": 0.7}, EXCLUSION)], ids=["echo", "hide"]
)
def test_artefacts_fool_the_usual_test_in_both_directions_but_not_modecho(artefact, fooled_into):
    rng = np.random.default_rng(2)
    level = calibrate(rng, **artefact)
    p = pairs_from(molecules(rng, n=2000, **artefact))
    next_door = p.distance == 2
    assert (usual_test(p)[next_door] == fooled_into).mean() > 0.8
    labels = label_pairs(p, level)[next_door]
    assert np.isin(labels, [REAL_LINK, REAL_EXCLUSION]).mean() <= 0.05
    assert (labels == ARTEFACT).mean() > 0.6


@pytest.mark.parametrize(("truth", "expected"), [("linked", REAL_LINK), ("exclusive", REAL_EXCLUSION)])
def test_real_effects_next_door_survive_calibration(truth, expected):
    rng = np.random.default_rng(3)
    level = calibrate(rng, hide=0.3)
    p = pairs_from(molecules(rng, n=2000, hide=0.3, truth=truth))
    assert (label_pairs(p, level)[p.distance == 2] == expected).mean() > 0.8


def test_uncalibrated_distance_and_thin_data_are_cannot_tell():
    p = pairs_from(molecules(np.random.default_rng(4), truth="linked"))
    empty = ArtefactLevel([float("nan")] * 8, [float("nan")] * 8, [0] * 8)
    assert set(label_pairs(p, empty)) == {CANNOT_TELL}
    thin = pairs_from(molecules(np.random.default_rng(5), n=110, rate=0.14))
    labels = label_pairs(thin, ArtefactLevel([0.0] * 8, [0.0] * 8, [99] * 8))
    too_noisy = 2.0 / thin.se < 1.960 + 0.842
    assert too_noisy.any() and not too_noisy.all()
    assert set(labels[too_noisy]) <= {CANNOT_TELL, REAL_LINK, REAL_EXCLUSION}
    assert CANNOT_TELL not in set(labels[~too_noisy])


def test_label_never_contradicts_the_pairs_own_direction():
    one = np.array([1.0])
    pair = Pairs(one * 0, one, one * 5000, one, one, one, log_or=np.array([0.02]), se=np.array([0.05]))
    level = ArtefactLevel([2.0] + [0.0] * 7, [0.05] * 8, [99] * 8)  # artefact alone would give +2
    assert label_pairs(pair, level)[0] == CANNOT_TELL


def test_bh_matches_known_values():
    assert bh_adjust([0.01, 0.04, 0.03, 0.5]) == pytest.approx([0.04, 0.16 / 3, 0.16 / 3, 0.5])


def make_read(seq, mm, ml, cigar=None, flag=0, nm=0):
    r = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "x", "LN": 100}]}))
    r.query_name, r.flag, r.reference_id, r.reference_start = "r", flag, 0, 0
    r.query_sequence = seq
    r.cigarstring = cigar or f"{len(seq)}M"
    r.set_tag("MM", mm)
    r.set_tag("ML", array("B", ml))
    r.set_tag("NM", nm)
    return r


def test_mismatches_and_skipped_bases_are_unknown_not_unmodified():
    implicit = make_read("ACAGA", "A+a.,0,1;", [250, 10])  # calls at 0 and 4; the A at 2 is skipped
    explicit = make_read("ACAGA", "A+a?,0,1;", [250, 10])
    mismatch = make_read("ACTGA", "A+a.,0,0;", [250, 250], nm=1)  # read has T where the reference has A
    m = load_molecules([implicit, explicit, mismatch], "ACAGA", "A", "a")
    assert m.positions.tolist() == [0, 2, 4]
    assert m.prob.tolist() == [[250, 0, 10], [250, -1, 10], [250, -1, 250]]
    assert m.calls().tolist() == [[1, 0, 0], [1, -1, 0], [1, -1, 1]]
    assert m.identity.tolist() == pytest.approx([1, 1, 0.8])


def test_unsure_calls_are_unknown():
    m = Molecules(np.array([[128, 200, 40, -1]], dtype=np.int16), np.arange(4), np.ones(1))
    assert m.calls(0.7).tolist() == [[-1, 1, 0, -1]]


def test_reverse_reads_and_missing_models_are_ignored():
    reverse = make_read("ACAGA", "A+a.,0;", [250], flag=16)
    other = make_read("ACAGA", "A+17596.,0;", [250])
    assert load_molecules([reverse, other], "ACAGA", "A", "a").prob.shape == (0, 3)
