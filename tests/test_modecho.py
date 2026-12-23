import numpy as np
import pysam
import pytest

from modecho.links import link_pairs
from modecho.null import CANNOT_TELL, ECHO, SUPPORTED, EchoNull, bh_adjust, fit_null, label_pairs, naive_linked
from modecho.reads import call_matrix


def simulate(rng, n_reads=600, n_sites=80, rate=0.3, echo=0.0, linked=False):
    """Sites 2 nt apart. echo: chance that a real mark also triggers a false call at the next site."""
    truth = rng.random((n_reads, 1 if linked else n_sites)) < rate
    truth = np.broadcast_to(truth, (n_reads, n_sites))
    calls = (truth & (rng.random(truth.shape) < 0.9)) | (rng.random(truth.shape) < 0.03)
    false_next = np.zeros_like(calls)
    false_next[:, 1:] = truth[:, :-1] & (rng.random((n_reads, n_sites - 1)) < echo)
    return (calls | false_next).astype(np.int8), np.arange(n_sites) * 2


def test_odds_ratio_matches_hand_count():
    m = np.array([[1, 1]] * 40 + [[1, 0]] * 10 + [[0, 1]] * 20 + [[0, 0]] * 30 + [[1, -1]] * 50, dtype=np.int8)
    p = link_pairs(m, np.array([5, 8]))
    assert p.n[0] == 100 and p.distance[0] == 3  # molecules without a call at both sites are not counted
    assert p.log_or[0] == pytest.approx(np.log(40.5 * 30.5 / (10.5 * 20.5)))


def test_sites_that_never_vary_are_left_out():
    m = np.ones((200, 2), dtype=np.int8)
    m[:100, 0] = 0
    assert len(link_pairs(m, np.array([1, 2]))) == 0


def test_no_echo_no_link_gives_few_links():
    p = link_pairs(*simulate(np.random.default_rng(1)))
    assert naive_linked(p).mean() < 0.02


def test_echo_fools_the_usual_test_but_not_the_calibrated_one():
    rng = np.random.default_rng(2)
    null = fit_null(link_pairs(*simulate(rng, echo=0.3)))
    p = link_pairs(*simulate(rng, echo=0.3))
    near = p.distance == 2
    assert naive_linked(p)[near].mean() > 0.8
    labels = label_pairs(p, null)
    assert (labels[near] == SUPPORTED).mean() <= 0.05
    assert (labels[near] == ECHO).mean() > 0.8


def test_real_links_survive_calibration_next_door():
    rng = np.random.default_rng(3)
    null = fit_null(link_pairs(*simulate(rng, echo=0.3)))
    p = link_pairs(*simulate(rng, echo=0.3, linked=True))
    assert (label_pairs(p, null)[p.distance == 2] == SUPPORTED).mean() > 0.9


def test_uncalibrated_distance_and_thin_data_are_cannot_tell():
    p = link_pairs(*simulate(np.random.default_rng(4), linked=True))
    empty = EchoNull([float("nan")] * 8, [float("nan")] * 8, [0] * 8)
    assert set(label_pairs(p, empty)) == {CANNOT_TELL}
    thin = link_pairs(*simulate(np.random.default_rng(5), n_reads=100, rate=0.12))
    flat = EchoNull([0.0] * 8, [0.0] * 8, [99] * 8)
    labels = label_pairs(thin, flat)
    too_noisy = 2.0 / thin.se < 1.645 + 0.842
    assert too_noisy.any() and not too_noisy.all()
    assert set(labels[too_noisy]) <= {CANNOT_TELL, SUPPORTED}
    assert CANNOT_TELL not in set(labels[~too_noisy])


def test_bh_matches_known_values():
    assert bh_adjust([0.01, 0.04, 0.03, 0.5]) == pytest.approx([0.04, 0.16 / 3, 0.16 / 3, 0.5])


def make_read(seq, mm, ml, cigar=None, flag=0):
    r = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "x", "LN": 100}]}))
    r.query_name, r.flag, r.reference_id, r.reference_start = "r", flag, 0, 0
    r.query_sequence = seq
    r.cigarstring = cigar or f"{len(seq)}M"
    r.set_tag("MM", mm)
    r.set_tag("ML", __import__("array").array("B", ml))
    return r


def test_calls_mismatches_and_skipped_bases():
    ref = "ACAGA"
    implicit = make_read("ACAGA", "A+a.,0,1;", [250, 10])  # calls at 0 and 4; base 2 skipped
    explicit = make_read("ACAGA", "A+a?,0,1;", [250, 10])
    mismatch = make_read("ACTGA", "A+a.,0,0;", [250, 250])  # read has T where the reference has A
    m, pos = call_matrix([implicit, explicit, mismatch], ref, "A", "a")
    assert pos.tolist() == [0, 2, 4]
    assert m.tolist() == [[1, 0, 0], [1, -1, 0], [1, -1, 1]]


def test_reverse_reads_and_missing_models_are_ignored():
    reverse = make_read("ACAGA", "A+a.,0;", [250], flag=16)
    other = make_read("ACAGA", "A+17596.,0;", [250])
    m, _ = call_matrix([reverse, other], "ACAGA", "A", "a")
    assert m.shape == (0, 3)
