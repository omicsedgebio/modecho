import numpy as np
import pytest

from experiment.baselines import adjusted_test, mantel_haenszel, outside_pore_window, share_rule
from modecho.links import EXCLUSION, LINK, link_pairs, usual_test
from tests.simulate import molecules


def rows(both, a, b, neither):
    return [[1, 1]] * both + [[1, 0]] * a + [[0, 1]] * b + [[0, 0]] * neither


def test_mantel_haenszel_matches_hand_calculation():
    calls = np.array(rows(10, 20, 30, 40) + rows(40, 30, 20, 10), dtype=np.int8)
    pairs = link_pairs(calls, np.array([0, 20]))
    log_or, p = mantel_haenszel(calls, np.array([0, 20]), pairs, np.repeat([0, 1], 100))
    assert np.exp(log_or[0]) == pytest.approx((10 * 40 / 100 + 40 * 10 / 100) / (20 * 30 / 100 + 30 * 20 / 100))
    # observed 50, expected 12 + 42, variance 2 * (30*70*40*60) / (100^2 * 99) in each half
    variance = 30 * 70 * 40 * 60 / (1e4 * 99) + 70 * 30 * 60 * 40 / (1e4 * 99)
    z = (50 - (30 * 40 / 100 + 70 * 60 / 100)) / np.sqrt(variance)
    assert p[0] == pytest.approx(__import__("math").erfc(abs(z) / 2**0.5))


def test_adjusting_removes_links_caused_by_good_and_bad_reads():
    m = molecules(np.random.default_rng(1), n=2000, quality_effect=True)
    calls = m.calls()
    pairs = link_pairs(calls, m.positions)
    assert (usual_test(pairs) == LINK).mean() > 0.5
    assert (adjusted_test(calls, m.positions, m.identity, pairs) == LINK).mean() < 0.05


def test_adjusting_does_not_remove_pore_artefacts_so_they_need_the_distance_rule():
    m = molecules(np.random.default_rng(2), n=2000, hide=0.7)
    calls = m.calls()
    pairs = link_pairs(calls, m.positions)
    adjusted = adjusted_test(calls, m.positions, m.identity, pairs)
    assert (adjusted[pairs.distance == 2] == EXCLUSION).mean() > 0.6
    assert not outside_pore_window(adjusted, pairs)[pairs.distance <= 10].any()


def test_share_rule_calls_independent_sites_exclusive_at_low_rates():
    pairs = link_pairs(np.array(rows(90, 210, 210, 490), dtype=np.int8), np.array([0, 20]))  # exactly 30% x 30%
    assert pairs.log_or[0] == pytest.approx(0, abs=0.01)
    assert share_rule(pairs)[0] == EXCLUSION
    assert usual_test(pairs)[0] == 0
