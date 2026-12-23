"""Published ways of calling links and exclusions, rebuilt from their Methods text to compare against.

These are our re-implementations, not the authors' code.
"""

import numpy as np

from modecho.links import EXCLUSION, LINK, NONE, Pairs, bh_adjust, pair_tables, two_sided_p

PORE_WINDOW = 10


def quintiles(values):
    """0-4 by rank. Missing values share the middle group."""
    out = np.full(len(values), 2)
    ok = ~np.isnan(values)
    out[ok] = np.argsort(np.argsort(values[ok], kind="stable"), kind="stable") * 5 // max(1, ok.sum())
    return out


def global_level(calls):
    """Per molecule: share of its variable sites (modified in 25-90% of molecules) that are modified."""
    seen, mod = calls >= 0, calls == 1
    with np.errstate(divide="ignore", invalid="ignore"):
        rate = mod.sum(0) / seen.sum(0)
        variable = (rate >= 0.25) & (rate <= 0.90)
        return mod[:, variable].sum(1) / seen[:, variable].sum(1)


def mantel_haenszel(calls, positions, pairs: Pairs, strata):
    """(log odds ratio, p) per pair, adjusted for strata (Mantel-Haenszel estimate, Cochran-Mantel-Haenszel test)."""
    column = {p: k for k, p in enumerate(positions)}
    i = np.array([column[p] for p in pairs.pos_a], dtype=int)
    j = np.array([column[p] for p in pairs.pos_b], dtype=int)
    top, bottom, diff, var = (np.zeros(len(pairs)) for _ in range(4))
    for s in np.unique(strata):
        a, b, c, d = pair_tables(calls[strata == s], i, j)
        n = a + b + c + d
        ok = n >= 2
        a, b, c, d, n = (np.where(ok, x, 1.0) for x in (a, b, c, d, n))
        top += np.where(ok, a * d / n, 0)
        bottom += np.where(ok, b * c / n, 0)
        diff += np.where(ok, a - (a + b) * (a + c) / n, 0)
        var += np.where(ok, (a + b) * (c + d) * (a + c) * (b + d) / (n**2 * np.maximum(n - 1, 1)), 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        log_or = np.log(top) - np.log(bottom)
        z = np.where(var > 0, diff / np.sqrt(var), 0)
    return np.nan_to_num(log_or, nan=0.0, posinf=np.inf, neginf=-np.inf), two_sided_p(z)


def adjusted_test(calls, positions, identity, pairs: Pairs):
    """Ettenger & Fleming 2026: adjust for read quality and overall modification level; q < 0.01, OR >= 1.3 or <= 0.77.

    Their text adjusts for "both" without giving the exact combination; we cross the two sets of five groups.
    """
    strata = quintiles(identity) * 5 + quintiles(global_level(calls))
    log_or, p = mantel_haenszel(calls, positions, pairs, strata)
    significant = bh_adjust(p) < 0.01
    return np.select(
        [significant & (log_or >= np.log(1.3)), significant & (log_or <= np.log(0.77))], [LINK, EXCLUSION], NONE
    )


def outside_pore_window(calls_made, pairs: Pairs):
    """Their distance rule: pairs within the ~10-nt pore window are not judged."""
    return np.where(pairs.distance <= PORE_WINDOW, NONE, calls_made)


def share_rule(pairs: Pairs):
    """ORCA 2026, as written: compare shares of molecules with both marks and with only one. No comparison to chance.

    ORCA estimates the shares from raw signal; here they come from modification calls, so this tests the rule only.
    """
    both, a, b = pairs.both / pairs.n, pairs.only_a / pairs.n, pairs.only_b / pairs.n
    exclusive = (2 * both - a - b < -0.2) & (both < np.minimum(a, b))
    return np.select([both > np.maximum(a, b), exclusive], [LINK, EXCLUSION], NONE)
