"""Simulated molecules with known truth."""

import numpy as np

from modecho.reads import Molecules


def molecules(
    rng, n=500, sites=60, rate=0.3, echo=0.0, hide=0.0, truth="independent", quality_effect=False, spacing=2
):
    """echo: a mark triggers false calls at the next two sites. hide: it hides real marks there.

    truth: 'independent', 'linked' (all sites together) or 'exclusive' (a mark never has a marked next neighbour).
    """
    if truth == "linked":
        real = np.broadcast_to(rng.random((n, 1)) < rate, (n, sites)).copy()
    else:
        real = rng.random((n, sites)) < rate
        if truth == "exclusive":
            for k in range(1, sites):
                real[:, k] &= ~real[:, k - 1]
    identity = rng.uniform(0.85, 0.99, n)
    detect = np.where(identity > 0.92, 0.95, 0.25)[:, None] if quality_effect else 0.9
    called = (real & (rng.random(real.shape) < detect)) | (rng.random(real.shape) < 0.02)
    for step in (1, 2):
        before = np.zeros_like(real)
        before[:, step:] = real[:, :-step]
        called &= ~(before & (rng.random(real.shape) < hide))
        called |= before & (rng.random(real.shape) < echo)
    return Molecules(np.where(called, 250, 5).astype(np.int16), np.arange(sites) * spacing, identity)
