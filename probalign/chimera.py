"""Chimeric (partly homologous) queries: a simulated homologous query plus a random non-homologous flank on one
side. The truth interval stays that of the homologous part."""
import numpy as np


def add_flank(q, frac, rng):
    """Return q with a uniform-random flank making up `frac` of the result, on a random side, and the side (0 = left)."""
    n = int(round(frac * len(q) / (1.0 - frac)))
    fl = rng.integers(0, 4, n).astype(np.uint8)
    left = rng.random() < 0.5
    return (np.concatenate([fl, q]) if left else np.concatenate([q, fl])), (0 if left else 1)
