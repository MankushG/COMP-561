import numpy as np
from probalign import rerank


def test_logistic_recovers_separable_signal():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(4000, 3))
    p = 1 / (1 + np.exp(-(2 * X[:, 0] - 1 * X[:, 1] + 0.5)))
    y = (rng.random(4000) < p).astype(float)
    m = rerank.fit_logistic(X, y, l2=1e-3)
    q = rerank.predict_logistic(m, X)
    assert np.abs(q - p).mean() < 0.03
    assert abs(m["w"][2]) < 0.15  # irrelevant feature gets ~0 weight
    assert ((q > 0.5) == (y > 0.5)).mean() > 0.75


def test_isotonic_is_monotone_and_calibrates():
    x = np.array([1, 2, 3, 4, 5, 6.0])
    y = np.array([0, 1, 0, 1, 1, 1.0])
    m = rerank.fit_isotonic(x, y)
    f = rerank.predict_isotonic(m, x)
    assert (np.diff(f) >= 0).all() and np.allclose(f, [0, .5, .5, 1, 1, 1])
    assert rerank.predict_isotonic(m, [0.0, 100.0]).tolist() == [0.0, 1.0]
    rng = np.random.default_rng(1)
    s = rng.random(5000)
    lab = (rng.random(5000) < s ** 2).astype(float)
    g = rerank.predict_isotonic(rerank.fit_isotonic(s, lab), s)
    assert abs(g.mean() - lab.mean()) < 1e-9 and np.abs(g - s ** 2).mean() < 0.05
