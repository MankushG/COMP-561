"""Unit tests for Karlin-Altschul and Peaks-Over-Threshold tail statistics."""
import numpy as np
from probalign.stats import KAStats, POTTailStats, fit_pot_tail


def test_pot_tail_recovers_exponential_rate():
    rng = np.random.default_rng(42)
    # Synthetic left-truncated Gumbel-like distribution with exact exponential right tail lam=0.5
    true_lam = 0.5
    true_mu = 2.0
    xs = true_mu - np.log(-np.log(rng.uniform(1e-6, 1 - 1e-6, 20000))) / true_lam
    # Truncate left tail at 0 (mimics floor-truncated / unseeded search scores)
    xs = np.maximum(xs, 0.0)
    st = fit_pot_tail(xs, p_tail=0.10)
    assert abs(st.lam - true_lam) < 0.04
    # E-value calibration at E <= 0.01 and E <= 0.05 on fresh draws
    xtest = true_mu - np.log(-np.log(rng.uniform(1e-6, 1 - 1e-6, 20000))) / true_lam
    for thr in (0.01, 0.05, 0.1):
        obs = float((st.evalue(xtest) <= thr).mean())
        exp = float(1.0 - np.exp(-thr))
        assert 0.75 <= obs / exp <= 1.25
    # min_score is exact inverse of evalue
    for e in (0.001, 0.01, 0.1):
        assert np.isclose(st.evalue(st.min_score(e)), e, rtol=1e-6)
    # posterior sums to <= 1 and equals 1/(1+E) for a single hit
    s1 = np.array([st.min_score(0.05)])
    assert np.isclose(st.posterior(s1)[0], 1.0 / 1.05, rtol=1e-6)
    p2 = st.posterior(np.array([20.0, 20.0]))
    assert np.isclose(p2[0], p2[1]) and p2.sum() < 1.0
