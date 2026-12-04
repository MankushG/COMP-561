import numpy as np, pytest
from probalign import submodel, model, genome, simulate2


def test_k2p_matrix_properties():
    M = submodel.k2p_matrix(0.2, 4.0)
    assert np.allclose(M.sum(1), 1) and np.allclose(np.diag(M), 0.8)
    assert np.isclose(M[0, 2], 0.2 * 4 / 6) and np.isclose(M[0, 1], 0.2 / 6) and np.isclose(M[1, 3], M[0, 2])
    assert np.allclose(submodel.k2p_matrix(0.1, 1.0)[0], [0.9, 0.1 / 3, 0.1 / 3, 0.1 / 3])  # kappa=1 is JC


def test_gtr_reduces_to_k2p_and_scales():
    for mu, k in ((0.05, 1.0), (0.1, 4.0), (0.2, 2.0)):
        assert np.allclose(submodel.hky_matrix(mu, k), submodel.gtr_matrix(mu, (1, k, 1, 1, k, 1)), atol=1e-9)
        H = submodel.hky_matrix(mu, k)
        assert np.allclose(H.sum(1), 1) and abs(1 - np.diag(H).mean() - mu) < 1e-6
    pi = np.array([0.2, 0.3, 0.3, 0.2])
    G = submodel.gtr_matrix(0.1, (1, 3, 1, 1, 3, 1), pi)
    assert abs(1 - (pi * np.diag(G)).sum() - 0.1) < 1e-6
    assert np.allclose(pi[:, None] * G, (pi[:, None] * G).T, atol=1e-9)  # reversibility


def test_pssm_evo_matches_marginal_for_jc_and_bruteforce():
    seq, conf = genome.load_genome()
    s, c = seq[:3000], conf[:3000]
    assert np.allclose(submodel.pssm_evo(s, c, submodel.k2p_matrix(0.1, 1.0)), model.pssm_marginal(s, c, 0.1), atol=1e-5)
    M = submodel.k2p_matrix(0.1, 4.0)
    P = submodel.column_likelihood(s, c, M)
    D = genome.column_probs(s, np.minimum(c, model.C_MAX))
    assert np.allclose(P, D @ M, atol=1e-12) and np.allclose(P.sum(1), 1)
    S = submodel.pssm_evo(s, c, M)
    ts = submodel.TS[s]
    tv = (ts + 1) % 4
    assert (S[np.arange(3000), ts] > S[np.arange(3000), tv]).all()  # transitions penalised less


def test_cpg_boost_only_at_cpg_columns():
    s = genome.encode("AACGTTACGA")
    c = np.full(10, 0.99)
    M = submodel.k2p_matrix(0.1, 4.0)
    P0, P1 = submodel.column_likelihood(s, c, M), submodel.column_likelihood(s, c, M, cpg_factor=5.0)
    cpg = [2, 3, 7, 8]
    other = [i for i in range(10) if i not in cpg]
    assert np.allclose(P0[other], P1[other]) and np.allclose(P1.sum(1), 1)
    assert P1[2, 3] > 4 * P0[2, 3] and P1[3, 0] > 4 * P0[3, 0] and P1[2, 1] < P0[2, 1]
    # High mu + high CpG factor must stay a valid strictly positive probability distribution
    P_hi = submodel.column_likelihood(s, c, submodel.k2p_matrix(0.4, 2.0), cpg_factor=6.0)
    assert (P_hi > 0).all() and np.allclose(P_hi.sum(1), 1) and np.isfinite(submodel.pssm_evo(s, c, submodel.k2p_matrix(0.4, 2.0), 6.0)).all()


def test_evolve_rates():
    rng = np.random.default_rng(0)
    x = rng.integers(0, 4, 300000).astype(np.uint8)
    y = simulate2.evolve(x, rng, mu=0.1, kappa=4.0)
    d = y != x
    assert abs(d.mean() - 0.1) < 0.003
    assert abs((y[d] == submodel.TS[x[d]]).mean() - 4 / 6) < 0.01
    y = simulate2.evolve(x, rng, mu=0.05, kappa=4.0, cpg_factor=6.0)
    cpg = np.zeros(len(x), bool)
    cpg[:-1] |= (x[:-1] == 1) & (x[1:] == 2)
    cpg[1:] |= (x[1:] == 2) & (x[:-1] == 1)
    assert abs((y[cpg] == submodel.TS[x[cpg]]).mean() - 6 * 0.05 * 4 / 6) < 0.01
    assert abs((y[~cpg] != x[~cpg]).mean() - 0.05) < 0.003
    assert (simulate2.evolve(x[:1000], rng) == x[:1000]).all()
    assert len(simulate2.evolve(x[:5000], rng, indel=0.05)) != 5000


def test_simulate_queries2_truth():
    seq, conf = genome.load_genome()
    rng = np.random.default_rng(1)
    qs = simulate2.simulate_queries2(seq, np.ones_like(conf), 30, 40, rng, region=(1000, 9000))
    for q, s, e, sd in zip(qs["queries"], qs["start"], qs["end"], qs["strand"]):
        ref = seq[s:e] if sd == 1 else genome.revcomp(seq[s:e])
        assert 1000 <= s and e <= 9000 and (q == ref).all()
