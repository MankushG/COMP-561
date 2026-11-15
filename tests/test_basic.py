import numpy as np, pytest
from probalign import genome, model, simulate, evaluate as ev


@pytest.fixture(scope="module")
def g():
    return genome.load_genome()


def test_encode_decode_revcomp():
    a = genome.encode("ACGTTa")
    assert a.tolist() == [0, 1, 2, 3, 3, 0]
    assert genome.decode(genome.revcomp(a)) == "TAACGT"
    with pytest.raises(ValueError):
        genome.encode("ACGN")


def test_load_and_probs(g):
    seq, conf = g
    assert len(seq) == len(conf) == 604466
    P = genome.column_probs(seq[:1000], conf[:1000])
    assert np.allclose(P.sum(1), 1)
    assert np.allclose(P[np.arange(1000), seq[:1000]], conf[:1000])


def test_effective_conf():
    assert np.isclose(model.effective_conf([0.9], 0.0), 0.9 * (1 - model.MU_MIN) + 0.1 * model.MU_MIN / 3)
    assert np.isclose(model.effective_conf([1.0], 0.1), model.C_MAX * 0.9 + (1 - model.C_MAX) * 0.1 / 3)
    assert np.isclose(model.effective_conf([0.25], 0.3), 0.25)  # uniform column stays uniform


@pytest.mark.parametrize("mu", [0.0, 0.05, 0.2])
def test_marginal_is_exact_log_odds(g, mu):
    seq, conf = g
    S = model.pssm_marginal(seq[:5000], conf[:5000], mu).astype(np.float64)
    # sum_y q(y) 2^s(y) = 1 in every column  => ungapped lambda = ln 2 per bit
    assert np.allclose((0.25 * 2.0 ** S).sum(1), 1, atol=1e-5)
    # brute-force marginalisation for a few columns
    P = genome.column_probs(seq[:50], np.minimum(conf[:50], model.C_MAX))
    m = max(mu, model.MU_MIN)
    M = np.full((4, 4), m / 3)
    np.fill_diagonal(M, 1 - m)
    assert np.allclose(S[:50], np.log2(P @ M / 0.25), atol=1e-5)


def test_ml_and_expected(g):
    seq, conf = g
    s, c = seq[:2000], conf[:2000]
    Sm = model.pssm_ml(s, c, 0.05)
    assert len(np.unique(Sm)) == 2 and (Sm[np.arange(2000), s] > 0).all()
    Se = model.pssm_expected(s, c, 0.05).astype(np.float64)
    m = 0.05
    base = np.full((4, 4), np.log2(4 * m / 3))
    np.fill_diagonal(base, np.log2(4 * (1 - m)))
    P = genome.column_probs(s, np.minimum(c, model.C_MAX))
    assert np.allclose(Se, P @ base, atol=1e-5)
    # Jensen: expected score <= marginal log-odds... both built with same mu
    assert (Se <= model.pssm_marginal(s, c, m) + 1e-5).all()
    for name in model.SCHEMES:
        assert model.build_pssm(name, s, c, 0.05).shape == (2000, 4)


def test_sample_true_bases_rates():
    rng = np.random.default_rng(0)
    seq = np.zeros(200000, dtype=np.uint8)
    conf = np.full(200000, 0.7)
    x = simulate.sample_true_bases(seq, conf, rng)
    assert abs((x == 0).mean() - 0.7) < 0.01
    assert np.allclose(np.bincount(x, minlength=4)[1:] / 200000, 0.1, atol=0.005)
    x = simulate.sample_true_bases(seq, conf, rng, conf_gamma=2.0)
    assert abs((x == 0).mean() - 0.49) < 0.01
    x = simulate.sample_true_bases(seq, conf, rng, ts_frac=0.8)
    assert abs((x == 2).mean() - 0.24) < 0.01 and abs((x == 1).mean() - 0.03) < 0.005 and abs((x == 3).mean() - 0.03) < 0.005
    for b in range(4):  # never "wrong" to the same base
        y = simulate.sample_true_bases(np.full(5000, b, dtype=np.uint8), np.zeros(5000), rng, ts_frac=0.5)
        assert (y != b).all()


def test_mutate():
    rng = np.random.default_rng(1)
    x = rng.integers(0, 4, 100000).astype(np.uint8)
    assert (simulate.mutate(x, rng) == x).all()
    y = simulate.mutate(x, rng, mu=0.1)
    assert len(y) == len(x) and abs((y != x).mean() - 0.1) < 0.01
    y = simulate.mutate(x, rng, indel=0.02)
    assert len(y) != len(x) and abs(len(y) - len(x)) < 1500


def test_simulate_queries_truth(g):
    seq, conf = g
    rng = np.random.default_rng(2)
    hi_conf = np.ones_like(conf)
    qs = simulate.simulate_queries(seq, hi_conf, 50, 40, rng, region=(1000, 5000))
    for q, s, e, sd in zip(qs["queries"], qs["start"], qs["end"], qs["strand"]):
        assert 1000 <= s and e <= 5000 and e - s == 40
        ref = seq[s:e] if sd == 1 else genome.revcomp(seq[s:e])
        assert (q == ref).all()
    assert set(qs["strand"].tolist()) == {1, -1}


def test_queryset_roundtrip(tmp_path, g):
    seq, conf = g
    qs = simulate.simulate_queries(seq, conf, 20, 30, np.random.default_rng(3), mu=0.1, indel=0.05)
    simulate.save_queryset(tmp_path / "q.npz", qs, {"a": 1})
    r = simulate.load_queryset(tmp_path / "q.npz")
    assert all((a == b).all() for a, b in zip(qs["queries"], r["queries"]))
    assert (r["start"] == qs["start"]).all() and (r["strand"] == qs["strand"]).all() and "a" in r["meta"]
    assert len(simulate.random_queries(5, 17, np.random.default_rng(0))[0]) == 17


def test_is_correct():
    assert ev.is_correct(100, 200, 1, 100, 200, 1)
    assert not ev.is_correct(100, 200, -1, 100, 200, 1)
    assert ev.is_correct(150, 250, 1, 100, 200, 1)  # 50% overlap
    assert not ev.is_correct(151, 251, 1, 100, 200, 1)  # 49%
    assert ev.is_correct(120, 140, 1, 100, 200, 1)  # short partial hit inside truth
    assert not ev.is_correct(300, 400, 1, 100, 200, 1)


def _hits(rows):
    h = np.zeros(len(rows), dtype=ev.HIT_DTYPE)
    for i, (gs, ge, sd, sc, e) in enumerate(rows):
        h[i]["gstart"], h[i]["gend"], h[i]["strand"], h[i]["score"], h[i]["evalue"] = gs, ge, sd, sc, e
    return h


def test_score_query_and_evaluate():
    truth = {"start": np.array([100, 100, 100, 100]), "end": np.array([200, 200, 200, 200]), "strand": np.array([1, 1, 1, 1])}
    hits = [_hits([(100, 200, 1, 50, 1e-9), (900, 1000, 1, 20, 1.0)]),  # correct top
            _hits([(900, 1000, 1, 50, 1e-9), (100, 200, 1, 40, 1e-5)]),   # correct but rank 2
            _hits([(900, 1000, 1, 50, 1e-9), (100, 200, 1, 50, 1e-9)]),   # tie
            _hits([])]
    s, per = ev.evaluate(hits, truth)
    assert [p["top1"] for p in per] == [1.0, 0.0, 0.5, 0.0]
    assert np.isclose(s["top1"], 1.5 / 4) and s["recall@0.001"] == 0.75
    assert per[0]["false@10"] == 1 and per[0]["false@0.001"] == 0 and per[1]["false@0.001"] == 1
    assert per[1]["true_score"] == 40 and per[1]["best_wrong_score"] == 50
    assert s["false_per_query@0.001"] == 0.5


def test_wilson_mcnemar():
    lo, hi = ev.wilson_ci(50, 100)
    assert 0.40 < lo < 0.41 and 0.59 < hi < 0.60
    assert ev.wilson_ci(0, 10)[0] == 0.0
    a = np.array([1] * 30 + [0] * 10)
    b = np.array([1] * 20 + [0] * 20)
    n10, n01, p = ev.mcnemar(a, b)
    assert (n10, n01) == (10, 0) and p < 0.01
    assert ev.mcnemar(a, a)[2] == 1.0
