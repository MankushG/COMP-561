import numpy as np, pytest
from probalign import genome, model, stats, blast


def test_fit_gumbel_recovers_parameters():
    rng = np.random.default_rng(0)
    lam, K, n = 0.65, 0.2, 1_000_000
    for beta in (0.0, 15.0):
        maxima = {}
        for m in (30, 50, 100, 200):
            u = rng.random(3000)
            maxima[m] = (np.log(K * (m - beta) * n) - np.log(-np.log(u))) / lam  # inverse CDF
        l, k, b = stats.fit_gumbel(maxima, n)
        assert abs(l - lam) < 0.03 and abs(np.log(k / K)) < 0.5 and abs(b - beta) < 5
    l, k, b = stats.fit_gumbel(maxima, n, edge=False)
    assert b == 0.0 and l < lam  # ignoring the edge effect biases lambda downwards


def test_kastats():
    st = stats.KAStats(np.log(2), 0.1, 1000)
    assert np.isclose(st.evalue(10.0, 100), 0.1 * 100 * 1000 / 1024)
    assert np.isclose(st.evalue(st.min_score(100, 0.5), 100), 0.5)
    p = st.posterior(np.array([30.0, 30.0, 10.0]), 100)
    assert np.isclose(p[0], p[1]) and p[2] < 1e-5 and 0.49 < p[0] < 0.5
    e = st.evalue(20.0, 100)
    assert np.isclose(st.posterior(np.array([20.0]), 100)[0], 1 / (1 + e))
    assert len(st.posterior(np.array([]), 100)) == 0
    sb = stats.KAStats(np.log(2), 0.1, 1000, beta=20.0)
    assert np.isclose(sb.evalue(10.0, 100), 0.8 * st.evalue(10.0, 100)) and np.isclose(sb.evalue(5.0, 10), st.evalue(5.0, 1))


def test_null_maxima_small():
    seq, conf = genome.load_genome()
    S = model.pssm_marginal(seq[:20000], conf[:20000], 0.05)
    mx = stats.null_maxima(S, 8.0, 1.5, [40], 20, np.random.default_rng(0))
    assert mx[40].shape == (20,) and (mx[40] > 5).all() and (mx[40] < 40).all()


@pytest.mark.skipif(not (blast.BIN / "blastn").exists(), reason="blast not installed")
def test_blast_finds_planted(tmp_path):
    seq, _ = genome.load_genome()
    s = seq[:50000]
    db = blast.make_db(s, tmp_path, "t")
    q1 = s[1000:1100]
    q2 = genome.revcomp(s[30000:30080])
    rnd = np.random.default_rng(0).integers(0, 4, 60).astype(np.uint8)
    for task in blast.TASKS:
        h = blast.run_blast(db, [q1, q2, rnd], task=task)
        assert (h[0][0]["gstart"], h[0][0]["gend"], h[0][0]["strand"]) == (1000, 1100, 1)
        assert (h[1][0]["gstart"], h[1][0]["gend"], h[1][0]["strand"]) == (30000, 30080, -1)
        assert (h[0][0]["qstart"], h[0][0]["qend"]) == (0, 100)
        assert len(h[2]) == 0 or h[2][0]["evalue"] > 1e-3
