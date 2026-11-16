import numpy as np
from probalign import simulate3 as s3, regions, genome


def test_regions_helpers():
    iv = np.array([[10, 20], [40, 50]])
    assert regions.complement(iv, 0, 60).tolist() == [[0, 10], [20, 40], [50, 60]]
    assert regions.complement(iv, 15, 45).tolist() == [[20, 40]]
    assert regions.overlaps(iv, [0, 5, 19, 20, 39, 55], [10, 11, 25, 40, 41, 60]).tolist() == [False, True, True, False, True, False]
    m = regions.start_mask(iv, 4, 60)
    assert m[10:17].all() and not m[17:40].any() and m[40:47].all() and m.sum() == 14
    rng = np.random.default_rng(0)
    for _ in range(50):
        a, b = regions.sample_interval(iv, 8, rng)
        assert (a, b) in ((10, 20), (40, 50))
    assert regions.sample_interval(np.array([[0, 5], [10, 30]]), 8, rng) == (10, 30)


def test_correlated_errors_keep_marginals_and_cluster():
    rng = np.random.default_rng(1)
    n = 200000
    seq = rng.integers(0, 4, n).astype(np.uint8)
    conf = np.full(n, 0.8)
    x = s3.sample_true_bases_corr(seq, conf, rng, rho=0.8)
    w = x != seq
    assert abs(w.mean() - 0.2) < 0.01  # marginal error rate preserved
    assert w[1:][w[:-1]].mean() > 0.4  # P(wrong | previous wrong) >> 0.2
    x0 = s3.sample_true_bases_corr(seq, conf, rng, rho=0.0)
    w0 = x0 != seq
    assert abs(w0[1:][w0[:-1]].mean() - 0.2) < 0.02  # rho = 0 is the independent model
    conf2 = np.where(np.arange(n) % 2 == 0, 0.95, 0.6)
    w2 = s3.sample_true_bases_corr(seq, conf2, rng, rho=0.8) != seq
    assert abs(w2[::2].mean() - 0.05) < 0.01 and abs(w2[1::2].mean() - 0.4) < 0.01


def test_indel_length_power_law_and_evolve3():
    rng = np.random.default_rng(2)
    ls = np.array([s3.indel_length(rng, 1.6, 20) for _ in range(20000)])
    assert ls.min() == 1 and ls.max() <= 20 and 0.40 < (ls == 1).mean() < 0.50 and (ls >= 5).mean() > 0.08
    x = rng.integers(0, 4, 5000).astype(np.uint8)
    assert (s3.evolve3(x, rng) == x).all()
    y = s3.evolve3(x, rng, mu=0.1, kappa=4.0)
    d = y != x
    ts = y[d] == np.array([2, 3, 0, 1])[x[d]]
    assert abs(d.mean() - 0.1) < 0.02 and abs(ts.mean() - 4 / 6) < 0.06
    z = s3.evolve3(x, rng, indel=0.05)
    assert len(z) != len(x) or (z != x).any()


def test_origin_tables_bruteforce():
    rng = np.random.default_rng(3)
    seq = rng.integers(0, 4, 3000).astype(np.uint8)
    seq[500:540] = 0  # homopolymer: zero entropy
    seq[2000:2030] = seq[100:130]  # forward repeat
    seq[2500:2530] = genome.revcomp(seq[300:330])  # reverse-complement repeat
    t = s3.origin_tables(seq, w=24, k=14)
    assert t["ent"][505] == 0 and t["ent"][1000] > 2.5
    for p in (700, 1500):
        di = seq[p:p + 23].astype(int) * 4 + seq[p + 1:p + 24]
        c = np.bincount(di, minlength=16) / 23
        assert np.isclose(t["ent"][p], -(c[c > 0] * np.log2(c[c > 0])).sum())
    assert t["rep"][100:117].all() and t["rep"][2000:2017].all() and t["rep"][300:317].all() and t["rep"][2500:2517].all()
    assert t["rep"][1000:1400].mean() < 0.05


def test_simulate_queries3_classes_and_intervals():
    seq, conf = genome.load_genome()
    seq, conf = seq[:60000], conf[:60000]
    iv = np.array([[2000, 20000], [30000, 55000]])
    rng = np.random.default_rng(4)
    t = s3.origin_tables(seq)
    qs = s3.simulate_queries3(seq, conf, 300, 50, rng, iv, tables=t, mu=0.05, indel=0.02)
    assert len(qs["queries"]) == 300 and set(np.unique(qs["kind"])) <= {0, 1, 2}
    inside = ((qs["start"] >= 2000) & (qs["end"] <= 20000)) | ((qs["start"] >= 30000) & (qs["end"] <= 55000))
    assert inside.all() and (qs["end"] - qs["start"] == 50).all()
    ks = s3.kind_starts(t, 50, regions.start_mask(iv, 50, len(seq)))
    s = int(ks["lowcomplex"][0])
    assert np.isclose(t["ent"][s:s + 27].min(), min(t["ent"][s + j] for j in range(27)))
    lc = np.isin(qs["start"][qs["kind"] == 1], ks["lowcomplex"])
    rp = np.isin(qs["start"][qs["kind"] == 2], ks["repeat"])
    assert lc.all() and rp.all()
    # exact, indel-free query equals the genome wherever conf == 1
    q0 = s3.simulate_queries3(seq, conf, 20, 80, rng, iv, tables=t)
    for q, a, b, sd in zip(q0["queries"], q0["start"], q0["end"], q0["strand"]):
        x = q if sd == 1 else genome.revcomp(q)
        sure = conf[a:b] == 1.0
        assert (x[sure] == seq[a:b][sure]).all()


def test_add_flank():
    from probalign import chimera
    rng = np.random.default_rng(5)
    q = rng.integers(0, 4, 70).astype(np.uint8)
    sides = set()
    for frac, tot in ((0.3, 100), (0.5, 140)):
        for _ in range(20):
            c, side = chimera.add_flank(q, frac, rng)
            sides.add(side)
            assert len(c) == tot and ((c[-70:] == q).all() if side == 0 else (c[:70] == q).all())
    assert sides == {0, 1}
