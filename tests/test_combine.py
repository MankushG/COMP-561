import numpy as np
from probalign import genome, model
from probalign.index import build_index
from probalign.search import Searcher
from probalign.combine import LengthAdaptive, MultiMuGlocal


def test_length_adaptive_dispatch():
    la = LengthAdaptive([(40, "short"), (70, "mid"), (10 ** 9, "long")])
    assert [la.pick(m) for m in (10, 40, 41, 70, 71, 5000)] == ["short", "short", "mid", "mid", "long", "long"]


def test_multimu_keeps_true_locus_first_and_is_max_of_shifted_scores():
    seq, conf = genome.load_genome()
    seq, conf = seq[:30000], conf[:30000]
    S1, S2 = model.pssm_marginal(seq, conf, 0.1), model.pssm_marginal(seq, conf, 0.2)
    base = Searcher(S1, build_index(seq, conf, 7, g=1), min_score=12.0, rescore="glocal")
    Ls, th = np.array([30.0, 200.0]), np.array([5.0, 5.0])
    mm = MultiMuGlocal(base, {0.1: (S1, Ls, th), 0.2: (S2, Ls, th + 100.0)})  # mu=0.2 handicapped -> mu=0.1 wins
    q = seq[7000:7050].copy()
    q[10] = (q[10] + 1) % 4
    hb, hm = base.search(q), mm.search(q)
    assert (hm[0]["gstart"], hm[0]["gend"]) == (7000, 7050) and len(hm) == len(hb)
    assert np.isclose(hm[0]["score"], hb[0]["score"] - 5.0, atol=1e-3)
    assert (np.diff(hm["score"]) <= 1e-9).all()
    assert len(mm.search(np.zeros(3, dtype=np.uint8))) == 0


def test_learned_significance_scores_top_hit_with_model():
    from probalign.combine import LearnedSignificance, top_hit_features, FEATURE_NAMES
    seq, conf = genome.load_genome()
    seq, conf = seq[:30000], conf[:30000]
    S = model.pssm_marginal(seq, conf, 0.1)
    base = Searcher(S, build_index(seq, conf, 7, g=1), min_score=12.0, rescore="glocal")
    q = seq[7000:7050].copy()
    hits, info = base.search(q, return_info=True)
    f = top_hit_features(hits, info, len(q))
    assert len(f) == len(FEATURE_NAMES) and f[0] == hits["score"][0] and np.isclose(f[5], 1.0) and f[1] <= 15.0
    w = np.zeros(len(f) + 1)
    w[0] = 2.0
    w[-1] = 1.0
    mdl = {"w": w, "mu": np.zeros(len(f)), "sd": np.ones(len(f))}
    out = LearnedSignificance(base, mdl).search(q)
    assert len(out) == 1 and np.isclose(out["score"][0], 2.0 * hits["score"][0] + 1.0) and out[0]["gstart"] == 7000
    assert len(LearnedSignificance(base, mdl).search(np.zeros(3, dtype=np.uint8))) == 0


def test_null_features_and_adjustment():
    from probalign.combine import null_features, NullAdjusted
    seq, conf = genome.load_genome()
    seq, conf = seq[:30000], conf[:30000]
    S = model.pssm_marginal(seq, conf, 0.1)
    Sbar, Svar = S.mean(0).astype(float), S.var(0).astype(float)
    q = seq[7000:7050].copy()
    f = null_features(q, Sbar, Svar)
    mu0 = np.mean([S[i:i + 50][np.arange(50), q].sum() for i in range(0, 29000, 97)])
    assert len(f) == 8 and abs(f[2] * 50 - mu0) < 6.0  # analytic mean ~ empirical mean over loci
    assert null_features(np.zeros(20, dtype=np.uint8), Sbar, Svar)[4] == 0.0 and null_features(np.zeros(20, dtype=np.uint8), Sbar, Svar)[6] == 1.0
    base = Searcher(S, build_index(seq, conf, 7, g=1), min_score=12.0, rescore="glocal")
    coefs = np.zeros((2, 8))
    coefs[:, 0] = 3.0
    na = NullAdjusted(base, Sbar, Svar, coefs, np.array([30.0, 100.0]))
    hb, ha = base.search(q), na.search(q)
    assert np.isclose(ha["score"][0], hb["score"][0] - 3.0) and ha[0]["gstart"] == 7000 and na.predict(q) == 3.0
    # Preserves ties and supports log-length interpolation across bins
    coefs2 = np.zeros((2, 8))
    coefs2[0, 0] = 2.0
    coefs2[1, 0] = 6.0
    na_i = NullAdjusted(base, Sbar, Svar, coefs2, np.array([25.0, 100.0]), interp=True)
    assert np.isclose(na_i.predict(np.zeros(50, dtype=np.uint8)), 4.0)  # geometric midpoint of 25 and 100
    assert np.allclose(na.search(q)["score"], hb["score"] - 3.0)
    # Localized low-complexity features spot a 20-bp homopolymer patch inside a random 100-mer
    from probalign.combine import null_features_lc
    rng = np.random.default_rng(7)
    r100 = rng.integers(0, 4, 100, dtype=np.uint8)
    patch = r100.copy()
    patch[40:60] = 0
    f_r, f_p = null_features_lc(r100, Sbar, Svar), null_features_lc(patch, Sbar, Svar)
    assert len(f_r) == 11 and f_p[8] == 0.0 and f_r[8] > 2.0 and f_p[9] > f_r[9] and f_p[10] > f_r[10]
