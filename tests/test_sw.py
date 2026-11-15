import numpy as np, pytest
from probalign import sw, genome, model
from probalign.evaluate import HIT_DTYPE


def ref_sw(S, q, go, ge):
    """Slow pure-Python Gotoh. Returns (best, colmax)."""
    W, m = len(S), len(q)
    NEG = -1e30
    H = [[0.0] * (m + 1) for _ in range(W + 1)]
    E = [[NEG] * (m + 1) for _ in range(W + 1)]
    F = [[NEG] * (m + 1) for _ in range(W + 1)]
    for i in range(1, W + 1):
        for j in range(1, m + 1):
            E[i][j] = max(H[i - 1][j] - go - ge, E[i - 1][j] - ge)
            F[i][j] = max(H[i][j - 1] - go - ge, F[i][j - 1] - ge)
            H[i][j] = max(0.0, H[i - 1][j - 1] + float(S[i - 1][q[j - 1]]), E[i][j], F[i][j])
    colmax = [max(H[i][1:]) for i in range(1, W + 1)]
    return max(colmax), colmax


def rand_case(rng, W=60, m=15):
    S = rng.normal(-0.5, 2.0, size=(W, 4)).astype(np.float32)
    q = rng.integers(0, 4, m).astype(np.uint8)
    return S, q


@pytest.mark.parametrize("seed", range(8))
def test_scan_and_align_match_reference(seed):
    rng = np.random.default_rng(seed)
    S, q = rand_case(rng, W=int(rng.integers(20, 80)), m=int(rng.integers(5, 25)))
    go, ge = float(rng.choice([0.5, 3, 8])), float(rng.choice([0.5, 1.5]))
    best, colmax = ref_sw(S, q, go, ge)
    cm = sw.sw_scan(S, q, go, ge)
    assert np.allclose(cm, colmax, atol=1e-3)
    sc, g0, g1, q0, q1 = sw.sw_align(S, q, go, ge)
    assert abs(sc - best) < 1e-3
    assert 0 <= g0 <= g1 <= len(S) and 0 <= q0 <= q1 <= len(q)
    if best > 0:
        assert abs(cm[g1 - 1] - best) < 1e-3
        # re-aligning only the reported sub-rectangle must reproduce the score
        sc2 = sw.sw_align(S[g0:g1], q[q0:q1], go, ge)[0]
        assert abs(sc2 - best) < 1e-3


def test_align_recovers_planted_indel():
    rng = np.random.default_rng(5)
    g = rng.integers(0, 4, 300).astype(np.uint8)
    S = model.pssm_marginal(g, np.ones(300), 0.02)
    q = np.concatenate([g[100:130], g[133:170]])  # 3-base deletion in query
    sc, g0, g1, q0, q1 = sw.sw_align(S, q, 4.0, 1.0)
    assert (g0, g1, q0, q1) == (100, 170, 0, 67)
    ungapped = float(S[np.arange(100, 130), q[:30]].sum() + S[np.arange(133, 170), q[30:]].sum())
    assert abs(sc - (ungapped - 4.0 - 3.0)) < 1e-2


def test_peaks():
    cm = np.zeros(100, dtype=np.float32)
    cm[10] = 5
    cm[12] = 7
    cm[50] = 6
    cm[53] = 4
    cm[90] = 2
    ps = np.zeros(8, dtype=np.float32)
    pe = np.zeros(8, dtype=np.int64)
    n = sw._peaks(cm, np.float32(3), 10, 8, ps, pe)
    assert n == 2 and pe[:2].tolist() == [12, 50] and ps[:2].tolist() == [7, 6]
    cm[:] = np.arange(100) % 7 + 1  # many peaks, cap 3 -> keep best
    n = sw._peaks(cm, np.float32(1), 2, 3, ps, pe)
    assert n == 3 and (ps[:3] == 7).all()


def _h(rows):
    return np.array([(a, b, 0, 0, s, sc, np.nan) for a, b, s, sc in rows], dtype=HIT_DTYPE)


def test_dedupe():
    h = sw.dedupe(_h([(100, 200, 1, 10), (110, 205, 1, 20), (100, 200, -1, 5), (500, 600, 1, 1)]))
    assert h["score"].tolist() == [20, 5, 1]
    assert len(sw.dedupe(_h([]))) == 0


def test_window_for_end():
    assert sw.window_for_end(5, 100, 1000) == (0, 6)
    a, b = sw.window_for_end(500, 100, 1000)
    assert b == 501 and b - a == 170


def test_exhaustive_search_finds_origin_both_strands():
    seq, conf = genome.load_genome()
    seq, conf = seq[:30000], conf[:30000]
    S = model.pssm_marginal(seq, conf, 0.05)
    q1 = seq[12000:12080].copy()
    q2 = genome.revcomp(seq[20000:20060])
    rnd = np.random.default_rng(0).integers(0, 4, 80).astype(np.uint8)
    hits = sw.exhaustive_search(S, [q1, q2, rnd], 8.0, 1.5, [25, 25, 25])
    assert (hits[0][0]["gstart"], hits[0][0]["gend"], hits[0][0]["strand"]) == (12000, 12080, 1)
    assert (hits[1][0]["gstart"], hits[1][0]["gend"], hits[1][0]["strand"]) == (20000, 20060, -1)
    assert np.isclose(hits[0][0]["score"], S[np.arange(12000, 12080), q1].sum(), atol=1e-2)
    assert len(hits[2]) == 0 or hits[2][0]["score"] < 40  # random query: nothing strong
    # batch result equals single scan maximum
    assert np.isclose(hits[0][0]["score"], sw.sw_scan(S, q1, 8.0, 1.5).max(), atol=1e-3)


def ref_forward(S, q, go, ge):
    W, m = len(S), len(q)
    d, e = 2.0 ** (-(go + ge)), 2.0 ** (-ge)
    M = [[0.0] * (m + 1) for _ in range(W + 1)]
    X = [[0.0] * (m + 1) for _ in range(W + 1)]
    Y = [[0.0] * (m + 1) for _ in range(W + 1)]
    tot = 0.0
    for i in range(1, W + 1):
        for j in range(1, m + 1):
            M[i][j] = 2.0 ** float(S[i - 1][q[j - 1]]) * (1 + M[i - 1][j - 1] + X[i - 1][j - 1] + Y[i - 1][j - 1])
            X[i][j] = d * (M[i - 1][j] + Y[i - 1][j]) + e * X[i - 1][j]
            Y[i][j] = d * (M[i][j - 1] + X[i][j - 1]) + e * Y[i][j - 1]
            tot += M[i][j]
    return np.log2(tot)


@pytest.mark.parametrize("seed", range(5))
def test_forward_matches_reference_and_dominates_viterbi(seed):
    rng = np.random.default_rng(100 + seed)
    S, q = rand_case(rng, W=int(rng.integers(10, 50)), m=int(rng.integers(4, 20)))
    go, ge = float(rng.choice([0.5, 3, 8])), float(rng.choice([0.5, 1.5]))
    f = sw.forward_window(S, q, go, ge)
    assert abs(f - ref_forward(S, q, go, ge)) < 1e-6
    assert f >= sw.sw_align(S, q, go, ge)[0] - 1e-4


def test_forward_ungapped_is_sum_over_all_diagonal_segments():
    rng = np.random.default_rng(7)
    S, q = rand_case(rng, W=9, m=5)
    tot = 0.0
    for i in range(9):
        for j in range(5):
            for n in range(1, min(9 - i, 5 - j) + 1):
                tot += 2.0 ** sum(float(S[i + t, q[j + t]]) for t in range(n))
    assert abs(sw.forward_window(S, q, 500.0, 500.0) - np.log2(tot)) < 1e-6


def ref_glocal(S, q, go, ge):
    W, m = len(S), len(q)
    NEG = -1e30
    H = [[0.0] * (m + 1) for _ in range(W + 1)]
    E = [[NEG] * (m + 1) for _ in range(W + 1)]
    F = [[NEG] * (m + 1) for _ in range(W + 1)]
    for i in range(W + 1):
        for j in range(1, m + 1):
            F[i][j] = max(H[i][j - 1] - go - ge, F[i][j - 1] - ge)
            if i == 0:
                H[i][j] = F[i][j]
                continue
            E[i][j] = max(H[i - 1][j] - go - ge, E[i - 1][j] - ge)
            H[i][j] = max(H[i - 1][j - 1] + float(S[i - 1][q[j - 1]]), E[i][j], F[i][j])
    return max(H[i][m] for i in range(W + 1))


@pytest.mark.parametrize("seed", range(6))
def test_glocal_matches_reference(seed):
    rng = np.random.default_rng(200 + seed)
    S, q = rand_case(rng, W=int(rng.integers(8, 50)), m=int(rng.integers(3, 20)))
    go, ge = float(rng.choice([0.5, 3, 8])), float(rng.choice([0.5, 1.5]))
    g = sw.glocal_window(S, q, go, ge)
    assert abs(g - ref_glocal(S, q, go, ge)) < 1e-3
    assert g <= sw.sw_align(S, q, go, ge)[0] + 1e-3  # constrained problem cannot beat local


def test_glocal_equals_local_for_perfect_full_length_match():
    rng = np.random.default_rng(3)
    g = rng.integers(0, 4, 200).astype(np.uint8)
    S = model.pssm_marginal(g, np.ones(200), 0.05)
    q = g[50:90]
    assert abs(sw.glocal_window(S, q, 8.0, 1.5) - sw.sw_align(S, q, 8.0, 1.5)[0]) < 1e-3


def test_glocal_scan_agrees_with_window_and_top2():
    rng = np.random.default_rng(11)
    g = rng.integers(0, 4, 3000).astype(np.uint8)
    conf = rng.uniform(0.6, 1.0, 3000)
    S = model.pssm_marginal(g, conf, 0.1)
    q = g[1200:1240].copy()
    q[7] = (q[7] + 1) % 4
    cm = sw.glocal_scan(S, q, 8.0, 1.5)
    assert abs(cm.max() - sw.glocal_window(S, q, 8.0, 1.5)) < 1e-3 and int(np.argmax(cm)) == 1239
    assert abs(cm[1239] - sw.glocal_window(S[1150:1290], q, 8.0, 1.5)) < 1e-3
    res = sw.glocal_scan_top2(S, np.concatenate([q, q]), np.array([0, 40, 80]), 8.0, 1.5)
    assert np.allclose(res[0], res[1]) and res[0, 1] == 1239 and abs(res[0, 0] - cm.max()) < 1e-3
    far = np.abs(np.arange(3000) - 1239) > 40
    assert abs(res[0, 2] - cm[far].max()) < 1e-3 and res[0, 2] < res[0, 0]
