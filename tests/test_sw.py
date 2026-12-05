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


def ref_glocal_clip(S, q, go, ge, clip, go2=1e15, ge2=1e15):
    """Slow brute-force reference: max over all non-empty query substrings q[j0:j1] of
    (two-piece affine glocal score of q[j0:j1] on S) - clip*(j0>0) - clip*(j1<m)."""
    W, m = len(S), len(q)
    NEG = -1e30

    def two_piece_glocal(sub):
        ms = len(sub)
        H = [[0.0] * (ms + 1) for _ in range(W + 1)]
        E1 = [[NEG] * (ms + 1) for _ in range(W + 1)]
        E2 = [[NEG] * (ms + 1) for _ in range(W + 1)]
        F1 = [[NEG] * (ms + 1) for _ in range(W + 1)]
        F2 = [[NEG] * (ms + 1) for _ in range(W + 1)]
        for i in range(W + 1):
            for j in range(1, ms + 1):
                F1[i][j] = max(H[i][j - 1] - go - ge, F1[i][j - 1] - ge)
                F2[i][j] = max(H[i][j - 1] - go2 - ge2, F2[i][j - 1] - ge2)
                if i == 0:
                    H[i][j] = max(F1[i][j], F2[i][j])
                    continue
                E1[i][j] = max(H[i - 1][j] - go - ge, E1[i - 1][j] - ge)
                E2[i][j] = max(H[i - 1][j] - go2 - ge2, E2[i - 1][j] - ge2)
                H[i][j] = max(H[i - 1][j - 1] + float(S[i - 1][sub[j - 1]]), E1[i][j], E2[i][j], F1[i][j], F2[i][j])
        return max(H[i][ms] for i in range(W + 1))

    best = NEG
    for j0 in range(m):
        for j1 in range(j0 + 1, m + 1):
            sc = two_piece_glocal(q[j0:j1]) - (clip if j0 > 0 else 0.0) - (clip if j1 < m else 0.0)
            if sc > best:
                best = sc
    return best


@pytest.mark.parametrize("seed", range(5))
def test_glocal_clip_matches_bruteforce_and_limits(seed):
    rng = np.random.default_rng(300 + seed)
    S, q = rand_case(rng, W=int(rng.integers(10, 35)), m=int(rng.integers(4, 12)))
    go, ge = float(rng.choice([2.0, 6.0])), float(rng.choice([1.0, 1.5]))
    go2, ge2 = go + 4.0, 0.3
    # Limit 1: large clip -> exact glocal
    assert abs(sw.glocal_clip_window(S, q, go, ge) - sw.glocal_window(S, q, go, ge)) < 1e-3
    # Limit 2: clip = 0 -> exact local sw_align (when positive)
    loc = sw.sw_align(S, q, go, ge)[0]
    if loc > 0:
        assert abs(sw.glocal_clip_window(S, q, go, ge, clip=0.0) - loc) < 1e-3
    # Finite clip + two-piece affine matches brute-force over all query substrings
    for clip in (3.0, 10.0):
        got = sw.glocal_clip_window(S, q, go, ge, clip=clip, go2=go2, ge2=ge2)
        exp = ref_glocal_clip(S, q, go, ge, clip=clip, go2=go2, ge2=ge2)
        assert abs(got - exp) < 1e-3
        # One-sided clip: brute-force over substrings anchored at j0 == 0 or j1 == m
        got1 = sw.glocal_clip1_window(S, q, go, ge, clip=clip, go2=go2, ge2=ge2)
        exp1 = -1e30
        m = len(q)
        for j0 in range(m):
            for j1 in range(j0 + 1, m + 1):
                if j0 > 0 and j1 < m:
                    continue
                sc = ref_glocal_clip(S, q[j0:j1], go, ge, clip=1e15, go2=go2, ge2=ge2) - (clip if j0 > 0 else 0.0) - (clip if j1 < m else 0.0)
                if sc > exp1:
                    exp1 = sc
        assert abs(got1 - exp1) < 1e-3
        assert got1 <= got + 1e-3


def test_glocal_burst_matches_glocal_at_alpha0_and_exact_2m_enumeration():
    from probalign import submodel
    rng = np.random.default_rng(42)
    W, m = 25, 8
    g = rng.integers(0, 4, W).astype(np.uint8)
    conf = rng.uniform(0.5, 0.99, W)
    M = submodel.k2p_matrix(0.1, 3.0)
    S = submodel.pssm_evo(g, conf, M, cpg_factor=4.0)
    S0, S1 = submodel.split_pssms(g, conf, M, cpg_factor=4.0)
    q = rng.integers(0, 4, m).astype(np.uint8)
    # 1. Exact reduction to glocal_clip_window at alpha = 0 (with gaps and clipping)
    for clip in (1e15, 6.0, 12.0):
        got = sw.glocal_burst_window(S0, S1, conf, q, 6.0, 1.5, alpha=0.0, clip=clip)
        exp = sw.glocal_clip_window(S, q, 6.0, 1.5, clip=clip)
        assert abs(got - exp) < 1e-3
    # 2. Exact marginalization over ALL 2^m Markov error trajectories Z in {0,1}^m (ungapped, alpha = 0.7)
    alpha = 0.7
    got_b = sw.glocal_burst_window(S0[:m], S1[:m], conf[:m], q, 500.0, 500.0, alpha=alpha, clip=1e15)
    tot = 0.0
    c = np.minimum(conf[:m], model.C_MAX)
    for mask in range(1 << m):
        z = [(mask >> k) & 1 for k in range(m)]
        p = (1.0 - c[0]) if z[0] else c[0]
        sc = float(S1[0, q[0]] if z[0] else S0[0, q[0]])
        for k in range(1, m):
            ep, ei = 1.0 - c[k - 1], 1.0 - c[k]
            t11 = (1.0 - alpha) * ei + alpha * min(1.0, ei / ep)
            t01 = (1.0 - alpha) * ei + alpha * max(0.0, (ei - ep) / c[k - 1])
            tr = (t11 if z[k] else 1.0 - t11) if z[k - 1] else (t01 if z[k] else 1.0 - t01)
            p *= tr
            sc += float(S1[k, q[k]] if z[k] else S0[k, q[k]])
        tot += p * (2.0 ** sc)
    exp_b = np.log2(tot)
    assert abs(got_b - exp_b) < 1e-3


def test_sw_align_banded_matches_full_sw():
    rng = np.random.default_rng(99)
    g = rng.integers(0, 4, 300).astype(np.uint8)
    S = model.pssm_marginal(g, rng.uniform(0.6, 1.0, 300), 0.05)
    # Plant a 10-bp deletion inside a 120-bp query around diagonal d0=80
    q = np.concatenate([g[80:140], g[150:210]])
    q[15] = (q[15] + 1) % 4
    full = sw.sw_align(S, q, 8.0, 1.5)
    banded = sw.sw_align_banded(S, q, 8.0, 1.5, d0=80, bw=24)
    assert abs(banded[0] - full[0]) < 1e-3 and banded[1:] == full[1:]
    # Also check random short matrices with wide band match sw_align identically
    for seed in range(5):
        S2, q2 = rand_case(np.random.default_rng(500 + seed), W=40, m=20)
        f2 = sw.sw_align(S2, q2, 4.0, 1.0)
        b2 = sw.sw_align_banded(S2, q2, 4.0, 1.0, d0=10, bw=40)
        assert abs(b2[0] - f2[0]) < 1e-3 and b2[1:] == f2[1:]


def test_compact_trace_at_band_boundary():
    # A planted insertion requires horizontal traceback across multiple cells.
    reference = genome.encode("ACGTAGCTAGCATGCA")
    query = genome.encode("ACGTAGCTCCCAGCATGCA")
    scores = np.full((len(reference), 4), -6, dtype=np.float32)
    scores[np.arange(len(reference)), reference] = 3
    expected = (len(reference) * 3 - 2 - 3, 0, len(reference), 0, len(query))
    assert sw.sw_align(scores, query, 2., 1.) == expected
    assert sw.sw_align_banded(scores, query, 2., 1., -1, 2) == expected
    assert sw.sw_align_banded(scores, query, 2., 1., 100, 0) == (0., 0, 0, 0, 0)
