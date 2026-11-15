import itertools
import numpy as np, pytest
from probalign import genome, model, sw
from probalign.index import build_index, parse_pattern, seed_hits, shape_family, shape_mask, lookup
from probalign.search import Searcher, find_hsps


def brute_index(seq, conf, shapes, tau_abs, rho_rel, force_ml, wild_gain=1.05):
    """Independent slow implementation of the index definition -> set of (combined key, i)."""
    pm = np.minimum(conf, model.C_MAX)
    L = len(seq)
    out = set()
    k = len(shapes[0])
    for i in range(L):
        masses = [(float(np.prod([pm[i + o] for o in sh])), f) for f, sh in enumerate(shapes) if i + sh[-1] < L]
        if not masses:
            continue
        m0 = [m for m, f in masses if f == 0]
        best_m, best_f = max(masses, key=lambda t: (t[0], -t[1]))
        if m0 and best_m <= m0[0] * wild_gain:
            best_f = 0
        pat = list(shapes[best_f])
        prefix = shape_mask(pat) << (2 * k)
        words = {}
        for w in itertools.product(range(4), repeat=k):
            p = 1.0
            for j, b in enumerate(w):
                gg = i + pat[j]
                p *= pm[gg] if b == seq[gg] else (1 - pm[gg]) / 3
            words[w] = p
        pmax = max(words.values())
        thr = max(tau_abs, rho_rel * pmax * (1 - 1e-12))
        sel = {w for w, p in words.items() if p >= thr}
        if force_ml:
            sel.add(tuple(int(seq[i + o]) for o in pat))
        for w in sel:
            key = 0
            for b in w:
                key = key * 4 + b
            out.add((prefix | key, i))
    return out


def index_as_set(ix):
    return {(int(ix.ukeys[u]), int(p)) for u in range(len(ix.ukeys)) for p in ix.pos[ix.starts[u]:ix.starts[u + 1]]}


def test_parse_pattern_and_family():
    assert parse_pattern(3).tolist() == [0, 1, 2]
    assert parse_pattern("1101").tolist() == [0, 1, 3]
    with pytest.raises(ValueError):
        parse_pattern("011")
    fam = shape_family(4, 2)
    assert len(fam) == 1 + 3 + 6 and fam[0].tolist() == [0, 1, 2, 3]
    assert all(s[0] == 0 and len(set(s.tolist())) == 4 for s in fam)
    assert len({shape_mask(s) for s in fam}) == len(fam)
    assert shape_mask([0, 1, 3]) == 0b1011


@pytest.mark.parametrize("pattern,g,tau,rho,force", [
    (4, 0, 0.0, 1.0, True), (4, 0, 0.3, 0.0, False), (4, 0, 0.3, 0.0, True), (4, 0, 0.0, 0.2, True),
    ("11011", 0, 0.1, 0.0, False), (5, 0, 0.02, 0.5, True),
    (4, 1, 0.0, 1.0, True), (4, 2, 0.0, 1.0, True), (5, 2, 0.1, 0.0, True), (4, 3, 0.2, 0.0, False)])
def test_index_matches_bruteforce(pattern, g, tau, rho, force):
    seq, conf = genome.load_genome()
    lo = 3000
    s, c = seq[lo:lo + 150], conf[lo:lo + 150]
    ix = build_index(s, c, pattern, g, tau, rho, force)
    got = index_as_set(ix)
    assert len(got) == ix.n_entries  # no duplicates
    assert got == brute_index(s, c, [sh.tolist() for sh in ix.shapes], tau, rho, force)
    if g > 0:
        assert len({k >> (2 * ix.k) for k, _ in got}) > 1  # several shapes actually used


def test_explicit_family_matches_bruteforce():
    seq, conf = genome.load_genome()
    s, c = seq[3000:3150], conf[3000:3150]
    fam = ["1111", "11011", "101011", "110101"]
    ix = build_index(s, c, family=fam, tau_abs=0.2, rho_rel=0.0)
    got = index_as_set(ix)
    assert got == brute_index(s, c, [sh.tolist() for sh in ix.shapes], 0.2, 0.0, True)
    assert len({k >> 8 for k, _ in got}) == 4


def test_ml_index_is_one_word_per_window():
    seq, conf = genome.load_genome()
    ix = build_index(seq[:5000], conf[:5000], 8)
    assert ix.n_entries == ix.n_windows == 5000 - 7 and ix.expansion == 1.0
    ix2 = build_index(seq[:5000], conf[:5000], 8, tau_abs=0.05, rho_rel=0.0)
    assert ix2.n_entries > ix.n_entries
    ix3 = build_index(seq[:5000], conf[:5000], 8, g=2)  # adaptive: still one entry per window
    assert ix3.n_entries == 5000 - 7
    u = ix3.shape_usage()
    assert abs(sum(u.values()) - 1) < 1e-9 and u[0] < 1 and u[2] > 0


def test_adaptive_seed_skips_uncertain_position():
    rng = np.random.default_rng(0)
    g = rng.integers(0, 4, 300).astype(np.uint8)
    conf = np.full(300, 0.99)
    conf[150] = 0.4
    q = g[140:165].copy()
    q[10] = (q[10] + 1) % 4  # query differs exactly at the uncertain column
    ml = build_index(g, conf, 8)
    ad = build_index(g, conf, 8, g=1)
    def on_diag(ix):
        h = seed_hits(q, ix)
        return {int(j) for j, i in h if i - j == 140}
    assert on_diag(ml) == {0, 1, 2, 11, 12, 13, 14, 15, 16, 17}
    assert on_diag(ad) >= {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16}  # windows spanning col 150 now hit


def test_seed_hits_bruteforce():
    seq, conf = genome.load_genome()
    s, c = seq[:4000], conf[:4000]
    ix = build_index(s, c, "1101011", 0, 0.0, 1.0)
    q = s[1000:1040]
    got = {tuple(x) for x in seed_hits(q, ix).tolist()}
    pat = ix.shapes[0]
    exp = {(j, i) for j in range(len(q) - 6) for i in range(len(s) - 6) if (q[j + pat] == s[i + pat]).all()}
    assert got == exp and all((j, 1000 + j) in got for j in range(34))
    assert lookup(np.array([1, 5, 9]), 5) == 1 and lookup(np.array([1, 5, 9]), 6) == -1 and lookup(np.array([1, 5, 9]), 10) == -1


def _hsps(S, q, ix, xdrop, t_u, L):
    out = np.zeros((100, 4))
    de = np.zeros(L + len(q) + 1, dtype=np.int32)
    tch = np.zeros(1000, dtype=np.int64)
    n, nh, ne = find_hsps(S, q, ix.shapes, ix.spans, ix.prefixes, ix.ukeys, ix.starts, ix.pos, xdrop, t_u, de, tch, out)
    assert (de == 0).all()
    return out[:n]


@pytest.mark.parametrize("g", [0, 2])
def test_find_hsps_large_xdrop_is_best_segment_through_seed(g):
    rng = np.random.default_rng(0)
    gen = rng.integers(0, 4, 400).astype(np.uint8)
    conf = rng.uniform(0.5, 1.0, 400)
    S = model.pssm_marginal(gen, conf, 0.05)
    q = gen[150:210].copy()
    q[5] = (q[5] + 1) % 4
    q[40] = (q[40] + 2) % 4
    ix = build_index(gen, conf, 8, g=g)
    rows = _hsps(S, q, ix, 1e9, 0.0, 400)
    row = rows[rows[:, 1] == 150]
    assert len(row) == 1  # one extension per diagonal
    diag_scores = S[np.arange(150, 210), q].astype(np.float64)
    cs = np.concatenate([[0], np.cumsum(diag_scores)])
    best = max(cs[b] - cs[a] for a in range(61) for b in range(a + 1, 61))
    assert abs(row[0, 0] - best) < 1e-3
    assert abs((cs[int(row[0, 3])] - cs[int(row[0, 2])]) - best) < 1e-3
    assert len(_hsps(S, q, ix, 1e9, best + 1, 400)) == 0  # threshold filters


@pytest.fixture(scope="module")
def small():
    seq, conf = genome.load_genome()
    seq, conf = seq[:40000], conf[:40000]
    S = model.pssm_marginal(seq, conf, 0.05)
    return seq, conf, S


@pytest.mark.parametrize("g", [0, 2])
def test_search_recovers_planted_and_never_beats_oracle(small, g):
    seq, conf, S = small
    ix = build_index(seq, conf, 9, g=g, tau_abs=0.05, rho_rel=0.0, force_ml=True)
    se = Searcher(S, ix, min_score=15.0)
    rng = np.random.default_rng(1)
    qs, truth = [], []
    for t in range(30):
        s = int(rng.integers(0, 40000 - 80))
        x = seq[s:s + 80].copy()
        for p in rng.integers(0, 80, 4):
            x[p] = (x[p] + 1) % 4
        if t % 3 == 0:
            x = np.concatenate([x[:40], x[42:]])  # deletion
        strand = 1 if t % 2 else -1
        qs.append(x if strand == 1 else genome.revcomp(x))
        truth.append((s, strand))
    oracle = sw.exhaustive_search(S, qs, se.go, se.ge, [15.0] * 30)
    found = 0
    for q, (s, strand), oh in zip(qs, truth, oracle):
        h, info = se.search(q, return_info=True)
        assert info["seed_hits"] >= info["extensions"] >= info["hsps"]
        if len(h):
            assert h[0]["score"] <= oh[0]["score"] + 1e-3  # heuristic cannot beat exhaustive
            if h[0]["strand"] == strand and abs(h[0]["gstart"] - s) < 10:
                found += 1
                assert abs(h[0]["score"] - oh[0]["score"]) < 1e-3
    assert found >= 28


def test_search_random_queries_give_no_strong_hits(small):
    seq, conf, S = small
    se = Searcher(S, build_index(seq, conf, 9), min_score=30.0)
    rng = np.random.default_rng(2)
    assert sum(len(se.search(rng.integers(0, 4, 80).astype(np.uint8))) for _ in range(50)) == 0
    assert len(se.search(np.zeros(5, dtype=np.uint8))) == 0  # shorter than the seed


def test_glocal_rescoring_reorders_but_keeps_local_evalues(small):
    seq, conf, S = small
    from probalign.stats import KAStats
    st = KAStats(0.6, 0.03, 2 * len(seq), 17.0)
    ix = build_index(seq, conf, 7, g=1)
    base = Searcher(S, ix, min_score=12.0, stats=st)
    glo = Searcher(S, ix, min_score=12.0, stats=st, rescore="glocal", rescore_top=5)
    q = seq[5000:5060].copy()
    q[3] = (q[3] + 1) % 4
    hb = base.search(q)
    hg, info = glo.search(q, return_info=True)
    assert len(hg) == min(5, len(hb)) and (np.diff(hg["score"]) <= 1e-9).all()
    assert (hg[0]["gstart"], hg[0]["gend"]) == (hb[0]["gstart"], hb[0]["gend"])  # true locus still first
    assert hg[0]["evalue"] == hb[0]["evalue"]  # E-value from the local score
    assert hg[0]["score"] <= hb[0]["score"] + 1e-3  # glocal <= local
    assert np.isclose(info["local_scores"][0], hb[0]["score"])
    if len(hg) > 1:  # partial chance hits are pushed down
        assert hg[1]["score"] < hb[1]["score"]


def test_margin_bonus_only_changes_top_score(small):
    seq, conf, S = small
    ix = build_index(seq, conf, 7, g=1)
    a = Searcher(S, ix, min_score=12.0, rescore="glocal")
    b = Searcher(S, ix, min_score=12.0, rescore="glocal", margin_w=0.5, margin_cap=15.0)
    q = seq[9000:9040].copy()
    ha, hb = a.search(q), b.search(q)
    assert len(ha) == len(hb) and (ha["gstart"] == hb["gstart"]).all()
    assert np.allclose(ha["score"][1:], hb["score"][1:])
    ru = ha["score"][1] if len(ha) > 1 else ha["score"][0] - 15.0
    assert np.isclose(hb["score"][0], ha["score"][0] + 0.5 * min(ha["score"][0] - ru, 15.0))
    assert hb["score"][0] >= ha["score"][0]


def test_prune_frac_keeps_best_hit_and_reduces_work(small):
    seq, conf, S = small
    ix = build_index(seq, conf, 7, g=1)
    a = Searcher(S, ix, min_score=12.0, t_ungapped=10.0)
    b = Searcher(S, ix, min_score=12.0, t_ungapped=10.0, prune_frac=0.3)
    q = seq[15000:15150].copy()
    q[20] = (q[20] + 1) % 4
    (ha, ia), (hb, ib) = a.search(q, return_info=True), b.search(q, return_info=True)
    assert (hb[0]["gstart"], hb[0]["gend"], hb[0]["score"]) == (ha[0]["gstart"], ha[0]["gend"], ha[0]["score"])
    assert ib["gapped"] < ia["gapped"] and len(hb) <= len(ha)
