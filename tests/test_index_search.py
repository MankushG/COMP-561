import itertools
import numpy as np, pytest
from probalign import genome, model, sw
from probalign.index import build_index, parse_pattern, seed_hits
from probalign.search import Searcher, find_hsps


def brute_index(seq, conf, pattern, tau_abs, rho_rel, force_ml):
    c = np.minimum(conf, model.C_MAX)
    k = len(pattern)
    out = set()
    for i in range(len(seq) - pattern[-1]):
        words = {}
        for w in itertools.product(range(4), repeat=k):
            p = 1.0
            for j, b in enumerate(w):
                g = i + pattern[j]
                p *= c[g] if b == seq[g] else (1 - c[g]) / 3
            words[w] = p
        pmax = max(words.values())
        thr = max(tau_abs, rho_rel * pmax * (1 - 1e-12))
        sel = {w for w, p in words.items() if p >= thr}
        if force_ml:
            sel.add(tuple(int(seq[i + o]) for o in pattern))
        for w in sel:
            key = 0
            for b in w:
                key = key * 4 + b
            out.add((key, i))
    return out


def index_as_set(ix):
    return {(key, int(p)) for key in range(len(ix.offs) - 1) for p in ix.pos[ix.offs[key]:ix.offs[key + 1]]}


def test_parse_pattern():
    assert parse_pattern(3).tolist() == [0, 1, 2]
    assert parse_pattern("1101").tolist() == [0, 1, 3]
    with pytest.raises(ValueError):
        parse_pattern("011")


@pytest.mark.parametrize("pattern,tau,rho,force", [
    (4, 0.0, 1.0, True), (4, 0.3, 0.0, False), (4, 0.3, 0.0, True), (4, 0.0, 0.2, True),
    ("11011", 0.1, 0.0, False), (5, 0.02, 0.5, True)])
def test_index_matches_bruteforce(pattern, tau, rho, force):
    seq, conf = genome.load_genome()
    lo = 3000
    s, c = seq[lo:lo + 150], conf[lo:lo + 150]
    ix = build_index(s, c, pattern, tau, rho, force)
    got = index_as_set(ix)
    assert len(got) == ix.n_entries  # no duplicates
    assert got == brute_index(s, c, parse_pattern(pattern), tau, rho, force)


def test_ml_index_is_one_word_per_window():
    seq, conf = genome.load_genome()
    ix = build_index(seq[:5000], conf[:5000], 8)
    assert ix.n_entries == ix.n_windows == 5000 - 7 and ix.expansion == 1.0
    ix2 = build_index(seq[:5000], conf[:5000], 8, tau_abs=0.05, rho_rel=0.0)
    assert ix2.n_entries > ix.n_entries


def test_seed_hits_bruteforce():
    seq, conf = genome.load_genome()
    s, c = seq[:4000], conf[:4000]
    ix = build_index(s, c, "1101011", 0.0, 1.0)
    q = s[1000:1040]
    got = {tuple(x) for x in seed_hits(q, ix.offs, ix.pos, ix.pattern).tolist()}
    pat = ix.pattern
    exp = {(j, i) for j in range(len(q) - 6) for i in range(len(s) - 6) if (q[j + pat] == s[i + pat]).all()}
    assert got == exp and all((j, 1000 + j) in got for j in range(34))


def test_find_hsps_large_xdrop_is_best_segment_through_seed():
    rng = np.random.default_rng(0)
    g = rng.integers(0, 4, 400).astype(np.uint8)
    conf = rng.uniform(0.5, 1.0, 400)
    S = model.pssm_marginal(g, conf, 0.05)
    q = g[150:210].copy()
    q[5] = (q[5] + 1) % 4
    q[40] = (q[40] + 2) % 4
    ix = build_index(g, conf, 8)
    out = np.zeros((100, 4))
    de = np.zeros(400 + 61, dtype=np.int32)
    tch = np.zeros(1000, dtype=np.int64)
    n, nh, ne = find_hsps(S, q, ix.offs, ix.pos, ix.pattern, 1e9, 0.0, de, tch, out)
    assert (de == 0).all()
    row = out[:n][out[:n, 1] == 150]
    assert len(row) == 1  # one extension per diagonal
    diag_scores = S[np.arange(150, 210), q].astype(np.float64)
    cs = np.concatenate([[0], np.cumsum(diag_scores)])
    best = max(cs[b] - cs[a] for a in range(61) for b in range(a + 1, 61))
    assert abs(row[0, 0] - best) < 1e-3
    assert abs((cs[int(row[0, 3])] - cs[int(row[0, 2])]) - best) < 1e-3
    # threshold filters
    n2, _, _ = find_hsps(S, q, ix.offs, ix.pos, ix.pattern, 1e9, best + 1, de, tch, out)
    assert n2 == 0


@pytest.fixture(scope="module")
def small():
    seq, conf = genome.load_genome()
    seq, conf = seq[:40000], conf[:40000]
    S = model.pssm_marginal(seq, conf, 0.05)
    return seq, conf, S


def test_search_recovers_planted_and_never_beats_oracle(small):
    seq, conf, S = small
    ix = build_index(seq, conf, 9, tau_abs=0.05, rho_rel=0.0, force_ml=True)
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
