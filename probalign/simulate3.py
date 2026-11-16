"""Query simulator with correlated column errors, repeat/low-complexity origins, and power-law indels."""
import numpy as np
from scipy.special import ndtr
from .genome import revcomp
from .simulate import TRANSITION
from .regions import start_mask

KINDS = ("plain", "lowcomplex", "repeat")


def sample_true_bases_corr(seq, conf, rng, rho=0.8):
    """True bases with burst errors: wrong[i] = (Phi(z_i) >= conf[i]), z a stationary AR(1) with lag-1 corr rho.
    Marginally P(wrong[i]) = 1 - conf[i]. A wrong base is uniform over the 3 others."""
    seq = np.asarray(seq, dtype=np.uint8)
    n = len(seq)
    e = rng.standard_normal(n)
    z = np.empty(n)
    s = np.sqrt(1.0 - rho * rho)
    z[0] = e[0]
    for i in range(1, n):
        z[i] = rho * z[i - 1] + s * e[i]
    wrong = ndtr(z) >= np.asarray(conf, dtype=np.float64)
    out = seq.copy()
    idx = np.nonzero(wrong)[0]
    out[idx] = (seq[idx] + rng.integers(1, 4, size=len(idx))) % 4
    return out


def indel_length(rng, a=1.6, cap=20):
    """Truncated power law on 1..cap."""
    k = np.arange(1, cap + 1)
    p = k ** (-float(a))
    return int(rng.choice(k, p=p / p.sum()))


def evolve3(x, rng, mu=0.0, kappa=4.0, cpg_factor=1.0, indel=0.0, indel_a=1.6, indel_cap=20):
    """As simulate2.evolve but with power-law indel lengths (insertions and deletions each opened at indel/2 per base)."""
    n = len(x)
    out = []
    pts, ptv = mu * kappa / (kappa + 2.0), 2.0 * mu / (kappa + 2.0)
    i = 0
    while i < n:
        r = rng.random()
        if r < indel / 2:
            i += indel_length(rng, indel_a, indel_cap)
            continue
        if r < indel:
            out.extend(int(v) for v in rng.integers(0, 4, size=indel_length(rng, indel_a, indel_cap)))
        b = int(x[i])
        cpg = (b == 1 and i + 1 < n and x[i + 1] == 2) or (b == 2 and i > 0 and x[i - 1] == 1)
        a = min(pts * cpg_factor, 0.9) if cpg else pts
        u = rng.random()
        if u < a:
            b = int(TRANSITION[b])
        elif u < a + ptv:
            b = (int(TRANSITION[b]) + 1 + 2 * int(rng.integers(0, 2))) % 4
        out.append(b)
        i += 1
    return np.array(out, dtype=np.uint8)


def origin_tables(seq, w=24, k=14):
    """Per-position tables used to choose low-complexity and repeat origins (computed from the ML sequence only).
    'ent': dinucleotide entropy (bits) of the window [p, p+w); 'rep': True if the k-mer at p occurs at another
    position of the genome on either strand."""
    seq = np.asarray(seq, dtype=np.int64)
    L = len(seq)
    di = seq[:-1] * 4 + seq[1:]
    ent = np.zeros(L - w + 1)
    n = w - 1
    for d in range(16):
        c = np.concatenate([[0], np.cumsum(di == d)])
        cnt = (c[n:] - c[:-n])[:L - w + 1].astype(np.float64)
        p = cnt / n
        ent -= np.where(cnt > 0, p * np.log2(np.where(cnt > 0, p, 1.0)), 0.0)
    pw = 4 ** np.arange(k - 1, -1, -1)
    win = np.lib.stride_tricks.sliding_window_view(seq, k)
    fwd = win @ pw
    rc = (3 - win[:, ::-1]) @ pw
    keys, counts = np.unique(np.concatenate([fwd, rc]), return_counts=True)
    cf = counts[np.searchsorted(keys, fwd)]
    pal = fwd == rc  # a palindromic k-mer counts itself twice
    rep = np.zeros(L, dtype=bool)
    rep[:len(fwd)] = (cf - pal) >= 2
    return {"ent": ent, "rep": rep, "w": w, "k": k}


def kind_starts(tables, length, allowed, lc_q=0.10, rep_q=0.90):
    """Candidate origin starts per class among `allowed` starts (boolean mask over positions, already restricted to
    starts whose segment fits): lowcomplex = lowest lc_q fraction by minimum window entropy inside the segment;
    repeat = highest (1 - rep_q) fraction by number of repeated k-mers inside the segment (and at least one)."""
    L = len(tables["rep"])
    w, k = tables["w"], tables["k"]
    idx = np.nonzero(allowed)[0]
    span = max(1, length - w + 1)
    # mn[p] = min(ent[p : p+span])
    ev = np.lib.stride_tricks.sliding_window_view(np.concatenate([tables["ent"], np.full(span, np.inf)]), span).min(axis=1)
    mn = ev[:L]
    c = np.concatenate([[0], np.cumsum(tables["rep"])])
    nk = max(1, length - k + 1)
    hi = np.minimum(np.arange(L) + nk, L)
    rc = (c[hi] - c[np.arange(L)]).astype(np.float64)
    lc_thr = np.quantile(mn[idx], lc_q)
    rep_thr = max(np.quantile(rc[idx], rep_q), 1.0)
    return {"plain": idx, "lowcomplex": idx[mn[idx] <= lc_thr], "repeat": idx[rc[idx] >= rep_thr]}


def simulate_queries3(seq, conf, n, length, rng, intervals, tables=None, mu=0.0, kappa=4.0, cpg_factor=6.0,
                      indel=0.0, rho=0.8, indel_a=1.6, kind_probs=(0.6, 0.2, 0.2), min_len=12):
    """n queries with origins inside `intervals` ((k, 2) array). Returns queries, start, end, strand, kind."""
    tables = tables if tables is not None else origin_tables(seq)
    ks = kind_starts(tables, length, start_mask(intervals, length, len(seq)))
    cap = max(1, min(20, length // 4))
    qs, st, en, sd, kd = [], [], [], [], []
    while len(qs) < n:
        kind = int(rng.choice(3, p=kind_probs))
        pool = ks[KINDS[kind]]
        if len(pool) == 0:
            kind, pool = 0, ks["plain"]
        s = int(pool[rng.integers(len(pool))])
        x = sample_true_bases_corr(seq[s:s + length], conf[s:s + length], rng, rho)
        q = evolve3(x, rng, mu, kappa, cpg_factor, indel, indel_a, cap)
        if len(q) < min_len:
            continue
        strand = 1 if rng.random() < 0.5 else -1
        qs.append(q if strand == 1 else revcomp(q))
        st.append(s)
        en.append(s + length)
        sd.append(strand)
        kd.append(kind)
    return {"queries": qs, "start": np.array(st), "end": np.array(en), "strand": np.array(sd, dtype=np.int8),
            "kind": np.array(kd, dtype=np.int8)}
