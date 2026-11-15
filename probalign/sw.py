"""Affine-gap (Gotoh) local, Forward, and glocal alignment against a PSSM."""
import numpy as np
from numba import njit, prange
from .genome import revcomp
from .evaluate import HIT_DTYPE

NEG = np.float32(-1e30)


@njit(cache=True)
def sw_scan(S, q, go, ge):
    """colmax[i] = best score of a local alignment ending at genome position i."""
    L, m = S.shape[0], len(q)
    H = np.zeros(m + 1, dtype=np.float32)
    E = np.full(m + 1, NEG, dtype=np.float32)
    out = np.zeros(L, dtype=np.float32)
    goe = np.float32(go + ge)
    ge = np.float32(ge)
    for i in range(L):
        diag = np.float32(0.0)  # H[i-1][j-1]
        F = NEG
        best = np.float32(0.0)
        for j in range(1, m + 1):
            e = max(H[j] - goe, E[j] - ge)  # H[j] is still H[i-1][j]
            F = max(H[j - 1] - goe, F - ge)  # H[j-1] is already H[i][j-1]
            h = diag + S[i, q[j - 1]]
            if e > h:
                h = e
            if F > h:
                h = F
            if h < 0:
                h = np.float32(0.0)
            diag = H[j]
            H[j] = h
            E[j] = e
            if h > best:
                best = h
        out[i] = best
    return out


@njit(cache=True)
def _peaks(colmax, thr, sep, cap, ps, pe):
    """Streaming non-max suppression: peaks >= thr, at least `sep` apart. Keeps the `cap` best.
    Writes scores to ps, end positions to pe; returns count."""
    n = 0
    cur_s = np.float32(-1.0)
    cur_p = -1
    L = len(colmax)
    for i in range(L + 1):
        v = colmax[i] if i < L else np.float32(-1.0)
        if cur_p >= 0 and (i == L or i - cur_p > sep):
            if n < cap:
                ps[n] = cur_s
                pe[n] = cur_p
                n += 1
            else:
                k = np.argmin(ps[:cap])
                if cur_s > ps[k]:
                    ps[k] = cur_s
                    pe[k] = cur_p
            cur_p = -1
            cur_s = np.float32(-1.0)
        if i < L and v >= thr and v > cur_s:
            cur_s = v
            cur_p = i
    return n


@njit(parallel=True, cache=True)
def sw_scan_batch(S, qcat, off, go, ge, thr, cap):
    """Scan many queries in parallel. Returns (scores[nq,cap], ends[nq,cap], counts[nq])."""
    nq = len(off) - 1
    ps = np.zeros((nq, cap), dtype=np.float32)
    pe = np.zeros((nq, cap), dtype=np.int64)
    cnt = np.zeros(nq, dtype=np.int64)
    for k in prange(nq):
        q = qcat[off[k]:off[k + 1]]
        cm = sw_scan(S, q, go, ge)
        cnt[k] = _peaks(cm, thr[k], len(q), cap, ps[k], pe[k])
    return ps, pe, cnt


@njit(cache=True)
def sw_align(S, q, go, ge):
    """Full local alignment with traceback inside window S (W x 4).
    Returns (score, gstart, gend, qstart, qend), half-open, window coordinates."""
    W, m = S.shape[0], len(q)
    H = np.zeros((W + 1, m + 1), dtype=np.float32)
    E = np.full((W + 1, m + 1), NEG, dtype=np.float32)
    F = np.full((W + 1, m + 1), NEG, dtype=np.float32)
    pH = np.zeros((W + 1, m + 1), dtype=np.uint8)  # 0 stop, 1 diag, 2 E, 3 F
    pE = np.zeros((W + 1, m + 1), dtype=np.uint8)  # 1 = extend
    pF = np.zeros((W + 1, m + 1), dtype=np.uint8)
    goe = np.float32(go + ge)
    ge = np.float32(ge)
    best = np.float32(0.0)
    bi = 0
    bj = 0
    for i in range(1, W + 1):
        for j in range(1, m + 1):
            a = H[i - 1, j] - goe
            b = E[i - 1, j] - ge
            if b > a:
                E[i, j] = b
                pE[i, j] = 1
            else:
                E[i, j] = a
            a = H[i, j - 1] - goe
            b = F[i, j - 1] - ge
            if b > a:
                F[i, j] = b
                pF[i, j] = 1
            else:
                F[i, j] = a
            h = H[i - 1, j - 1] + S[i - 1, q[j - 1]]
            p = 1
            if E[i, j] > h:
                h = E[i, j]
                p = 2
            if F[i, j] > h:
                h = F[i, j]
                p = 3
            if h <= 0:
                h = np.float32(0.0)
                p = 0
            H[i, j] = h
            pH[i, j] = p
            if h > best:
                best = h
                bi = i
                bj = j
    i, j, state = bi, bj, 0
    while i > 0 and j > 0:
        if state == 0:
            p = pH[i, j]
            if p == 0:
                break
            if p == 1:
                i -= 1
                j -= 1
            else:
                state = p - 1  # 1 = in E, 2 = in F
        elif state == 1:
            if pE[i, j] == 0:
                state = 0
            i -= 1
        else:
            if pF[i, j] == 0:
                state = 0
            j -= 1
    return best, i, bi, j, bj


@njit(cache=True)
def _dedupe_keep(gs, ge, strand, frac):
    """Greedy pass over hits already sorted by score (desc): indices of the hits to keep."""
    n = len(gs)
    keep = np.empty(n, dtype=np.int64)
    nk = 0
    for i in range(n):
        ok = True
        for t in range(nk):
            k = keep[t]
            if strand[k] == strand[i]:
                ov = min(ge[k], ge[i]) - max(gs[k], gs[i])
                if ov > frac * min(ge[k] - gs[k], ge[i] - gs[i]):
                    ok = False
                    break
        if ok:
            keep[nk] = i
            nk += 1
    return keep[:nk]


def dedupe(hits, frac=0.5):
    """Sort by score (desc); drop hits overlapping a better same-strand hit by > frac of the shorter."""
    if len(hits) == 0:
        return hits
    hits = hits[np.argsort(-hits["score"], kind="stable")]
    keep = _dedupe_keep(np.ascontiguousarray(hits["gstart"]), np.ascontiguousarray(hits["gend"]),
                        np.ascontiguousarray(hits["strand"]), frac)
    return hits[keep]


def window_for_end(end, m, L):
    """Genome window guaranteed to contain an alignment ending at `end` (inclusive)."""
    return max(0, end + 1 - (m + m // 2 + 20)), min(L, end + 1)


def exhaustive_search(S, queries, go, ge, min_scores, cap=64):
    """Oracle: optimal local alignments of each query (both strands) against the whole PSSM.
    Returns a list of HIT_DTYPE arrays (evalue = nan), sorted by score. For strand -1 the
    query coordinates refer to the reverse-complemented query."""
    L = S.shape[0]
    both = []
    for q in queries:
        both.append(np.ascontiguousarray(q))
        both.append(revcomp(q))
    qcat = np.concatenate(both)
    off = np.concatenate([[0], np.cumsum([len(x) for x in both])]).astype(np.int64)
    thr = np.repeat(np.asarray(min_scores, dtype=np.float32), 2)
    ps, pe, cnt = sw_scan_batch(S, qcat, off, go, ge, thr, cap)
    out = []
    for qi in range(len(queries)):
        hs = []
        for s in (0, 1):
            k = 2 * qi + s
            q = both[k]
            for t in range(min(cnt[k], cap)):
                a, b = window_for_end(int(pe[k, t]), len(q), L)
                sc, g0, g1, q0, q1 = sw_align(S[a:b], q, go, ge)
                hs.append((a + g0, a + g1, q0, q1, 1 if s == 0 else -1, float(sc), np.nan))
        out.append(dedupe(np.array(hs, dtype=HIT_DTYPE)))
    return out


@njit(cache=True)
def forward_window(S, q, go, ge):
    """Forward log-odds (bits): log2 of the sum, over ALL local alignments of q inside window S,
    of 2^(alignment score), with the same affine gap costs as the Viterbi aligner.
    Always >= the Viterbi score of sw_align on the same window."""
    W, m = S.shape[0], len(q)
    d = 2.0 ** (-(go + ge))
    e = 2.0 ** (-ge)
    Mp = np.zeros(m + 1)
    Xp = np.zeros(m + 1)
    Yp = np.zeros(m + 1)
    Mc = np.zeros(m + 1)
    Xc = np.zeros(m + 1)
    Yc = np.zeros(m + 1)
    total = 0.0
    for i in range(1, W + 1):
        Mc[0] = 0.0
        Xc[0] = 0.0
        Yc[0] = 0.0
        for j in range(1, m + 1):
            o = 2.0 ** S[i - 1, q[j - 1]]
            Mc[j] = o * (1.0 + Mp[j - 1] + Xp[j - 1] + Yp[j - 1])
            Xc[j] = d * (Mp[j] + Yp[j]) + e * Xp[j]  # genome base against a gap
            Yc[j] = d * (Mc[j - 1] + Xc[j - 1]) + e * Yc[j - 1]  # query base against a gap
            total += Mc[j]
        Mp, Mc = Mc, Mp
        Xp, Xc = Xc, Xp
        Yp, Yc = Yc, Yp
    return np.log2(total) if total > 0 else -1e30


@njit(cache=True)
def glocal_window(S, q, go, ge):
    """Best score of an alignment that uses the WHOLE query (query-global) and any part of the
    genome window (genome-local). Models a query known to be entirely homologous."""
    W, m = S.shape[0], len(q)
    goe = np.float32(go + ge)
    ge = np.float32(ge)
    H = np.empty(m + 1, dtype=np.float32)
    E = np.full(m + 1, NEG, dtype=np.float32)
    H[0] = 0.0
    for j in range(1, m + 1):  # leading query bases against gaps
        H[j] = -goe - ge * (j - 1)
    best = H[m]
    for i in range(W):
        diag = H[0]
        H[0] = 0.0
        F = NEG
        for j in range(1, m + 1):
            e = max(H[j] - goe, E[j] - ge)
            F = max(H[j - 1] - goe, F - ge)
            h = diag + S[i, q[j - 1]]
            if e > h:
                h = e
            if F > h:
                h = F
            diag = H[j]
            H[j] = h
            E[j] = e
        if H[m] > best:
            best = H[m]
    return best


@njit(cache=True)
def glocal_scan(S, q, go, ge):
    """out[i] = best score of a query-global alignment ending at genome position i (exhaustive glocal)."""
    L, m = S.shape[0], len(q)
    goe = np.float32(go + ge)
    ge = np.float32(ge)
    H = np.empty(m + 1, dtype=np.float32)
    E = np.full(m + 1, NEG, dtype=np.float32)
    H[0] = 0.0
    for j in range(1, m + 1):
        H[j] = -goe - ge * (j - 1)
    out = np.empty(L, dtype=np.float32)
    for i in range(L):
        diag = H[0]
        F = NEG
        for j in range(1, m + 1):
            e = max(H[j] - goe, E[j] - ge)
            F = max(H[j - 1] - goe, F - ge)
            h = diag + S[i, q[j - 1]]
            if e > h:
                h = e
            if F > h:
                h = F
            diag = H[j]
            H[j] = h
            E[j] = e
        out[i] = H[m]
    return out


@njit(parallel=True, cache=True)
def glocal_scan_top2(S, qcat, off, go, ge):
    """For each query: (best score, end position, best score at least len(q) away = runner-up)."""
    nq = len(off) - 1
    res = np.zeros((nq, 3), dtype=np.float64)
    for k in prange(nq):
        q = qcat[off[k]:off[k + 1]]
        cm = glocal_scan(S, q, go, ge)
        b = np.argmax(cm)
        m = len(q)
        second = -1e30
        for i in range(len(cm)):
            if abs(i - b) > m and cm[i] > second:
                second = cm[i]
        res[k, 0] = cm[b]
        res[k, 1] = b
        res[k, 2] = second
    return res
