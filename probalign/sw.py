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
def sw_align_banded(S, q, go, ge, d0, bw):
    """Diagonal-banded local Gotoh alignment around diagonal d0 = g - q with half-width bw.
    Exact for any optimal local alignment whose cells satisfy |(i - j) - d0| <= bw;
    uses compact O(W * bw) memory for speed on longer queries."""
    W, m = S.shape[0], len(q)
    B = 2 * bw + 3  # index k = (j - (i - d0)) + bw + 1 in [1 .. 2*bw + 1]; 0 and B-1 are sentinels
    H = np.zeros((W + 1, B), dtype=np.float32)
    E = np.full((W + 1, B), NEG, dtype=np.float32)
    F = np.full((W + 1, B), NEG, dtype=np.float32)
    pH = np.zeros((W + 1, B), dtype=np.uint8)
    pE = np.zeros((W + 1, B), dtype=np.uint8)
    pF = np.zeros((W + 1, B), dtype=np.uint8)
    goe = np.float32(go + ge)
    gef = np.float32(ge)
    best = np.float32(0.0)
    bi = 0
    bj = 0
    for i in range(1, W + 1):
        jlo = i - d0 - bw
        if jlo < 1:
            jlo = 1
        jhi = i - d0 + bw
        if jhi > m:
            jhi = m
        for j in range(jlo, jhi + 1):
            k = j - (i - d0) + bw + 1
            # Up cell (i-1, j) has offset k + 1 in row i-1; Left cell (i, j-1) has offset k - 1 in row i;
            # Diag cell (i-1, j-1) has offset k in row i-1.
            a = H[i - 1, k + 1] - goe
            b = E[i - 1, k + 1] - gef
            if b > a:
                E[i, k] = b
                pE[i, k] = 1
            else:
                E[i, k] = a
            a = H[i, k - 1] - goe
            b = F[i, k - 1] - gef
            if b > a:
                F[i, k] = b
                pF[i, k] = 1
            else:
                F[i, k] = a
            h = H[i - 1, k] + S[i - 1, q[j - 1]]
            p = 1
            if E[i, k] > h:
                h = E[i, k]
                p = 2
            if F[i, k] > h:
                h = F[i, k]
                p = 3
            if h <= 0:
                h = np.float32(0.0)
                p = 0
            H[i, k] = h
            pH[i, k] = p
            if h > best:
                best = h
                bi = i
                bj = j
    i, j, state = bi, bj, 0
    while i > 0 and j > 0:
        k = j - (i - d0) + bw + 1
        if k <= 0 or k >= B - 1:
            break
        if state == 0:
            p = pH[i, k]
            if p == 0:
                break
            if p == 1:
                i -= 1
                j -= 1
            else:
                state = p - 1
        elif state == 1:
            if pE[i, k] == 0:
                state = 0
            i -= 1
        else:
            if pF[i, k] == 0:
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
def glocal_clip_window(S, q, go, ge, clip=1e15, go2=1e15, ge2=1e15):
    """Query-global alignment with optional soft-clipping of query ends (flat penalty `clip` bits per clipped end)
    and optional two-piece concave affine gaps: cost(k) = min(go + k*ge, go2 + k*ge2).
    Reduces to glocal_window when clip and go2 are large, and to local sw_align (for positive scores) when clip = 0."""
    W, m = S.shape[0], len(q)
    goe1 = np.float32(go + ge)
    ge1 = np.float32(ge)
    goe2 = np.float32(go2 + ge2)
    ge2f = np.float32(ge2)
    clipf = np.float32(clip)
    nclip = np.float32(-clip)
    H = np.empty(m + 1, dtype=np.float32)
    E1 = np.full(m + 1, NEG, dtype=np.float32)
    E2 = np.full(m + 1, NEG, dtype=np.float32)
    H[0] = np.float32(0.0)
    lead_m = NEG
    for j in range(1, m + 1):
        l1 = -goe1 - ge1 * (j - 1)
        l2 = -goe2 - ge2f * (j - 1)
        lead = l1 if l1 > l2 else l2
        if j == m:
            lead_m = lead
        H[j] = lead if lead > nclip else nclip
    best = lead_m
    for i in range(W):
        diag = np.float32(0.0)
        H[0] = np.float32(0.0)
        F1 = NEG
        F2 = NEG
        for j in range(1, m + 1):
            e1 = max(H[j] - goe1, E1[j] - ge1)
            e2 = max(H[j] - goe2, E2[j] - ge2f)
            F1 = max(H[j - 1] - goe1, F1 - ge1)
            F2 = max(H[j - 1] - goe2, F2 - ge2f)
            h_align = diag + S[i, q[j - 1]]
            if e1 > h_align:
                h_align = e1
            if e2 > h_align:
                h_align = e2
            if F1 > h_align:
                h_align = F1
            if F2 > h_align:
                h_align = F2
            if j < m:
                sc = h_align - clipf
                if sc > best:
                    best = sc
            else:
                if h_align > best:
                    best = h_align
            diag = H[j]
            H[j] = h_align if h_align > nclip else nclip
            E1[j] = e1
            E2[j] = e2
    return best


@njit(cache=True)
def glocal_clip1_window(S, q, go, ge, clip=1e15, go2=1e15, ge2=1e15):
    """One-sided soft-clipped glocal alignment with optional two-piece concave affine gaps:
    at most ONE query end may be clipped (j0 == 0 or j1 == m), preventing short internal
    low-complexity patches from clipping both ends of a long query."""
    W, m = S.shape[0], len(q)
    goe1 = np.float32(go + ge)
    ge1 = np.float32(ge)
    goe2 = np.float32(go2 + ge2)
    ge2f = np.float32(ge2)
    clipf = np.float32(clip)
    nclip = np.float32(-clip)
    # Pass A: anchored at j=0 (no left clip), optional right clip (-clip for j < m)
    H = np.empty(m + 1, dtype=np.float32)
    E1 = np.full(m + 1, NEG, dtype=np.float32)
    E2 = np.full(m + 1, NEG, dtype=np.float32)
    # Pass B: optional left clip (floored at -clip), anchored at j=m (no right clip)
    Hb = np.empty(m + 1, dtype=np.float32)
    Eb1 = np.full(m + 1, NEG, dtype=np.float32)
    Eb2 = np.full(m + 1, NEG, dtype=np.float32)
    H[0] = np.float32(0.0)
    Hb[0] = np.float32(0.0)
    lead_m = NEG
    for j in range(1, m + 1):
        l1 = -goe1 - ge1 * (j - 1)
        l2 = -goe2 - ge2f * (j - 1)
        lead = l1 if l1 > l2 else l2
        if j == m:
            lead_m = lead
        H[j] = lead
        Hb[j] = lead if lead > nclip else nclip
    best = lead_m
    for i in range(W):
        diag = np.float32(0.0)
        diagb = np.float32(0.0)
        H[0] = np.float32(0.0)
        Hb[0] = np.float32(0.0)
        F1 = NEG
        F2 = NEG
        Fb1 = NEG
        Fb2 = NEG
        for j in range(1, m + 1):
            sv = S[i, q[j - 1]]
            # Pass A
            e1 = max(H[j] - goe1, E1[j] - ge1)
            e2 = max(H[j] - goe2, E2[j] - ge2f)
            F1 = max(H[j - 1] - goe1, F1 - ge1)
            F2 = max(H[j - 1] - goe2, F2 - ge2f)
            ha = diag + sv
            if e1 > ha:
                ha = e1
            if e2 > ha:
                ha = e2
            if F1 > ha:
                ha = F1
            if F2 > ha:
                ha = F2
            sc = ha if j == m else ha - clipf
            if sc > best:
                best = sc
            diag = H[j]
            H[j] = ha
            E1[j] = e1
            E2[j] = e2
            # Pass B
            eb1 = max(Hb[j] - goe1, Eb1[j] - ge1)
            eb2 = max(Hb[j] - goe2, Eb2[j] - ge2f)
            Fb1 = max(Hb[j - 1] - goe1, Fb1 - ge1)
            Fb2 = max(Hb[j - 1] - goe2, Fb2 - ge2f)
            hb = diagb + sv
            if eb1 > hb:
                hb = eb1
            if eb2 > hb:
                hb = eb2
            if Fb1 > hb:
                hb = Fb1
            if Fb2 > hb:
                hb = Fb2
            if j == m and hb > best:
                best = hb
            diagb = Hb[j]
            Hb[j] = hb if hb > nclip else nclip
            Eb1[j] = eb1
            Eb2[j] = eb2
    return best


_LUT_N = 1024
_LUT_MAX = np.float32(16.0)
_LUT_SCALE = np.float32(_LUT_N / 16.0)
_LOG2ADD_LUT = np.log2(1.0 + 2.0 ** (-np.arange(_LUT_N + 2, dtype=np.float64) * (16.0 / _LUT_N))).astype(np.float32)


@njit(cache=True)
def _log2add(a, b):
    if a < b:
        a, b = b, a
    if a <= np.float32(-1e20):
        return NEG
    d = a - b
    if d >= _LUT_MAX:
        return a
    x = d * _LUT_SCALE
    idx = int(x)
    frac = x - np.float32(idx)
    return a + _LOG2ADD_LUT[idx] + frac * (_LOG2ADD_LUT[idx + 1] - _LOG2ADD_LUT[idx])


@njit(cache=True)
def glocal_burst_window(S0, S1, conf, q, go, ge, alpha, clip=1e15):
    """Soft-clipped glocal alignment with exact marginalization over a 2-state inhomogeneous Markov chain
    of ancestral reconstruction errors Z_i in {0 (correct), 1 (error)} preserving exact marginals
    P(Z_i=0) = min(conf[i], 0.9975) and lag-1 correlation alpha in [0, 1).
    Reduces identically to glocal_clip_window at alpha = 0."""
    W, m = S0.shape[0], len(q)
    goe = np.float32(go + ge)
    gef = np.float32(ge)
    clipf = np.float32(clip)
    nclip = np.float32(-clip)
    CMAX = 0.9975
    M0 = np.full(m + 1, NEG, dtype=np.float32)
    M1 = np.full(m + 1, NEG, dtype=np.float32)
    G = np.empty(m + 1, dtype=np.float32)  # best score ending in gap or fresh start (no carried Z state)
    E = np.full(m + 1, NEG, dtype=np.float32)
    G[0] = np.float32(0.0)
    for j in range(1, m + 1):
        lead = -goe - gef * (j - 1)
        G[j] = lead if lead > nclip else nclip
    best = -goe - gef * (m - 1)
    c_prev = 0.9975
    for i in range(W):
        ci = conf[i] if conf[i] < CMAX else CMAX
        ei = 1.0 - ci
        lci = np.float32(np.log2(ci))
        lei = np.float32(np.log2(ei))
        if i == 0 or alpha <= 0.0:
            lt00 = lci
            lt01 = lei
            lt10 = lci
            lt11 = lei
        else:
            ep = 1.0 - c_prev
            t11 = (1.0 - alpha) * ei + alpha * (1.0 if ei >= ep else ei / ep)
            t10 = 1.0 - t11
            t01 = (1.0 - alpha) * ei + alpha * (0.0 if ei <= ep else (ei - ep) / c_prev)
            t00 = 1.0 - t01
            lt00 = np.float32(np.log2(t00)) if t00 > 1e-12 else NEG
            lt01 = np.float32(np.log2(t01)) if t01 > 1e-12 else NEG
            lt10 = np.float32(np.log2(t10)) if t10 > 1e-12 else NEG
            lt11 = np.float32(np.log2(t11)) if t11 > 1e-12 else NEG
        c_prev = ci
        m0_diag = NEG
        m1_diag = NEG
        g_diag = np.float32(0.0)
        G[0] = np.float32(0.0)
        F = NEG
        h_left = np.float32(0.0)
        for j in range(1, m + 1):
            qb = q[j - 1]
            # Previous row total at column j (for genome-gap E)
            h_up = _log2add(M0[j], M1[j])
            if G[j] > h_up:
                h_up = G[j]
            e = max(h_up - goe, E[j] - gef)
            F = max(h_left - goe, F - gef)
            # Match state at (i, j): either continue Markov chain from (M0_diag, M1_diag) or enter fresh from g_diag
            p0 = _log2add(m0_diag + lt00, m1_diag + lt10)
            p1 = _log2add(m0_diag + lt01, m1_diag + lt11)
            prev_tot = _log2add(p0, p1)
            if g_diag >= prev_tot:
                nm0 = g_diag + lci + S0[i, qb]
                nm1 = g_diag + lei + S1[i, qb]
            else:
                nm0 = p0 + S0[i, qb]
                nm1 = p1 + S1[i, qb]
            h_match = _log2add(nm0, nm1)
            h_gap = e if e > F else F
            h_align = h_match if h_match > h_gap else h_gap
            if j < m:
                sc = h_align - clipf
                if sc > best:
                    best = sc
            else:
                if h_align > best:
                    best = h_align
            # Save diagonals for j+1
            m0_diag = M0[j]
            m1_diag = M1[j]
            g_diag = G[j]
            M0[j] = nm0
            M1[j] = nm1
            G[j] = h_gap if h_gap > nclip else nclip
            E[j] = e
            h_left = h_align if h_align > nclip else nclip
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


@njit(cache=True)
def glocal_burst_odds50(match_odds, error_odds, conf, query, go, ge, alpha, clip):
    """Probability-domain burst recurrence for the calibrated 50-base sim3 model."""
    m = len(query)
    if m != 50:
        raise ValueError("The odds kernel requires a 50-base query")
    match = np.zeros(m + 1)
    error = np.zeros(m + 1)
    deletion = np.zeros(m + 1)
    gap = np.empty(m + 1)
    opening = 2.0 ** (-go - ge)
    extending = 2.0 ** -ge
    clipping = 2.0 ** -clip
    gap[0] = 1.0
    for j in range(1, m + 1):
        gap[j] = max(opening * extending ** (j - 1), clipping)
    best = opening * extending ** (m - 1)
    previous_confidence = 0.9975
    for i in range(len(conf)):
        c = min(float(conf[i]), 0.9975)
        e = 1 - c
        t11 = (1 - alpha) * e + alpha * min(1.0, e / (1 - previous_confidence))
        t01 = (1 - alpha) * e + alpha * max(0.0, (e - (1 - previous_confidence)) / previous_confidence)
        diag_match, diag_error, diag_gap = 0.0, 0.0, 1.0
        left, insertion = 1.0, 0.0
        for j in range(1, m + 1):
            up = max(match[j] + error[j], gap[j])
            deletion[j] = max(up * opening, deletion[j] * extending)
            insertion = max(left * opening, insertion * extending)
            u = diag_match * (1 - t01) + diag_error * (1 - t11)
            v = diag_match * t01 + diag_error * t11
            if diag_gap >= u + v:
                u, v = diag_gap * c, diag_gap * e
            diag_match, diag_error, diag_gap = match[j], error[j], gap[j]
            match[j] = u * match_odds[i, query[j - 1]]
            error[j] = v * error_odds[i, query[j - 1]]
            aligned = max(match[j] + error[j], deletion[j], insertion)
            best = max(best, aligned if j == m else aligned * clipping)
            gap[j] = max(deletion[j], insertion, clipping)
            left = max(aligned, clipping)
        previous_confidence = c
    return np.log2(best)
