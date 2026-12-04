"""pBLAST search pipeline: probabilistic seeds -> ungapped X-drop -> windowed gapped alignment."""
import numpy as np
from numba import njit
from .genome import revcomp
from .evaluate import HIT_DTYPE
from .sw import sw_align, sw_align_banded, dedupe, glocal_window, glocal_clip_window, glocal_clip1_window, glocal_burst_window, glocal_burst_odds50
from .index import lookup


@njit(cache=True)
def find_hsps(S, q, shapes, spans, prefixes, ukeys, starts, pos, xdrop, t_ungapped, diag_end, touched, out):
    """Seed lookup (all shapes) + ungapped X-drop extension along diagonals.
    out[n] = (score, diag (= genome - query), qstart, qend). Returns (n_out, n_seed_hits, n_extensions).
    diag_end (int32[L + m + 1], all zero on entry and on exit) suppresses seeds inside an HSP
    already extended on the same diagonal."""
    L = S.shape[0]
    m = len(q)
    F, k = shapes.shape
    n_out = 0
    n_hits = 0
    n_ext = 0
    n_touched = 0
    cap = out.shape[0]
    tcap = len(touched)
    for j in range(m):
      for f in range(F):
        span = spans[f]
        if j + span > m:
            continue
        key = 0
        for t in range(k):
            key = key * 4 + q[j + shapes[f, t]]
        u = lookup(ukeys, prefixes[f] | key)
        if u < 0:
            continue
        for e in range(starts[u], starts[u + 1]):
            i = pos[e]
            n_hits += 1
            d = i - j + m
            if diag_end[d] > j:
                continue
            n_ext += 1
            s = np.float32(0.0)
            for t in range(span):
                s += S[i + t, q[j + t]]
            best = s
            run = s
            be = j + span
            jj = j + span
            ii = i + span
            while jj < m and ii < L:
                run += S[ii, q[jj]]
                jj += 1
                ii += 1
                if run > best:
                    best = run
                    be = jj
                elif best - run > xdrop:
                    break
            run = best
            bs = j
            jj = j - 1
            ii = i - 1
            while jj >= 0 and ii >= 0:
                run += S[ii, q[jj]]
                if run > best:
                    best = run
                    bs = jj
                elif best - run > xdrop:
                    break
                jj -= 1
                ii -= 1
            if diag_end[d] == 0 and n_touched < tcap:
                touched[n_touched] = d
                n_touched += 1
            diag_end[d] = be
            if best >= t_ungapped and n_out < cap:
                out[n_out, 0] = best
                out[n_out, 1] = i - j
                out[n_out, 2] = bs
                out[n_out, 3] = be
                n_out += 1
    for t in range(n_touched):
        diag_end[touched[t]] = 0
    if n_touched == tcap:  # overflow safety: full reset
        diag_end[:] = 0
    return n_out, n_hits, n_ext


class Searcher:
    """Holds a PSSM and a seed index; `search(q)` returns hits on both strands.

    min_score: scalar or callable m -> minimum gapped score (bits) to report.
    For strand -1 hits, qstart/qend refer to the reverse-complemented query."""

    def __init__(self, S, index, go=8.0, ge=1.5, xdrop=12.0, t_ungapped=14.0, min_score=18.0,
                 band=None, max_gapped=100, stats=None, rescore=None, rescore_top=10, margin_w=0.0, margin_cap=15.0,
                 rescore_go=None, prune_frac=0.0, rescore_clip=None, rescore_go2=None, rescore_ge2=None, rescore_pad=8,
                 rescore_one_sided=False, burst=None, use_banded=False, rescore_clip_q=None):
        self.S, self.index = S, index
        self.go, self.ge, self.xdrop, self.t_ungapped = go, ge, xdrop, t_ungapped
        self.min_score, self.band, self.max_gapped, self.stats = min_score, band, max_gapped, stats
        self.rescore, self.rescore_top = rescore, rescore_top
        self.margin_w, self.margin_cap = margin_w, margin_cap
        self.prune_frac = prune_frac  # skip HSPs whose ungapped score < prune_frac * best gapped score so far
        self.rescore_go = go if rescore_go is None else rescore_go  # gap-open cost used by the glocal re-ranking
        self.rescore_clip = rescore_clip  # optional flat or m->bits penalty to soft-clip a query end
        self.rescore_clip_q = rescore_clip_q  # optional callable(q) -> bits (complexity-aware clipping penalty)
        self.rescore_go2 = rescore_go2    # optional second affine piece (concave gap penalty for long indels)
        self.rescore_ge2 = rescore_ge2
        self.rescore_pad = rescore_pad
        self.rescore_one_sided = rescore_one_sided
        self.burst_odds50 = None
        self.burst = burst  # optional (S0, S1, conf, alpha) for Markov ancestral-error-burst glocal re-ranking
        self.use_banded = use_banded
        self._diag = np.zeros(S.shape[0] + 4096, dtype=np.int32)
        self._touched = np.zeros(1 << 16, dtype=np.int64)
        self._out = np.zeros((1 << 14, 4), dtype=np.float64)

    def _min_score(self, m):
        return self.min_score(m) if callable(self.min_score) else self.min_score

    def _band(self, m):
        return self.band if self.band is not None else 24 + m // 8

    def search_strand(self, q, strand, info):
        S, ix = self.S, self.index
        L, m = S.shape[0], len(q)
        if m < ix.span:
            return []
        if len(self._diag) < L + m + 1:
            self._diag = np.zeros(L + m + 1, dtype=np.int32)
        n, nh, ne = find_hsps(S, q, ix.shapes, ix.spans, ix.prefixes, ix.ukeys, ix.starts, ix.pos, self.xdrop, self.t_ungapped,
                              self._diag, self._touched, self._out)
        info["seed_hits"] += nh
        info["extensions"] += ne
        info["hsps"] += n
        cand = self._out[:n]
        cand = cand[np.argsort(-cand[:, 0], kind="stable")][: self.max_gapped]
        B, smin = self._band(m), self._min_score(m)
        hits = []
        best = info.get("best_gapped", 0.0)
        for sc_u, d, qs, qe in cand:
            if sc_u < self.prune_frac * best:
                break  # candidates are sorted by ungapped score: the rest are weaker still
            d = int(d)
            g0, g1 = d + int(qs), d + int(qe)
            if any(min(h[1], g1) - max(h[0], g0) > 0.5 * (g1 - g0) and abs((h[0] - h[2]) - d) <= B for h in hits):
                continue  # HSP already covered by a gapped alignment on a nearby diagonal
            a, b = max(0, d - B), min(L, d + m + B)
            if self.use_banded and m > 2 * B:
                sc, w0, w1, q0, q1 = sw_align_banded(S[a:b], q, self.go, self.ge, d - a, B)
            else:
                sc, w0, w1, q0, q1 = sw_align(S[a:b], q, self.go, self.ge)
            info["gapped"] += 1
            if sc > best:
                best = float(sc)
            if sc >= smin:
                hits.append((a + w0, a + w1, q0, q1, strand, float(sc), np.nan))
        info["best_gapped"] = best
        return hits

    def search(self, q, return_info=False):
        info = {"seed_hits": 0, "extensions": 0, "hsps": 0, "gapped": 0}
        q = np.ascontiguousarray(q, dtype=np.uint8)
        hits = self.search_strand(q, 1, info) + self.search_strand(revcomp(q), -1, info)
        hits = dedupe(np.array(hits, dtype=HIT_DTYPE))
        if self.stats is not None and len(hits):
            hits["evalue"] = self.stats.evalue(hits["score"], len(q))
        info["local_scores"] = hits["score"].copy()
        if self.rescore == "glocal" and len(hits):
            hits = self._rescore_glocal(q, hits, info)
        if self.margin_w > 0 and len(hits):
            # uniqueness bonus for the best hit: a chance maximum has a close runner-up, a true locus stands alone
            s = hits["score"]
            runner_up = s[1] if len(s) > 1 else s[0] - self.margin_cap
            hits["score"][0] = s[0] + self.margin_w * min(s[0] - runner_up, self.margin_cap)
        return (hits, info) if return_info else hits

    def _rescore_glocal(self, q, hits, info):
        """Re-rank the best `rescore_top` hits by a query-global alignment score (the whole query must
        align; genome-local). `score` becomes the glocal score; `evalue` stays that of the LOCAL score
        (the fitted statistics are for local scores). Hits beyond rescore_top are dropped."""
        L, m = self.S.shape[0], len(q)
        hits = hits[: self.rescore_top].copy()
        rc = None
        q_clip = float(self.rescore_clip_q(q)) if self.rescore_clip_q is not None else None
        for h in hits:
            if h["strand"] == 1:
                qq = q
            else:
                rc = revcomp(q) if rc is None else rc
                qq = rc
            pad = m - (h["qend"] - h["qstart"]) + self.rescore_pad
            a, b = max(0, h["gstart"] - pad), min(L, h["gend"] + pad)
            if self.burst is not None:
                S0, S1, bconf, alpha = self.burst
                clip = q_clip if q_clip is not None else (1e15 if self.rescore_clip is None else (float(self.rescore_clip(m)) if callable(self.rescore_clip) else float(self.rescore_clip)))
                if m == 50 and self.burst_odds50 is not None:
                    match_odds, error_odds = self.burst_odds50
                    h["score"] = glocal_burst_odds50(match_odds[a:b], error_odds[a:b], bconf[a:b], qq,
                                                    self.rescore_go, self.ge, alpha, clip)
                else:
                    h["score"] = glocal_burst_window(S0[a:b], S1[a:b], bconf[a:b], qq, self.rescore_go, self.ge, alpha, clip)
            elif q_clip is None and self.rescore_clip is None and self.rescore_go2 is None:
                h["score"] = glocal_window(self.S[a:b], qq, self.rescore_go, self.ge)
            else:
                clip = q_clip if q_clip is not None else (1e15 if self.rescore_clip is None else (float(self.rescore_clip(m)) if callable(self.rescore_clip) else float(self.rescore_clip)))
                go2 = 1e15 if self.rescore_go2 is None else self.rescore_go2
                ge2 = 1e15 if self.rescore_ge2 is None else self.rescore_ge2
                fn = glocal_clip1_window if self.rescore_one_sided else glocal_clip_window
                h["score"] = fn(self.S[a:b], qq, self.rescore_go, self.ge, clip, go2, ge2)
        order = np.argsort(-hits["score"], kind="stable")
        info["local_scores"] = info["local_scores"][: self.rescore_top][order]
        return hits[order]
