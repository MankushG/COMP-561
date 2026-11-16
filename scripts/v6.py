"""Builder for the v6/v7 alignment pipeline and its ablations."""
import hashlib
import numpy as np
from probalign.combine import LengthAdaptive, NullAdjusted, null_features
from common import load, make_searcher, get_pssm, RES
from loop_common import parallel_run

BINS = np.array([30.0, 50.0, 100.0, 200.0])

def base_searcher(scheme="marginal", short=True, margin=0.5, rescore="glocal", wildcard=True, mu_s=0.1, prune=0.0):
    g = 1 if wildcard else 0
    def mk(k, tu=20.0, mg=30, ecut=100.0, top=10):
        se = make_searcher(scheme, mu_s, evalue=ecut, rescore=rescore, margin_w=margin, t_ungapped=tu, max_gapped=mg, pattern=k, g=g)
        se.rescore_top = top
        se.prune_frac = prune
        se.search(np.zeros(40, dtype=np.uint8))
        return se
    long7 = mk(7)
    return LengthAdaptive([(70, mk(6, 14.0, 60, 1e3, 20)), (10 ** 9, long7)]) if short else long7

def fit_null(searcher, scheme, key, mu_s=0.1, n=2500, seed=9090, clean=False):
    """Linear model per length bin predicting the chance-maximum score from query composition; cached by key.
    clean=True: null segments are drawn only from the dev region minus the chunks reserved for heldout4."""
    if clean:
        key += "|clean4"
    f = RES / "loop" / f"nullmodel_{hashlib.md5(key.encode()).hexdigest()[:10]}.npz"
    S = get_pssm(scheme, mu_s)
    Sbar, Svar = S.mean(0).astype(float), S.var(0).astype(float)
    if f.exists():
        return Sbar, Svar, np.load(f)["coefs"]
    seq, _ = load()
    cut = int(0.8 * len(seq))
    rng = np.random.default_rng(seed)
    coefs = []
    for m in (30, 50, 100, 200):
        if clean:
            from probalign import regions
            iv = regions.complement(np.load(RES.parent / "devsets" / "reserved4.npy"), 0, cut)
            starts = [int(rng.integers(a, b - m + 1)) for a, b in (regions.sample_interval(iv, m, rng) for _ in range(n))]
        else:
            starts = rng.integers(0, cut - m, n)
        qs = [rng.permutation(seq[s:s + m]) for s in starts]
        hits = parallel_run(searcher.search)(qs)
        X = np.array([null_features(q, Sbar, Svar) for q, h in zip(qs, hits) if len(h)])
        y = np.array([h["score"][0] for h in hits if len(h)])
        coefs.append(np.linalg.solve(X.T @ X + 1e-3 * np.eye(X.shape[1]), X.T @ y))
    np.savez(f, coefs=np.array(coefs))
    return Sbar, Svar, np.array(coefs)

def build(scheme="marginal", short=True, margin=0.5, rescore="glocal", wildcard=True, nulladj=True, prune=0.0, clean=False):
    """v7 = build(scheme, margin=0.0); v7-fast = build(scheme, margin=0.0, prune=0.3) (same accuracy, ~2x faster)."""
    se = base_searcher(scheme, short, margin, rescore, wildcard, prune=prune)
    if not nulladj:
        return se
    key = f"{scheme}|{short}|{margin}|{rescore}|{wildcard}"
    Sbar, Svar, coefs = fit_null(se, scheme, key, clean=clean)
    return NullAdjusted(se, Sbar, Svar, coefs, BINS)
