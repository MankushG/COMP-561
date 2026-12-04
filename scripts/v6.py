"""Builder for the v6/v7 alignment pipeline and its ablations."""
import hashlib
import numpy as np
from probalign.combine import LengthAdaptive, NullAdjusted, null_features
from common import load, make_searcher, get_pssm, RES
from loop_common import parallel_run

BINS = np.array([30.0, 50.0, 100.0, 200.0])
BINS_FULL = np.array([20.0, 30.0, 50.0, 70.0, 100.0, 140.0, 200.0, 240.0])

def _burst_tuple(scheme, mu_s, alpha):
    if not alpha or alpha <= 0.0:
        return None
    from probalign import submodel
    seq, conf = load()
    if scheme.startswith("evo:"):
        kw = dict(x.split("=") for x in scheme[4:].split(","))
        M = submodel.k2p_matrix(mu_s, float(kw.get("kappa", 1.0)))
        cpg = float(kw.get("cpg", 1.0))
    else:
        M, cpg = submodel.k2p_matrix(mu_s, 1.0), 1.0
    S0, S1 = submodel.split_pssms(seq, conf, M, cpg)
    return (S0, S1, conf, float(alpha))

def base_searcher(scheme="marginal", short=True, margin=0.5, rescore="glocal", wildcard=True, mu_s=0.1, prune=0.0,
                  clip=None, go2=None, ge2=None, rescore_pad=8, one_sided=False, burst_alpha=0.0, use_banded=False,
                  short_cut=70, top_short=20, top_long=10, tu_short=14.0, tu_long=20.0, mg_short=60, mg_long=30):
    g = 1 if wildcard else 0
    burst = _burst_tuple(scheme, mu_s, burst_alpha) if rescore == "glocal" else None
    def mk(k, tu=20.0, mg=30, ecut=100.0, top=10):
        se = make_searcher(scheme, mu_s, evalue=ecut, rescore=rescore, margin_w=margin, t_ungapped=tu, max_gapped=mg, pattern=k, g=g)
        se.rescore_top = top
        se.prune_frac = prune
        se.rescore_clip = (lambda m, c0=clip[0], s=clip[1]: c0 + s * np.log2(m / 50.0)) if isinstance(clip, tuple) else clip
        se.rescore_go2 = go2
        se.rescore_ge2 = ge2
        se.rescore_pad = rescore_pad
        se.rescore_one_sided = one_sided
        se.burst = burst
        se.use_banded = use_banded
        se.search(np.zeros(40, dtype=np.uint8))
        return se
    long7 = mk(7, tu_long, mg_long, 100.0, top_long)
    return LengthAdaptive([(short_cut, mk(6, tu_short, mg_short, 1e3, top_short)), (10 ** 9, long7)]) if short else long7

def fit_null(searcher, scheme, key, mu_s=0.1, n=2500, seed=9090, clean=False, bins=BINS, drop_logm=False,
             feats=null_features, mix_rev=False):
    """Linear model per length bin predicting the chance-maximum score from query composition; cached by key.
    clean=True: null segments are drawn only from the dev region minus the chunks reserved for heldout4.
    mix_rev=True: half shuffled and half reversed clean segments so localized low-complexity features are well-trained."""
    bins = np.asarray(bins, dtype=np.float64)
    if clean:
        key += "|clean4"
    if drop_logm:
        key += "|nologm"
    if len(bins) != len(BINS) or not np.allclose(bins, BINS):
        key += "|bins=" + ",".join(str(int(b)) for b in bins)
    if feats is not null_features:
        key += f"|feats={feats.__name__}"
    if mix_rev:
        key += "|mixrev"
    f = RES / "loop" / f"nullmodel_{hashlib.md5(key.encode()).hexdigest()[:10]}.npz"
    S = get_pssm(scheme, mu_s)
    Sbar, Svar = S.mean(0).astype(float), S.var(0).astype(float)
    if f.exists():
        return Sbar, Svar, np.load(f)["coefs"]
    seq, _ = load()
    cut = int(0.8 * len(seq))
    rng = np.random.default_rng(seed)
    coefs = []
    for m in bins.astype(int):
        if clean:
            from probalign import regions
            iv = regions.complement(np.load(RES.parent / "devsets" / "reserved4.npy"), 0, cut)
            starts = [int(rng.integers(a, b - m + 1)) for a, b in (regions.sample_interval(iv, m, rng) for _ in range(n))]
        else:
            starts = rng.integers(0, cut - m, n)
        if mix_rev:
            half = n // 2
            qs = [rng.permutation(seq[s:s + m]) for s in starts[:half]] + [seq[s:s + m][::-1].copy() for s in starts[half:]]
        else:
            qs = [rng.permutation(seq[s:s + m]) for s in starts]
        hits = parallel_run(searcher.search)(qs)
        X = np.array([feats(q, Sbar, Svar) for q, h in zip(qs, hits) if len(h)])
        if drop_logm:
            X[:, 1] = 0.0  # avoid collinearity with intercept within a fixed-length bin
        y = np.array([h["score"][0] for h in hits if len(h)])
        coefs.append(np.linalg.solve(X.T @ X + 1e-3 * np.eye(X.shape[1]), X.T @ y))
    np.savez(f, coefs=np.array(coefs))
    return Sbar, Svar, np.array(coefs)

def build(scheme="marginal", short=True, margin=0.5, rescore="glocal", wildcard=True, nulladj=True, prune=0.0, clean=False,
          bins=BINS, interp=False, drop_logm=False, feats=null_features, clip=None, go2=None, ge2=None, rescore_pad=8,
          one_sided=False, mix_rev=False, burst_alpha=0.0, use_banded=False,
          short_cut=70, top_short=20, top_long=10, tu_short=14.0, tu_long=20.0, mg_short=60, mg_long=30):
    """v7 = build(scheme, margin=0.0); v7-fast = build(scheme, margin=0.0, prune=0.3) (same accuracy, ~2x faster)."""
    se = base_searcher(scheme, short, margin, rescore, wildcard, prune=prune, clip=clip, go2=go2, ge2=ge2,
                       rescore_pad=rescore_pad, one_sided=one_sided, burst_alpha=burst_alpha, use_banded=use_banded,
                       short_cut=short_cut, top_short=top_short, top_long=top_long,
                       tu_short=tu_short, tu_long=tu_long, mg_short=mg_short, mg_long=mg_long)
    if not nulladj:
        return se
    # NOTE (audit A1): this cache key does not include use_banded or prune, so variants differing only in those reuse
    # the same fitted null. Fine for v9 (banded gives identical top hits, EXT-8); add them to the key if that changes.
    key = f"{scheme}|{short}|{margin}|{rescore}|{wildcard}"
    if clip is not None:
        ctag = f"{clip[0]:g}+{clip[1]:g}lg" if isinstance(clip, tuple) else f"{clip:g}"
        key += f"|clip={ctag}" + ("|1s" if one_sided else "")
    if go2 is not None:
        key += f"|g2={go2:g},{ge2:g}"
    if rescore_pad != 8:
        key += f"|pad={rescore_pad}"
    if burst_alpha and burst_alpha > 0.0:
        key += f"|ba={burst_alpha:g}"
    if (short_cut, top_short, top_long, tu_short, tu_long, mg_short, mg_long) != (70, 20, 10, 14.0, 20.0, 60, 30):
        key += f"|cand={short_cut},{top_short},{top_long},{tu_short:g},{tu_long:g},{mg_short},{mg_long}"
    Sbar, Svar, coefs = fit_null(se, scheme, key, clean=clean, bins=bins, drop_logm=drop_logm, feats=feats, mix_rev=mix_rev)
    return NullAdjusted(se, Sbar, Svar, coefs, bins, feats=feats, interp=interp)
