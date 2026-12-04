"""EXT-6: Self-estimated 2-state inhomogeneous Markov ancestral-error-burst DP model (glocal_burst_window).
1. Estimates lag-1 ancestral error persistence alpha_hat from confident gap-free aligned hits on train1/train2/train3
   (no truth labels used; exact method-of-moments inversion).
2. Evaluates glocal_burst_window on sim3 (and checks orig/real collapse to alpha_hat ~ 0)."""
import json, os, sys
os.environ.setdefault("TEAM_NPROC", "4")
import numpy as np
import v6, team_common as tc
from probalign import genome, metric, model
from common import load, RES
from loop_common import parallel_run


def estimate_alpha(train_name, fam):
    """Estimate lag-1 ancestral error persistence alpha from confident gap-free full-length top hits."""
    seq, conf = load()
    tr = tc.qset(train_name)
    Ls, th, _ = tc.calibrate("v7c_est", tc.v7, fam, owner="exp")
    hits = parallel_run(tc.v7(fam))(tr["queries"])
    # Pass 1: estimate average query substitution rate mu_hat on confident (c >= 0.99) sites
    n_conf, mm_conf = 0, 0
    kept = []
    for q, h in zip(tr["queries"], hits):
        m = len(q)
        if len(h) == 0 or h[0]["score"] < metric.threshold_for(m, Ls, th) + 10.0:
            continue
        h0 = h[0]
        if h0["gend"] - h0["gstart"] != m or h0["qend"] - h0["qstart"] != m:
            continue
        qq = q if h0["strand"] == 1 else genome.revcomp(q)
        g = seq[h0["gstart"]:h0["gend"]]
        c = np.minimum(conf[h0["gstart"]:h0["gend"]], model.C_MAX)
        hi = c >= 0.99
        n_conf += int(hi.sum())
        mm_conf += int((qq[hi] != g[hi]).sum())
        kept.append((qq != g, c))
    mu_hat = mm_conf / max(1, n_conf)
    delta = 1.0 - 4.0 * mu_hat / 3.0
    # Pass 2: method-of-moments lag-1 covariance at adjacent uncertain columns (both c < 0.90)
    num, den, npairs = 0.0, 0.0, 0
    for mm, c in kept:
        e = 1.0 - c
        p = e * (1.0 - mu_hat / 3.0) + c * mu_hat
        u = (c[:-1] < 0.90) & (c[1:] < 0.90)
        if not u.any():
            continue
        y0, y1 = mm[:-1][u].astype(float) - p[:-1][u], mm[1:][u].astype(float) - p[1:][u]
        e0, e1 = e[:-1][u], e[1:][u]
        num += float((y0 * y1).sum())
        den += float((delta * delta * (np.minimum(e0, e1) - e0 * e1)).sum())
        npairs += int(u.sum())
    alpha = float(np.clip(num / max(1e-9, den), 0.0, 0.95))
    return dict(train=train_name, queries_used=len(kept), pairs_used=npairs, mu_hat=mu_hat, alpha_hat=alpha)


if len(sys.argv) > 1 and sys.argv[1] == "--estimate":
    F = tc.families()
    out = {}
    for fname in ("orig", "real", "sim3"):
        r = estimate_alpha(F[fname]["train"], F[fname])
        out[fname] = r
        print(f"Estimated alpha [{fname:4s} / {F[fname]['train']}]: alpha_hat={r['alpha_hat']:.3f} (mu_hat={r['mu_hat']:.4f}, n_q={r['queries_used']}, n_pairs={r['pairs_used']})", flush=True)
    (RES / "team" / "exp" / "burst_alpha.json").write_text(json.dumps(out, indent=1))
else:
    alpha = float(sys.argv[1]) if len(sys.argv) > 1 else 0.7
    clip = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else 14.0
    which = (0, 1) if "--val" in sys.argv else (0,)
    name = f"x7_burst_a{alpha:g}" + (f"_c{clip[0]:g}_{clip[1]:g}" if isinstance(clip, tuple) else f"_c{clip:g}")
    fn = lambda fam: v6.build(fam["scheme"], margin=0.0, prune=0.3, clean=True,
                              bins=v6.BINS_FULL, interp=True, drop_logm=True,
                              clip=clip, burst_alpha=alpha).search
    res = tc.evaluate(name, fn, fams=("sim3",), which=which, owner="exp")
    x2 = {s: tc.load_result("x2_clip14", s, owner="exp") for s in tc.families()["sim3"]["sets"]}
    v7 = {s: tc.load_result("v7", s) for s in tc.families()["sim3"]["sets"]}
    for s in res:
        tc.compare(res[s], x2[s], f"{name} vs x2_clip14 [sim3 {s}]")
        tc.compare(res[s], v7[s], f"{name} vs v7 [sim3 {s}]")
    if "--val" in sys.argv:
        tc.realised_fpr(name, fn, fams=("sim3",), owner="exp")
