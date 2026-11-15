"""Research phase P1-P3 on the candidate tables (train/test = disjoint dev subsamples):
P1 Forward rescoring, P2 per-query divergence, P3 learned reranker (+ ablations) and isotonic posterior."""
import numpy as np
from probalign import rerank, evaluate as ev
from common import RES, get_stats, save

MUS = (0.05, 0.1, 0.2)
ST = {mu: get_stats("marginal", mu, 8.0, 1.5)[0] for mu in MUS}
LN2 = np.log(2)

def load(name):
    z = np.load(RES / f"p0_candidates_{name}.npz")
    R = z["rows"]
    c = {k: R[:, i] for i, k in enumerate(z["cols"])}
    qi = c["qi"].astype(int)
    nq = len(z["idx"])
    m = z["m"][qi]
    c["m"] = m
    c["nq"] = nq
    c["qi"] = qi
    c["decoy"] = z["decoy_best"][qi]
    c["nh"] = z["n_hits"][qi]
    for mu, v, f in zip(MUS, ("v05", "v10", "v20"), ("f05", "f10", "f20")):
        c["nle" + v[1:]] = ST[mu].lam * c[v] - np.log(ST[mu].space(m))  # -ln E under each mu_s
    c["nle_max"] = np.max([c["nle05"], c["nle10"], c["nle20"]], axis=0)
    c["fmix"] = np.logaddexp.reduce([c["f05"] * LN2, c["f10"] * LN2, c["f20"] * LN2], axis=0) / LN2
    def margin(key):
        s = c[key]
        out = np.zeros(len(s))
        for q in np.unique(qi):
            w = np.nonzero(qi == q)[0]
            for i in w:
                o = s[w[w != i]]
                out[i] = s[i] - (o.max() if len(o) else s[i] - 30.0)
        return np.clip(out, -30, 30)
    c["marg_v"] = margin("v10")
    c["marg_f"] = margin("f10")
    c["dgap"] = c["v10"] - c["decoy"]
    c["cov"] = c["qlen"] / m
    return c

def top1(c, score, keep=None):
    """fraction of queries whose best-scoring kept candidate is correct (ties share credit). Returns (acc, per-query)."""
    per = np.zeros(c["nq"])
    keep = np.ones(len(score), bool) if keep is None else keep
    for q in np.unique(c["qi"][keep]):
        w = np.nonzero((c["qi"] == q) & keep)[0]
        s = score[w]
        t = np.isclose(s, s.max(), atol=1e-9)
        per[q] = c["ok"][w][t].sum() / t.sum()
    return per.mean(), per

tr, te = load("train"), load("test")
out = {}
base_keep = te["nle10"] >= -np.log(10.0)
b10, per_b10 = top1(te, te["v10"], base_keep)
b100, per_b100 = top1(te, te["v10"])
print(f"baseline Viterbi mu_s=0.1, E<=10 (the E4 pipeline): {b10:.4f}   same with E<=100 candidates: {b100:.4f}   ceiling (true locus among candidates): {len(np.unique(te['qi'][te['ok'] > 0])) / te['nq']:.4f}")
def report(name, score, ref=per_b100):
    a, per = top1(te, score)
    r = ev.mcnemar(per, ref)
    out[name] = dict(top1=a, vs_base=r)
    print(f"  {name:46s} top1={a:.4f}  vs Viterbi(E<=100): {r[0]:3d}/{r[1]:3d} p={r[2]:.3g}")
    return per
print("P1 Forward rescoring")
report("Forward mu_s=0.1", te["f10"])
print("P2 per-query divergence")
for k in ("v05", "v20", "nle_max", "f05", "f20", "fmix"):
    report({"nle_max": "max over mu_s of -ln E (Viterbi)", "fmix": "Forward marginalised over mu_s"}.get(k, f"single {k}"), te[k])
print("P3 learned reranker (logistic; trained on the disjoint train subsample)")
FEATS = {"viterbi": ["v10", "v05", "v20"], "forward": ["f10", "f05", "f20"], "margins": ["marg_v", "marg_f"],
         "confidence": ["mconf", "lowfrac"], "geometry": ["m", "cov", "glen", "nh"], "decoy": ["dgap"]}
def run(groups, tag):
    cols = sum((FEATS[g] for g in groups), [])
    mdl = rerank.fit_logistic(np.stack([tr[k] for k in cols], 1), tr["ok"], l2=1.0)
    p = rerank.predict_logistic(mdl, np.stack([te[k] for k in cols], 1))
    ptr = rerank.predict_logistic(mdl, np.stack([tr[k] for k in cols], 1))
    return report(tag, p), p, ptr, mdl, cols
per_full, p_full, ptr_full, mdl, cols = run(list(FEATS), "reranker: all features")
print("   standardised weights:", {k: round(float(w), 2) for k, w in zip(cols, mdl["w"])})
for g in FEATS:
    run([x for x in FEATS if x != g], f"reranker without {g}")
run(["viterbi"], "reranker: Viterbi scores only")
run(["viterbi", "margins"], "reranker: Viterbi + margins")
run(["viterbi", "forward"], "reranker: Viterbi + Forward")
# posterior calibration of the top hit: old formula vs reranker probability vs isotonic-calibrated reranker
iso = rerank.fit_isotonic(ptr_full, tr["ok"])
p_iso = rerank.predict_isotonic(iso, p_full)
def top_rows(score):
    return np.array([np.nonzero(te["qi"] == q)[0][np.argmax(score[te["qi"] == q])] for q in np.unique(te["qi"])])
def ece(p, y, bins=(0, .1, .3, .5, .7, .9, .99, 1.0001)):
    tot = 0.0
    tab = []
    for a, b in zip(bins[:-1], bins[1:]):
        w = (p >= a) & (p < b)
        if w.sum():
            tot += w.sum() * abs(p[w].mean() - y[w].mean())
            tab.append((a, int(w.sum()), float(p[w].mean()), float(y[w].mean())))
    return tot / len(p), tab
rows_v = top_rows(te["v10"])
old_post = np.array([ST[0.1].posterior(te["v10"][te["qi"] == te["qi"][r]], te["m"][r]).max() for r in rows_v])
rows_r = top_rows(p_full)
print("posterior of the top hit: expected calibration error (ECE) and reliability table (bin lo, n, mean p, fraction correct)")
for name, p, y in (("old: exp(lambda S)/(sum + K m' n)", old_post, te["ok"][rows_v]), ("reranker probability", p_full[rows_r], te["ok"][rows_r]), ("reranker + isotonic", p_iso[rows_r], te["ok"][rows_r])):
    e, tab = ece(p, y)
    out["ece " + name] = dict(ece=e, table=tab)
    print(f"  {name:36s} ECE={e:.4f}  " + "  ".join(f"[{a:.2f}: n={n} p={pm:.2f} ok={ym:.2f}]" for a, n, pm, ym in tab))
save("p1_rerank.json", out)
