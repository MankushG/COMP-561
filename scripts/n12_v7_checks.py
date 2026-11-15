"""Checks on v7 (old simulator): (1) single-thread time per query by length vs BLAST; (2) realised FPR on fresh
nulls of three kinds; (3) ceiling: exhaustive glocal + null adjustment (no margin) on dev."""
import time, numpy as np
import v6
from probalign import sw, metric, blast, evaluate as ev
from probalign.genome import revcomp
from probalign.combine import null_features
from probalign.simulate import random_queries
from common import load, dev, get_pssm, RES, save
from loop_common import evaluate_method, parallel_run, compare, breakdown, qset

seq, conf = load()
cut = int(0.8 * len(seq))
out = {}
m7 = v6.build("marginal", margin=0.0)
d = dev()
db = blast.make_db(seq)
print("(1) single-thread ms/query (dev queries, mu=0.05, no indels; 200 per length)")
for L in (30, 50, 100, 200):
    w = np.nonzero((d["length"] == L) & (d["mu"] == 0.05) & (d["indel"] == 0))[0][:200]
    qs = [d["queries"][i] for i in w]
    m7.search(qs[0])
    t = time.perf_counter()
    [m7.search(q) for q in qs]
    a = (time.perf_counter() - t) / len(qs) * 1e3
    t = time.perf_counter()
    blast.run_blast(db, qs, task="blastn-w7", threads=1)
    b = (time.perf_counter() - t) / len(qs) * 1e3
    out[f"ms_{L}"] = (a, b)
    print(f"   m={L:3d}: v7 {a:6.2f} ms   BLAST word 7 {b:5.2f} ms", flush=True)
print("(2) realised FPR on fresh nulls (threshold from devsets/null.npz)")
cal = np.load(RES / "loop" / "abl6_[old_sim]_-_uniqueness_margin__null.npz")
rng = np.random.default_rng(271828)
N = 1500
segs = {m: [seq[s:s + m] for s in rng.integers(0, cut - m, N)] for m in (30, 50, 100, 200)}
for nname, sets in (("fresh shuffled genomic", {m: [rng.permutation(x) for x in v] for m, v in segs.items()}),
                    ("uniform random", {m: random_queries(N, m, rng) for m in segs}),
                    ("reversed genomic", {m: [np.ascontiguousarray(x[::-1]) for x in v] for m, v in segs.items()})):
    row = [metric.false_positive_rate(parallel_run(m7.search)(qs), qs, cal["Ls"], cal["th"]) for qs in sets.values()]
    out["fpr " + nname] = row
    print(f"   {nname:24s} FPR 30/50/100/200: " + "  ".join(f"{x:.4f}" for x in row) + f"  mean {np.mean(row):.4f}", flush=True)
print("(3) ceiling: exhaustive glocal + null adjustment, no margin")
S = get_pssm("marginal", 0.1)
Sbar, Svar = S.mean(0).astype(float), S.var(0).astype(float)
bins = v6.BINS
def oracle(queries, chunk=400):
    res_all = []
    for a in range(0, len(queries), chunk):
        qs = queries[a:a + chunk]
        both = []
        for q in qs:
            both += [np.ascontiguousarray(q), revcomp(q)]
        off = np.concatenate([[0], np.cumsum([len(x) for x in both])]).astype(np.int64)
        res = sw.glocal_scan_top2(S, np.concatenate(both), off, 8.0, 1.5)
        for i, q in enumerate(qs):
            f, r = res[2 * i], res[2 * i + 1]
            m = len(q)
            best, strand = (f, 1) if f[0] >= r[0] else (r, -1)
            end = int(best[1]) + 1
            res_all.append(np.array([(max(0, end - m), end, 0, m, strand, best[0], np.nan)], dtype=ev.HIT_DTYPE))
    return res_all
rng = np.random.default_rng(9090)
coefs = []
for m in (30, 50, 100, 200):
    qs = [rng.permutation(seq[s:s + m]) for s in rng.integers(0, cut - m, 1500)]
    hs = oracle(qs)
    X = np.array([null_features(q, Sbar, Svar) for q in qs])
    y = np.array([h["score"][0] for h in hs])
    coefs.append(np.linalg.solve(X.T @ X + 1e-3 * np.eye(X.shape[1]), X.T @ y))
def oracle_adj(queries):
    hs = oracle(queries)
    for h, q in zip(hs, queries):
        h["score"][0] -= null_features(q, Sbar, Svar) @ coefs[int(np.argmin(np.abs(np.log(bins) - np.log(len(q)))))]
    return hs
ro = evaluate_method("n12 exhaustive glocal + null-adjust (no margin)", oracle_adj, ("dev",))
v7 = np.load(RES / "loop" / "abl6_[old_sim]_-_uniqueness_margin__dev.npz")["sens"]
r = compare(ro["dev"], v7, "exhaustive ceiling vs v7 [dev]")
out["ceiling"] = dict(oracle=float(ro["dev"].mean()), v7=float(v7.mean()), mcnemar=r)
print("   ceiling:", breakdown(ro["dev"]))
print("   v7:     ", breakdown(v7))
save("n12_v7_checks.json", out)
