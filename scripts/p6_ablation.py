"""Research phase step 6: combined pipeline (v2) and leave-one-out ablations on the 1920-query dev test subsample,
plus a stress test where only part of the query is homologous (chimeric queries)."""
import numpy as np
from probalign import evaluate as ev, simulate
from common import load, dev, dev_subset, subset, make_searcher, run_searcher, save, save_per, SEEDINGS

seq, conf = load()
cut = int(0.8 * len(seq))
qs = subset(dev(), dev_subset(60))
CFG = {  # name: (scheme, seeding, rescore)
    "v2 full: adapt-k7 seeds + marginal scores + glocal rerank": ("marginal", "adapt-k7", "glocal"),
    "  - glocal rerank (= v1 pBLAST-sensitive)": ("marginal", "adapt-k7", None),
    "  - marginal scores (ML scores, still glocal)": ("ml", "adapt-k7", "glocal"),
    "  - adaptive wildcard (plain ML 7-mers)": ("marginal", "ml-k7", "glocal"),
    "  - short seeds (fam-w9 spaced family, 14x fewer seed hits)": ("marginal", "fam-w9", "glocal"),
    "  - all three (ML 7-mers, ML scores, local) = control": ("ml", "ml-k7", None),
}
ses = {n: make_searcher(sc, 0.1, evalue=100.0, rescore=rs, **SEEDINGS[sd]) for n, (sc, sd, rs) in CFG.items()}
res = {}
per = {}
for n, se in ses.items():
    se.search(qs["queries"][0])
    hits, infos, spq = run_searcher(se, qs["queries"])
    s, p = ev.evaluate(hits, qs)
    per[n] = np.array([x["top1"] for x in p])
    res[n] = dict(top1=s["top1"], ci=s["top1_ci"], ms=spq * 1e3)
    save_per(f"p6/{len(per)}.npz", p)
full = per[list(CFG)[0]]
print("ablation on 1920 dev queries (paired vs full v2: full-only / variant-only, p)")
for n in CFG:
    r = ev.mcnemar(full, per[n])
    res[n]["vs_full"] = r
    print(f"{n:62s} top1={res[n]['top1']:.4f} [{res[n]['ci'][0]:.3f},{res[n]['ci'][1]:.3f}]  {r[0]:3d}/{r[1]:3d} p={r[2]:.3g}   {res[n]['ms']:.1f} ms/q")
mc = np.array([conf[s:e].mean() for s, e in zip(qs["start"], qs["end"])])
qq = np.quantile(mc, [0, .25, .5, .75, 1])
print("top1 by origin-confidence quartile (lowest..highest):")
for n in CFG:
    print(f"{n:62s} " + "  ".join(f"{per[n][(mc >= qq[i]) & ((mc < qq[i + 1]) | (i == 3))].mean():.3f}" for i in range(4)))
print("by cell (length x mu), full v2 minus v1:")
v1 = per[list(CFG)[1]]
for L in (30, 50, 100, 200):
    print(f"  {L:3d}: " + "  ".join(f"mu={u:g}: {full[(qs['length'] == L) & (qs['mu'] == u)].mean():.3f} ({full[(qs['length'] == L) & (qs['mu'] == u)].mean() - v1[(qs['length'] == L) & (qs['mu'] == u)].mean():+.3f})" for u in (0, 0.05, 0.1, 0.2)))
# stress test: chimeric queries (a random flank appended; only part of the query is homologous)
print("stress test: chimeric queries (random non-homologous flank on one end; truth = homologous part)")
stress = {}
for frac in (0.0, 0.15, 0.3, 0.5):
    rng = np.random.default_rng(777)
    parts = [simulate.simulate_queries(seq, conf, 300, L, rng, region=(0, cut), mu=0.1) for L in (30, 50)]
    q0 = {"queries": sum((x["queries"] for x in parts), []), **{k: np.concatenate([x[k] for x in parts]) for k in ("start", "end", "strand")}}
    qc = []
    for q in q0["queries"]:
        fl = rng.integers(0, 4, int(round(frac * len(q) / (1 - frac)))).astype(np.uint8) if frac > 0 else np.zeros(0, dtype=np.uint8)
        qc.append(np.concatenate([fl, q]) if rng.random() < 0.5 else np.concatenate([q, fl]))
    q0["queries"] = qc
    row = {}
    for n in list(CFG)[:2]:
        hits, _, _ = run_searcher(ses[n], qc)
        row[n] = np.array([x["top1"] for x in ev.evaluate(hits, q0)[1]])
    a, b = row[list(CFG)[0]], row[list(CFG)[1]]
    r = ev.mcnemar(a, b)
    stress[frac] = dict(v2=float(a.mean()), v1=float(b.mean()), mcnemar=r)
    print(f"  non-homologous fraction {frac:.2f}: v2 (glocal) {a.mean():.4f}   v1 (local) {b.mean():.4f}   v2-only/v1-only {r[0]}/{r[1]} p={r[2]:.3g}", flush=True)
save("p6_ablation.json", {"ablation": res, "stress": stress})
