"""Evaluate v7, earlier versions, ablations, and baselines on heldout3/."""
import hashlib, json, sys, time
import numpy as np
import v6
from probalign import evaluate as ev, metric, blast, simulate
from common import ROOT, RES, load, dev, dev_subset, subset, make_searcher, SEEDINGS
from loop_common import parallel_run, psearcher, qset, ALPHA

dry = len(sys.argv) > 1 and sys.argv[1] == "--dry-run-dev"
seq, conf = load()
cut = int(0.8 * len(seq))
if dry:
    qs = subset(dev(), dev_subset(int(sys.argv[2])))
    out = RES / "final3_dryrun"
    region = (0, cut)
else:
    lock = ROOT / "heldout3" / "FINAL_EVAL.lock"
    if lock.exists():
        sys.exit("FINAL_EVAL.lock exists: the held-out evaluation has already been run. Refusing.")
    path = ROOT / "heldout3" / "test.npz"
    h = hashlib.sha256(path.read_bytes()).hexdigest()
    assert h == (ROOT / "heldout3" / "SHA256SUMS").read_text().split()[0], "held-out set was modified"
    lock.write_text(f"started {time.ctime()} sha256 {h}\n")
    qs = simulate.load_queryset(path)
    out = RES / "final3"
    region = (cut, len(seq))
out.mkdir(exist_ok=True)
nq = qset("null")  # calibration null (dev region)
rng = np.random.default_rng(31337)
fresh = []  # fresh null from the evaluated region
for m in (30, 50, 100, 200):
    fresh += [rng.permutation(seq[s:s + m]) for s in rng.integers(region[0], region[1] - m, 1000)]

db = blast.make_db(seq)
S = lambda **kw: psearcher(make_searcher(**kw))
B = lambda **kw: parallel_run(v6.build("marginal", **kw).search)
METHODS = {
    "BLAST-w7": lambda q: blast.run_blast(db, q, task="blastn-w7", evalue=1000.0, threads=10),
    "control (ML sequence, k=7, local)": S(scheme="ml", mu_s=0.1, evalue=100.0, **SEEDINGS["ml-k7"]),
    "v1 (marginal, adaptive seeds, local)": S(scheme="marginal", mu_s=0.1, evalue=100.0, **SEEDINGS["adapt-k7"]),
    "v2 (+ glocal re-rank)": S(scheme="marginal", mu_s=0.1, evalue=100.0, rescore="glocal", **SEEDINGS["adapt-k7"]),
    "v3 (+ uniqueness margin)": S(scheme="marginal", mu_s=0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"]),
    "v5 (+ composition-aware null)": B(short=False, margin=0.5),
    "v6 (+ short-query candidates)": B(margin=0.5),
    "v7 (- margin) PRIMARY": B(margin=0.0, prune=0.3),
    "v7 - null adjustment": B(margin=0.0, nulladj=False),
    "v7 - glocal re-rank (local scores)": B(margin=0.0, rescore=None),
    "v7 - short-query candidates": B(margin=0.0, short=False),
    "v7 - adaptive wildcard": B(margin=0.0, wildcard=False),
    "v7 - uncertainty model (ML scores)": parallel_run(v6.build("ml", margin=0.0).search),
}
PRIMARY = "v7 (- margin) PRIMARY"
summ, SENS, TH = {}, {}, {}

def run_method(name, run):
    t0 = time.perf_counter()
    nh = run(nq["queries"])
    tops = {}
    for h, m in zip(nh, nq["length"]):
        tops.setdefault(int(m), []).append(h["score"].max() if len(h) else -np.inf)
    Ls, th = metric.calibrate_thresholds(tops, ALPHA)
    TH[name] = (Ls, th)
    hits = run(qs["queries"])
    sens = metric.sensitivity_at_fpr(hits, qs["queries"], qs, Ls, th)
    raw = np.array([p["top1"] for p in ev.evaluate(hits, qs)[1]])
    fpr = metric.false_positive_rate(run(fresh), fresh, Ls, th)
    cells = {f"{int(L)}bp": [round(float(sens[(qs["length"] == L) & (qs["mu"] == u)].mean()), 4) for u in (0, .05, .1, .2)] for L in (30, 50, 100, 200)}
    SENS[name] = sens
    summ[name] = dict(sens=float(sens.mean()), ci=ev.wilson_ci(sens.sum(), len(sens)), raw_top1=float(raw.mean()), raw_ci=ev.wilson_ci(raw.sum(), len(raw)),
                      fresh_null_fpr=fpr, thresholds=dict(zip(Ls.astype(int).tolist(), np.round(th, 2).tolist())), cells=cells, n=len(sens))
    np.savez(out / (name.split(" (")[0].replace(" ", "_").replace("/", "-") + ".npz"), sens=sens, raw=raw, length=qs["length"], mu=qs["mu"])
    (out / "summary.json").write_text(json.dumps(summ, default=float, indent=1))
    s = summ[name]
    print(f"{name:38s} sens@1%FPR={s['sens']:.4f} [{s['ci'][0]:.4f},{s['ci'][1]:.4f}]  raw top1={s['raw_top1']:.4f}  fresh-null FPR={fpr:.4f}  ({time.perf_counter() - t0:.0f}s)", flush=True)

for name, run in METHODS.items():
    run_method(name, run)

# secondary: hybrid of the glocal (v7) and local statistics, each on its own calibrated scale (N17)
G = v6.build("marginal", margin=0.0, prune=0.3)
Lc = v6.build("marginal", margin=0.0, rescore=None)
TG, TL = TH[PRIMARY], TH["v7 - glocal re-rank (local scores)"]
def hybrid(q):
    best = None
    for h, T in ((G.search(q), TG), (Lc.search(q), TL)):
        if len(h) == 0:
            continue
        h = h[:1].copy()
        h["score"] -= metric.threshold_for(len(q), *T)
        if best is None or h["score"][0] > best["score"][0]:
            best = h
    return best if best is not None else np.zeros(0, dtype=ev.HIT_DTYPE)
run_method("hybrid glocal/local (robust mode)", parallel_run(hybrid))

print("\npaired McNemar, primary vs each (primary-only wins / other-only wins):")
for name in summ:
    if name == PRIMARY:
        continue
    r = ev.mcnemar(SENS[PRIMARY], SENS[name])
    summ[name]["vs_primary"] = r
    print(f"   v7 vs {name:38s} {r[0]:4d} / {r[1]:4d}  p={r[2]:.3g}  delta={SENS[PRIMARY].mean() - SENS[name].mean():+.4f}")
print("\nper-cell sensitivity (rows: length; columns: mu = 0, .05, .1, .2)")
for name in ("BLAST-w7", "v3 (+ uniqueness margin)", PRIMARY):
    print(f"   {name}: {summ[name]['cells']}")
(out / "summary.json").write_text(json.dumps(summ, default=float, indent=1))
if not dry:
    with open(lock, "a") as f:
        f.write(f"finished {time.ctime()}\n")
print("done")
