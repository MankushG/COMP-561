"""Evaluation harness. A method is `run(queries) -> list of HIT arrays` (score = ranking score).
Primary score = top-1 sensitivity at 1% FPR (threshold calibrated on devsets/null.npz); see probalign/metric.py."""
import json, time
import numpy as np
from probalign import evaluate as ev, metric, simulate
from common import ROOT, RES, dev, dev_subset, subset, run_searcher

ALPHA = 0.01
_sets = {}
def qset(name):
    if name not in _sets:
        if name == "dev":
            _sets[name] = subset(dev(), dev_subset(60))
        else:
            from probalign import qio
            _sets[name] = qio.load_queryset(ROOT / "devsets" / f"{name}.npz")
    return _sets[name]

def searcher_run(se):
    return lambda queries: run_searcher(se, queries)[0]

def evaluate_method(name, run, sets=("dev",), force=False):
    """Returns {set: per-query sensitivity array}; caches in results/loop/."""
    out = {}
    D = RES / "loop"
    D.mkdir(exist_ok=True)
    tag = name.replace(" ", "_").replace("/", "-")
    fn = D / f"{tag}__null.npz"
    if fn.exists() and not force:
        z = np.load(fn)
        Ls, th = z["Ls"], z["th"]
        fpr = float(z["fpr"])
    else:
        nq = qset("null")
        nh = run(nq["queries"])
        tops = {}
        for h, m in zip(nh, nq["length"]):
            tops.setdefault(int(m), []).append(h["score"].max() if len(h) else -np.inf)
        Ls, th = metric.calibrate_thresholds(tops, ALPHA)
        fpr = metric.false_positive_rate(nh, nq["queries"], Ls, th)
        np.savez(fn, Ls=Ls, th=th, fpr=fpr)
    summ = {"thresholds": dict(zip(Ls.astype(int).tolist(), np.round(th, 2).tolist())), "null_fpr": fpr}
    for s in sets:
        f = D / f"{tag}__{s}.npz"
        if f.exists() and not force:
            z = np.load(f)
            sens, raw, ms = z["sens"], z["raw"], float(z["ms"])
        else:
            qs = qset(s)
            t = time.perf_counter()
            hits = run(qs["queries"])
            ms = (time.perf_counter() - t) / len(hits) * 1e3
            sens = metric.sensitivity_at_fpr(hits, qs["queries"], qs, Ls, th)
            raw = np.array([p["top1"] for p in ev.evaluate(hits, qs)[1]])
            np.savez(f, sens=sens, raw=raw, ms=ms)
        out[s] = sens
        summ[s] = dict(sens=float(sens.mean()), ci=ev.wilson_ci(sens.sum(), len(sens)), raw_top1=float(raw.mean()), ms=ms)
        print(f"{name:44s} [{s:6s}] sens@1%FPR={sens.mean():.4f} [{summ[s]['ci'][0]:.4f},{summ[s]['ci'][1]:.4f}]  raw top1={raw.mean():.4f}  {ms:.1f} ms/q  thr={summ['thresholds']}", flush=True)
    (D / f"{tag}.json").write_text(json.dumps(summ, default=float))
    return out

def compare(a, b, label=""):
    r = ev.mcnemar(a, b)
    print(f"   paired {label}: {r[0]} / {r[1]}  p={r[2]:.3g}  (delta {a.mean() - b.mean():+.4f})", flush=True)
    return r

def breakdown(sens, s="dev"):
    qs = qset(s)
    return {f"{int(L)}bp": [round(float(sens[(qs['length'] == L) & (qs['mu'] == u)].mean()), 3) for u in (0, .05, .1, .2)] for L in (30, 50, 100, 200)}


def error_categories(name, run, s="dev"):
    """Per-query outcome under the calibrated threshold of `name`:
    0 correct top hit above threshold | 1 correct top hit but below threshold (not significant)
    2 true locus among hits but another ranked first | 3 true locus not among hits."""
    tag = name.replace(" ", "_").replace("/", "-")
    z = np.load(RES / "loop" / f"{tag}__null.npz")
    Ls, th = z["Ls"], z["th"]
    qs = qset(s)
    hits = run(qs["queries"])
    cat = np.full(len(hits), 3)
    for i, (h, q) in enumerate(zip(hits, qs["queries"])):
        if len(h) == 0:
            continue
        ok = np.array([ev.is_correct(x["gstart"], x["gend"], x["strand"], qs["start"][i], qs["end"][i], qs["strand"][i]) for x in h])
        if not ok.any():
            continue
        b = np.argmax(h["score"])
        cat[i] = 2 if not ok[b] else (0 if h["score"][b] > metric.threshold_for(len(q), Ls, th) else 1)
    return cat, hits


# multi-process runner (fork): the method object is inherited, not pickled
import multiprocessing as mp
_FN = None
_QS = None
def _work(span):
    a, b = span
    return [_FN(q) for q in _QS[a:b]]

def parallel_run(fn, nproc=None, chunk=40):
    """fn(query) -> HIT array. Returns run(queries) that evaluates fn over queries in forked workers."""
    import os
    nproc = nproc or int(os.environ.get("TEAM_NPROC", 10))  # cap worker count if TEAM_NPROC is set
    def run(queries):
        global _FN, _QS
        _FN, _QS = fn, queries
        spans = [(a, min(a + chunk, len(queries))) for a in range(0, len(queries), chunk)]
        with mp.get_context("fork").Pool(nproc) as pool:
            parts = pool.map(_work, spans)
        return [h for p in parts for h in p]
    return run

def psearcher(se, nproc=10):
    se.search(np.zeros(40, dtype=np.uint8))  # compile before forking
    return parallel_run(se.search, nproc)
