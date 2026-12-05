"""Evaluation harness for the four query families (orig, real, sim3, chim)."""
import hashlib, json, os, time
from functools import lru_cache
import numpy as np
from probalign import evaluate as ev, metric, simulate, regions, qio
from common import ROOT, RES, load, dev, dev_subset, subset
from loop_common import parallel_run

NPROC = min(4, int(os.environ.get("TEAM_NPROC", "4")))
os.environ["TEAM_NPROC"] = str(NPROC)
ALPHA = 0.01
RESV = np.load(ROOT / "devsets" / "reserved4.npy")
EVO2 = "evo:kappa=2.97,cpg=4.55"  # estimated from train2 (t1_estimate.py)
_NEW = ("train1", "train3", "dev3", "devval3", "trainchim", "devchim", "devvalchim", "nullc", "nullval", "nullrev")
_OLD = ("dev", "devval", "dev2", "devval2", "train2", "dev_g2", "devval_g2", "train_g2")


def evo3():
    f = RES / "team" / "evo3.json"  # estimated from train3 (team_estimate.py)
    d = json.loads(f.read_text())
    return f"evo:kappa={round(d['kappa'], 2)},cpg={round(d['cpg_factor'], 2)}"


def burst_alpha(fname):
    f = RES / "team" / "burst_alpha.json"
    if not f.exists():
        return 0.0
    d = json.loads(f.read_text())
    a = float(d.get(fname, {}).get("alpha_hat", 0.0))
    return round(a, 2) if a >= 0.05 else 0.0


def families():
    return {"orig": dict(name="orig", sets=("dev", "devval"), train="train1", scheme="marginal", burst_alpha=burst_alpha("orig")),
            "real": dict(name="real", sets=("dev2", "devval2"), train="train2", scheme=EVO2, burst_alpha=burst_alpha("real")),
            "sim3": dict(name="sim3", sets=("dev3", "devval3"), train="train3", scheme=evo3(), burst_alpha=burst_alpha("sim3")),
            "chim": dict(name="chim", sets=("devchim", "devvalchim"), train="trainchim", scheme="marginal", burst_alpha=0.0)}


@lru_cache(maxsize=None)
def qset(name):
    """Clean query set by name. Old sets are filtered to drop origins overlapping the reserved chunks."""
    if name not in _NEW + _OLD:
        raise ValueError(f"unknown or forbidden set {name!r} (held-out sets cannot be loaded here)")
    qs = subset(dev(), dev_subset(60)) if name == "dev" else qio.load_queryset(ROOT / "devsets" / f"{name}.npz")
    if name in _OLD:
        keep = np.nonzero(~regions.overlaps(RESV, qs["start"], qs["end"]))[0]
        qs = subset(qs, keep)
    return qs


def allowed_intervals():
    """Dev region minus reserved chunks: the only place tuning/training/null sequences may come from."""
    return regions.complement(RESV, 0, int(0.8 * len(load()[0])))


def null_segments(m, n, rng, kind="shuffled"):
    """n fresh null queries of length m from the clean dev region ('shuffled' or 'reversed' genomic segments)."""
    seq, _ = load()
    iv = allowed_intervals()
    out = []
    for _ in range(n):
        a, b = regions.sample_interval(iv, m, rng)
        s = int(rng.integers(a, b - m + 1))
        x = seq[s:s + m]
        out.append(rng.permutation(x) if kind == "shuffled" else x[::-1].copy())
    return out


def _tag(name):
    return name.replace(" ", "_").replace("/", "-")


def _runner(factory, fam, batch):
    f = factory(fam)
    return f if batch else parallel_run(f, NPROC)


def calibrate(name, factory, fam, owner="lead", force=False, batch=False, null_key=None, runner=None):
    """Thresholds (per null length) for 1% FPR on nullc, cached per (method, null_key); null_key defaults to the scheme."""
    D = RES / "team" / owner
    D.mkdir(parents=True, exist_ok=True)
    key = hashlib.md5((null_key or fam["scheme"]).encode()).hexdigest()[:6]
    fn = D / f"{_tag(name)}__null_{key}.npz"
    if fn.exists() and not force:
        z = np.load(fn)
        return z["Ls"], z["th"], runner
    runner = runner or _runner(factory, fam, batch)
    nq = qset("nullc")
    nh = runner(nq["queries"])
    tops = {}
    for h, m in zip(nh, nq["length"]):
        tops.setdefault(int(m), []).append(h["score"].max() if len(h) else -np.inf)
    Ls, th = metric.calibrate_thresholds(tops, ALPHA)
    np.savez(fn, Ls=Ls, th=th)
    return Ls, th, runner


def evaluate(name, factory, fams=("orig", "real", "sim3", "chim"), which=(0, 1), owner="lead", force=False, batch=False,
             null_key=None, quiet=False):
    """Run a method on the dev (which=0) and/or validation (which=1) set of each family.
    Returns {set_name: per-query 0/1 array}. Results are cached in results/team/<owner>/ under the method name:
    CHANGE THE NAME (or force=True) WHENEVER THE METHOD CHANGES."""
    out = {}
    D = RES / "team" / owner
    D.mkdir(parents=True, exist_ok=True)
    F = families()
    summ = {}
    for fname in fams:
        fam = F[fname]
        runner = None
        cal = None
        for w in which:
            s = fam["sets"][w]
            f = D / f"{_tag(name)}__{s}.npz"
            if f.exists() and not force:
                z = np.load(f)
                sens, raw, ms = z["sens"], z["raw"], float(z["ms"])
            else:
                if cal is None:
                    Ls, th, runner = calibrate(name, factory, fam, owner, force, batch, null_key and null_key(fam))
                    cal = (Ls, th)
                runner = runner or _runner(factory, fam, batch)
                qs = qset(s)
                t = time.perf_counter()
                hits = runner(qs["queries"])
                ms = (time.perf_counter() - t) / len(hits) * 1e3
                sens = metric.sensitivity_at_fpr(hits, qs["queries"], qs, *cal)
                raw = np.array([p["top1"] for p in ev.evaluate(hits, qs)[1]])
                np.savez(f, sens=sens, raw=raw, ms=ms)
            out[s] = sens
            ci = ev.wilson_ci(sens.sum(), len(sens))
            summ[s] = dict(sens=float(sens.mean()), ci=ci, raw_top1=float(raw.mean()), n=len(sens), wall_ms=ms)
            if not quiet:
                print(f"{name:40s} [{fname:4s} {s:10s}] sens@1%FPR={sens.mean():.4f} [{ci[0]:.4f},{ci[1]:.4f}]  raw top1={raw.mean():.4f}  n={len(sens)}  {ms:.1f} ms/q wall", flush=True)
    fj = D / f"{_tag(name)}.json"
    old = json.loads(fj.read_text()) if fj.exists() else {}
    old.update(summ)
    fj.write_text(json.dumps(old, default=float))
    return out


def realised_fpr(name, factory, fams=("orig",), owner="lead", batch=False, null_key=None):
    """Realised FPR on nulls never used for calibration: nullval (shuffled) and nullrev (reversed genomic).
    NOTE (audit A1): this only prints and returns; callers must save the result (see scripts/a1_x10_fpr.py), and any
    comparison must use the same nulls for both methods."""
    F = families()
    out = {}
    for fname in fams:
        fam = F[fname]
        Ls, th, runner = calibrate(name, factory, fam, owner, False, batch, null_key and null_key(fam))
        runner = runner or _runner(factory, fam, batch)
        for ns in ("nullval", "nullrev"):
            nq = qset(ns)
            out[(fname, ns)] = metric.false_positive_rate(runner(nq["queries"]), nq["queries"], Ls, th)
            print(f"{name:40s} [{fname:4s}] realised FPR on {ns}: {out[(fname, ns)]:.4f}", flush=True)
    return out


def compare(a, b, label=""):
    """Paired McNemar: (a-only wins, b-only wins, p)."""
    r = ev.mcnemar(a, b)
    print(f"   paired {label}: {r[0]} / {r[1]}  p={r[2]:.3g}  (delta {a.mean() - b.mean():+.4f})", flush=True)
    return r


def breakdown(sens, s, by=("length", "mu")):
    qs = qset(s)
    keys = sorted(set(zip(*[qs[k].tolist() for k in by])))
    return {k: round(float(sens[np.all([qs[b] == v for b, v in zip(by, k)], axis=0)].mean()), 3) for k in keys}


# reference methods (clean versions)
def v7(fam, **kw):
    """Previous baseline: v7-fast with the null model fitted on clean segments."""
    import v6
    a = dict(margin=0.0, prune=0.3, clean=True)
    a.update(kw)
    scheme = a.pop("scheme", fam["scheme"])
    return v6.build(scheme, **a).search


def v8(fam, **kw):
    """v7-fast + length-interpolated null fix (EXT-1) + flat soft-clipped glocal DP (clip=14, EXT-2)."""
    import v6
    a = dict(margin=0.0, prune=0.3, rescore="glocal", clean=True, bins=v6.BINS_FULL, interp=True, drop_logm=True, clip=14.0)
    a.update(kw)
    if a["rescore"] is None:
        a["clip"] = None
    scheme = a.pop("scheme", fam["scheme"])
    return v6.build(scheme, **a).search


def v9(fam, *, fast_sim3=False, **kw):
    """Final method: v7-fast + length-interpolated null (EXT-1) + Bayesian length-scaled soft-clipping C(m)=12+4*log2(m/50)
    (EXT-5) + self-estimated 2-state Markov burst-error DP (EXT-6) + banded Gotoh (EXT-8)."""
    import v6
    a = dict(margin=0.0, prune=0.3, rescore="glocal", clean=True, bins=v6.BINS_FULL, interp=True, drop_logm=True,
             clip=(12.0, 4.0), burst_alpha=fam.get("burst_alpha", 0.0), use_banded=True)
    a.update(kw)
    if a["rescore"] is None:
        a["clip"] = None
        a["burst_alpha"] = 0.0
    scheme = a.pop("scheme", fam["scheme"])
    model = v6.build(scheme, **a)
    if (fast_sim3 and not kw and fam.get("name") == "sim3"
            and scheme == evo3() and a["burst_alpha"] == burst_alpha("sim3")):
        searcher = model.base.pick(50)
        if searcher.burst is not None:
            searcher.burst_odds50 = tuple(np.exp2(scores.astype(float)) for scores in searcher.burst[:2])
    return model.search


def v9_human_placements(method="fusion"):
    """Return all top placements of accepted queries using the chr22 human calibration."""
    if method == "junction":
        from junction_ranker import placement_search
        return placement_search()
    if method not in ("v9", "fusion"):
        raise ValueError("method must be v9, fusion, or junction")
    from pilot_speech_background import background_correction, filler_candidate_scores, human_family

    family = human_family()
    model = v9(family).__self__
    lengths, thresholds, _ = calibrate("v9 (real-estimated)", v9, family, owner="real_human")
    if method == "fusion":
        filler_scores = np.tile(model.base.pick(50).S, (1, 5)) + background_correction()

    def place(q):
        q = np.ascontiguousarray(q, dtype=np.uint8)
        engine = model.base.pick(len(q))
        hits = engine.search(q)
        if not len(hits):
            return hits
        adjustment = model.predict(q)
        hits["score"] -= adjustment
        best = hits["score"].max()
        if best <= metric.threshold_for(len(q), lengths, thresholds):
            return hits[:0]
        top = hits[hits["score"] >= best - 1e-9]
        if method == "v9" or np.max(top["qend"] - top["qstart"]) >= .8 * len(q):
            return top
        peer = filler_candidate_scores(q, hits, engine, filler_scores, adjustment)
        hits["score"] = .5 * (hits["score"] + peer)
        return hits[hits["score"] >= hits["score"].max() - 1e-9]

    return place


def load_result(name, s, owner="lead"):
    return np.load(RES / "team" / owner / f"{_tag(name)}__{s}.npz")["sens"]
