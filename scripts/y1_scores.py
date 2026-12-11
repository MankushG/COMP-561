"""Dump per-query scores and ranked-hit outcomes for positives (dev/val sets) and nulls (nullc, nullval, nullrev).
usage: y1_scores.py METHOD [--no-null] [family ...]   METHOD in v9, v7, control, blast, bt2_vsl, bt2_vsl_l10, bt2_s1, a_* (final_method ablations)"""
import hashlib, sys, time
from math import comb
import numpy as np
from probalign import evaluate as ev
from common import RES
import team_common as tc, final_method as fm
from probalign import bowtie2 as bt

OUT = RES / "team" / "eval2" / "scores"
KS = (1, 3, 5, 10)
NULLS = ("nullc", "nullval", "nullrev")
KEEP = 20


def topk_credit(score, ok, k):
    """Expected credit that a correct hit is among the first k under random tie-breaking (ties: |diff| <= 1e-6)."""
    order = np.argsort(-score, kind="stable")
    s, o = score[order], ok[order]
    i, above = 0, 0
    while i < len(s) and above < k:
        j = i
        while j < len(s) and abs(s[j] - s[i]) <= 1e-6:
            j += 1
        g, c, r = j - i, int(o[i:j].sum()), k - above
        if c:
            return 1.0 if r >= g else 1.0 - comb(g - c, r) / comb(g, r)
        above += g
        i = j
    return 0.0


def summarise(hits, qs, positive):
    n = len(hits)
    top = np.full(n, -np.inf)
    cred = np.zeros(n)
    topk = np.zeros((n, len(KS)))
    sc = np.full((n, KEEP), -np.inf)
    okk = np.zeros((n, KEEP), dtype=bool)
    nh = np.zeros(n, dtype=np.int32)
    for i, h in enumerate(hits):
        nh[i] = len(h)
        if not len(h):
            continue
        top[i] = h["score"].max()
        if positive:
            ts, te, tst = int(qs["start"][i]), int(qs["end"][i]), int(qs["strand"][i])
            ok = np.array([ev.is_correct(x["gstart"], x["gend"], x["strand"], ts, te, tst) for x in h])
            t = h[h["score"] >= top[i] - 1e-9]
            cred[i] = ev.score_query(t, ts, te, tst)["top1"]
            topk[i] = [topk_credit(h["score"], ok, k) for k in KS]
        else:
            ok = np.zeros(len(h), dtype=bool)
        o = np.argsort(-h["score"], kind="stable")[:KEEP]
        sc[i, :len(o)] = h["score"][o]
        okk[i, :len(o)] = ok[o]
    extra = {k: qs[k] for k in ("start", "end", "strand", "length", "mu", "indel", "kind", "flank", "hom") if k in qs}
    return dict(top=top, cred=cred, topk=topk, ks=np.array(KS), sc=sc, ok=okk, nhits=nh, **extra)


def bt2_runner(preset):
    bt.ensure_index(bt.ROOT / "results" / "blastdb" / "mlgenome.fa")
    return lambda qs: bt.run_bowtie2(qs, preset)


def methods():
    refs = fm.references()
    return {"v9": (tc.v9, False, lambda f: f"{f['scheme']}|ba={f['burst_alpha']}"),
            "v7": (tc.v7, False, lambda f: f["scheme"]),
            "control": (refs["control (ML sequence, k=7, local)"], False, lambda f: "fixed"),
            "blast": (fm.blast_runner, True, lambda f: "blast"),
            **{n: (lambda fam, n=n: bt2_runner(n), True, lambda f, n=n: n) for n in bt.PRESETS},
            **{n: (f, False, lambda fm_: f"{fm_['scheme']}|ba={fm_['burst_alpha']}") for n, f in ABL.items()}}


ABL = {"a_noclip": lambda fam: tc.v9(fam, clip=None), "a_noburst": lambda fam: tc.v9(fam, burst_alpha=0.0),
       "a_local": lambda fam: tc.v9(fam, rescore=None), "a_nonull": lambda fam: tc.v9(fam, nulladj=False),
       "a_ml": lambda fam: tc.v9(fam, scheme="ml", burst_alpha=0.0), "a_jc": lambda fam: tc.v9(fam, scheme="marginal")}


def main():
    name = sys.argv[1]
    nonull = "--no-null" in sys.argv
    fams = [a for a in sys.argv[2:] if a != "--no-null"] or ["orig", "real", "sim3", "chim"]
    factory, batch, mkey = methods()[name]
    OUT.mkdir(parents=True, exist_ok=True)
    F = tc.families()
    runners = {}
    for fn in fams:
        fam = F[fn]
        key = mkey(fam)
        if key not in runners:
            runners[key] = tc._runner(factory, fam, batch)
        run = runners[key]
        mk = hashlib.md5(key.encode()).hexdigest()[:6]
        jobs = [(s, True, OUT / f"{name}__{s}.npz") for s in fam["sets"]]
        jobs += [] if nonull else [(s, False, OUT / f"{name}__{s}__{mk}.npz") for s in NULLS]
        for s, pos, f in jobs:
            if f.exists():
                continue
            qs = tc.qset(s)
            t = time.perf_counter()
            hits = run(qs["queries"])
            ms = (time.perf_counter() - t) / len(hits) * 1e3
            np.savez_compressed(f, **summarise(hits, qs, pos), ms=ms, model_key=key)
            print(f"{name} {fn} {s} n={len(hits)} {ms:.1f} ms/q -> {f.name}", flush=True)


if __name__ == "__main__":
    main()
