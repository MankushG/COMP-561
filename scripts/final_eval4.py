"""Evaluate registered methods and baselines on heldout4/."""
import hashlib, json, os, sys, time
os.environ.setdefault("TEAM_NPROC", "4")
import numpy as np
from probalign import evaluate as ev, metric, simulate, qio
from common import ROOT, RES
import team_common as tc, final_method as fm

dry = len(sys.argv) > 1 and sys.argv[1] == "--dry-run-dev"
H4 = ROOT / "heldout4"
FAMS = tc.families()
if dry:
    out = RES / "final4_dryrun"
    sets = {f: tc.qset(FAMS[f]["sets"][0]) for f in FAMS}
    a, b = tc.qset("nullval"), tc.qset("nullrev")
    nullq = {"shuffled": a["queries"], "reversed": b["queries"]}
    if len(sys.argv) > 2:  # quick smoke test: N random queries per set (dry run only)
        from common import subset
        N = int(sys.argv[2])
        r = np.random.default_rng(0)
        sets = {f: subset(q, np.sort(r.choice(len(q["queries"]), N, replace=False))) for f, q in sets.items()}
        nullq = {k: [v[i] for i in r.choice(len(v), N, replace=False)] for k, v in nullq.items()}
else:
    lock = H4 / "FINAL_EVAL.lock"
    if lock.exists():
        sys.exit("FINAL_EVAL.lock exists: held-out set 4 has already been evaluated. Refusing.")
    want = dict(l.split()[::-1] for l in (H4 / "SHA256SUMS").read_text().splitlines())
    for f, h in want.items():
        assert hashlib.sha256((H4 / f).read_bytes()).hexdigest() == h, f"heldout4/{f} was modified"
    H4.chmod(0o755)
    lock.write_text(f"started {time.ctime()} sha256 verified\n")
    out = RES / "final4"
    sets = {f: qio.load_queryset(H4 / f"{f}.npz") for f in FAMS}
    nz = qio.load_queryset(H4 / "null.npz")
    nullq = {k: [q for q, t in zip(nz["queries"], nz["nullkind"]) if t == i] for i, k in enumerate(("shuffled", "reversed"))}
out.mkdir(exist_ok=True)
METHODS = {fm.FINAL_NAME: (fm.FINAL, False), **{k: (v, False) for k, v in fm.ablations().items()},
           **{k: (v, False) for k, v in fm.references().items()}, "NCBI blastn word 7": (fm.blast_runner, True)}
summ, SENS, fprc = {}, {}, {}
for name, (factory, batch) in METHODS.items():
    for f, fam in FAMS.items():
        if "FINAL - evolutionary" in name and fam["scheme"] == "marginal":
            continue  # ablation undefined for JC families
        if "FINAL - Markov burst" in name and fam.get("burst_alpha", 0.0) == 0.0:
            continue  # ablation undefined when alpha_hat == 0
        nk = "blast" if batch else ("fixed" if any(k in name for k in ("uncertainty", "v3", "control")) else None)
        Ls, th, runner = tc.calibrate(name, factory, fam, owner="final4_dry" if dry else "final4", batch=batch, null_key=nk)
        runner = runner or tc._runner(factory, fam, batch)
        qs = sets[f]
        t0 = time.perf_counter()
        hits = runner(qs["queries"])
        sens = metric.sensitivity_at_fpr(hits, qs["queries"], qs, Ls, th)
        raw = np.array([p["top1"] for p in ev.evaluate(hits, qs)[1]])
        key = (name, nk or fam["scheme"])
        if key not in fprc:
            fprc[key] = {k: metric.false_positive_rate(runner(v), v, Ls, th) for k, v in nullq.items()}
        SENS[(name, f)] = sens
        summ[f"{name} | {f}"] = dict(sens=float(sens.mean()), ci=ev.wilson_ci(sens.sum(), len(sens)), raw_top1=float(raw.mean()), n=len(sens), fpr=fprc[key])
        np.savez(out / f"{tc._tag(name)}__{f}.npz", sens=sens, raw=raw, **{k: qs[k] for k in ("length", "mu", "indel", "kind", "flank", "hom") if k in qs})
        (out / "summary.json").write_text(json.dumps(summ, default=float, indent=1))
        s = summ[f"{name} | {f}"]
        print(f"{name:44s} [{f:4s}] sens@1%FPR={s['sens']:.4f} [{s['ci'][0]:.4f},{s['ci'][1]:.4f}] raw={s['raw_top1']:.4f} "
              f"FPR shuffled/reversed={fprc[key]['shuffled']:.4f}/{fprc[key]['reversed']:.4f} ({time.perf_counter() - t0:.0f}s)", flush=True)
print("\npaired McNemar, FINAL vs each (FINAL-only / other-only):")
for (name, f), s in SENS.items():
    if name == fm.FINAL_NAME:
        continue
    r = ev.mcnemar(SENS[(fm.FINAL_NAME, f)], s)
    summ[f"{name} | {f}"]["vs_final"] = r
    print(f"   [{f:4s}] FINAL vs {name:44s} {r[0]:4d} / {r[1]:4d}  p={r[2]:.3g}  delta={SENS[(fm.FINAL_NAME, f)].mean() - s.mean():+.4f}")
(out / "summary.json").write_text(json.dumps(summ, default=float, indent=1))
if not dry:
    with open(lock, "a") as fh:
        fh.write(f"finished {time.ctime()}\n")
print("done")
