"""Z5: anchor- and insertion-event-clustered paired bootstrap for the R1/R2 human chr22 comparisons.
Re-runs the R1/R2 methods with their saved calibrations, checks the means against the saved R1/R2 JSON,
saves per-query credit with cluster ids, then bootstraps clusters. usage: z5_human_cluster.py [B]"""
import json, sys
import numpy as np
from scipy.stats import norm
from probalign import metric
from r1_real_human import human_query_sets
from r2_real_human_chimera import junction_query_set
import team_common as tc, final_method as fm

OUT = tc.RES / "team" / "eval2" / "z5"
DIAG = tc.RES / "team" / "diag"


def credit(cal_name, fac, fam, owner, batch, nk, qs):
    Ls, th, run = tc.calibrate(cal_name, fac, fam, owner=owner, batch=batch, null_key=nk)
    run = run or tc._runner(fac, fam, batch)
    return metric.sensitivity_at_fpr(run(qs["queries"]), qs["queries"], qs, Ls, th)


def r1_data(r1):
    _, _, syn, _, qs = human_query_sets()
    est = r1["estimates"]
    fam = dict(name="real_human", scheme=f"evo:kappa={est['kappa_hat']:.2f},cpg={est['cpg_hat']:.2f}", burst_alpha=est["alpha_used"])
    ctl = fm.references()["control (ML sequence, k=7, local)"]
    M = {"v9 (real-estimated)": ("v9 (real-estimated)", fm.FINAL, "real_human", False, None),
         "v9 - evolutionary (JC)": ("v9 - evolutionary (JC)", lambda f: tc.v9(f, scheme="marginal"), "real_human", False, None),
         "v9 - uncertainty (ML)": ("v9 - uncertainty (ML)", lambda f: tc.v9(f, scheme="ml", burst_alpha=0.0), "real_human", False, "fixed"),
         "v9 - glocal (local)": ("v9 - glocal (local)", lambda f: tc.v9(f, rescore=None), "real_human", False, None),
         "v7 (real-estimated)": ("v7 (real-estimated)", tc.v7, "real_human", False, None),
         "control (ML k=7 local)": ("control (ML sequence, k=7, local)", ctl, "final4", False, "fixed"),
         "NCBI blastn word 7": ("NCBI blastn word 7", fm.blast_runner, "final4", True, "blast")}
    mid = (qs["start"] + qs["end"]) // 2
    cid = np.full(len(mid), -1)
    for k, (_, g0, g1, *_r) in enumerate(syn):
        cid[(mid >= g0 - 10) & (mid < g1 + 10) & (cid < 0)] = k
    assert (cid >= 0).all()
    return qs, fam, M, cid


def r2_data(r1):
    qs, _, _ = junction_query_set()
    est = r1["estimates"]
    fam = dict(name="real_human", scheme=f"evo:kappa={est['kappa_hat']:.2f},cpg={est['cpg_hat']:.2f}", burst_alpha=0.0)
    ctl = fm.references()["control (ML sequence, k=7, local)"]
    M = {"v9 (Bayesian clip)": ("v9 (real-estimated)", fm.FINAL, "real_human", False, None),
         "v7 (hard glocal)": ("v7 (real-estimated)", tc.v7, "real_human", False, None),
         "v9 - glocal (local)": ("v9 - glocal (local)", lambda f: tc.v9(f, rescore=None), "real_human", False, None),
         "control (ML k=7 local)": ("control (ML sequence, k=7, local)", ctl, "final4", False, "fixed"),
         "BLAST-w7": ("NCBI blastn word 7", fm.blast_runner, "final4", True, "blast")}
    _, cid = np.unique(qs["event"], return_inverse=True)
    _, jid = np.unique(qs["junction"], return_inverse=True)
    return qs, fam, M, cid, jid


def boot(a, b, cid, B, rng):
    nc = cid.max() + 1
    sa, sb = np.bincount(cid, a, nc), np.bincount(cid, b, nc)
    n = np.bincount(cid, minlength=nc).astype(float)
    idx = rng.integers(0, nc, size=(B, nc))
    d = 100 * (sa[idx].sum(1) - sb[idx].sum(1)) / n[idx].sum(1)
    est = 100 * (a.mean() - b.mean())
    sd = d.std(ddof=1)
    p_boot = min(1.0, 2 * min((np.sum(d <= 0) + 1) / (B + 1), (np.sum(d >= 0) + 1) / (B + 1)))
    return dict(est_pts=float(est), ci=np.percentile(d, [2.5, 97.5]).tolist(), sd=float(sd), p_boot=float(p_boot),
                p_z=float(2 * norm.sf(abs(est) / sd)) if sd > 0 else None, n_clusters=int(nc),
                wins=int(((a - b) > 0).sum()), losses=int(((a - b) < 0).sum()))


def main():
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    OUT.mkdir(parents=True, exist_ok=True)
    r1 = json.loads((DIAG / "r1_real_human.json").read_text())
    r2 = json.loads((DIAG / "r2_real_human_chimera.json").read_text())
    res = {"meta": dict(B=B, seed=561, note="paired percentile cluster bootstrap; R1 clusters = syntenic anchors, "
                                            "R2 clusters = insertion events (both edges together); iid McNemar from R1/R2 for comparison")}
    for tag, ref, ref_v9 in (("r1", r1, "v9 (real-estimated)"), ("r2", r2, "v9 (Bayesian clip)")):
        if tag == "r1":
            qs, fam, M, cid = r1_data(r1)
            extra = {}
        else:
            qs, fam, M, cid, jid = r2_data(r1)
            extra = {"junction_cluster": jid}
        f = OUT / f"{tag}_per_query.npz"
        S = dict(np.load(f)) if f.exists() else {}
        for name, args in M.items():
            key = name.replace(" ", "_")
            if key not in S:
                S[key] = credit(args[0], args[1], fam, args[2], args[3], args[4], qs)
                np.savez(f, cluster=cid, length=qs["length"], **extra, **S)
            saved = ref["methods"][name]["sens"]
            assert np.isclose(S[key].mean(), saved), (tag, name, S[key].mean(), saved)
            print(tag, name, round(float(S[key].mean()), 4), "matches saved", flush=True)
        rng = np.random.default_rng(561)
        v9 = S[ref_v9.replace(" ", "_")]
        out = {}
        for name in M:
            if name == ref_v9:
                continue
            out[name] = boot(v9, S[name.replace(" ", "_")], cid, B, rng)
            if tag == "r2":
                out[name]["by_junction_edge"] = boot(v9, S[name.replace(" ", "_")], jid, B, rng)
            if tag == "r1":
                out[name]["by_length"] = {int(L): boot(v9[qs["length"] == L], S[name.replace(" ", "_")][qs["length"] == L],
                                                       np.unique(cid[qs["length"] == L], return_inverse=True)[1], B, rng)
                                          for L in (30, 50, 100, 200)}
            print(tag, "v9 vs", name, {k: out[name][k] for k in ("est_pts", "ci", "p_boot", "wins", "losses", "n_clusters")}, flush=True)
        res[tag] = out
    (OUT / "z5_human_cluster.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
