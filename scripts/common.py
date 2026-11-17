"""Shared helpers for loading data, building searchers, and saving results."""
import json, time
from functools import lru_cache
from pathlib import Path
import numpy as np
from probalign import genome, model, stats, sw, simulate

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
FIG = ROOT / "figures"
NULL_LENGTHS = (30, 50, 100, 200)


@lru_cache(maxsize=None)
def load():
    return genome.load_genome()


@lru_cache(maxsize=8)
def get_pssm(scheme, mu_s):
    seq, conf = load()
    if scheme.startswith("recal:"):  # marginal JC scores on re-calibrated confidences (results/recal_NAME.npy)
        return model.pssm_marginal(seq, np.load(RES / f"recal_{scheme[6:]}.npy"), mu_s)
    if scheme.startswith("evo:"):  # e.g. "evo:kappa=4,cpg=6"  (Kimura model, optional CpG factor)
        from probalign import submodel
        kw = dict(x.split("=") for x in scheme[4:].split(","))
        return submodel.pssm_evo(seq, conf, submodel.k2p_matrix(mu_s, float(kw.get("kappa", 1.0))), float(kw.get("cpg", 1.0)))
    return model.build_pssm(scheme, seq, conf, mu_s)


def get_stats(scheme, mu_s, go, ge, n_per=200, seed=12345):
    """Fit (lambda, K) on random queries scored exhaustively; cached on disk."""
    f = RES / "stats" / f"{scheme}_mu{mu_s:g}_go{go:g}_ge{ge:g}_n{n_per}.json"
    fm = f.with_name(f.stem + "_maxima.json")
    n = 2 * len(load()[0])
    if f.exists():
        d = json.loads(f.read_text())
    else:
        if fm.exists():
            mx = {int(k): np.array(v) for k, v in json.loads(fm.read_text()).items()}
        else:
            mx = stats.null_maxima(get_pssm(scheme, mu_s), go, ge, NULL_LENGTHS, n_per, np.random.default_rng(seed))
            fm.parent.mkdir(parents=True, exist_ok=True)
            fm.write_text(json.dumps({str(m): v.tolist() for m, v in mx.items()}))
        lam, K, beta = stats.fit_gumbel(mx, n)
        d = {"lam": lam, "K": K, "beta": beta, "n": n, "maxima": {str(m): v.tolist() for m, v in mx.items()}}
        f.write_text(json.dumps(d))
    return stats.KAStats(d["lam"], d["K"], d["n"], d["beta"]), d


@lru_cache(maxsize=None)
def dev():
    from probalign import qio
    return qio.load_queryset(ROOT / "devsets" / "dev.npz")


def dev_subset(per_cell, seed=0):
    """Indices of a stratified subsample of the dev set (per_cell queries per grid cell)."""
    d = dev()
    rng = np.random.default_rng(seed)
    cell = np.stack([d["length"], d["mu"], d["indel"]], axis=1)
    idx = []
    for c in np.unique(cell, axis=0):
        w = np.nonzero((cell == c).all(axis=1))[0]
        idx.append(rng.choice(w, size=min(per_cell, len(w)), replace=False))
    return np.sort(np.concatenate(idx))


def subset(qs, idx):
    out = {k: (v[idx] if isinstance(v, np.ndarray) else v) for k, v in qs.items() if k not in ("queries", "meta")}
    out["queries"] = [qs["queries"][i] for i in idx]
    return out


def run_exhaustive(S, queries, st, go, ge, evalue=10.0, chunk=600):
    out = []
    for a in range(0, len(queries), chunk):
        qs = queries[a:a + chunk]
        hs = sw.exhaustive_search(S, qs, go, ge, [st.min_score(len(q), evalue) for q in qs])
        for q, h in zip(qs, hs):
            if len(h):
                h["evalue"] = st.evalue(h["score"], len(q))
            out.append(h)
    return out


def run_searcher(se, queries):
    hits, infos = [], []
    t = time.perf_counter()
    for q in queries:
        h, info = se.search(q, return_info=True)
        hits.append(h)
        infos.append(info)
    return hits, infos, (time.perf_counter() - t) / max(1, len(queries))


def save(name, obj):
    f = RES / name
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(obj, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o)))
    return f


def per_arrays(per):
    """list of per-query dicts (evaluate.score_query) -> dict of arrays"""
    return {k: np.array([p[k] for p in per]) for k in per[0]}


def save_per(name, per, **extra):
    f = RES / name
    f.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(f, **per_arrays(per), **extra)


def cell_table(vals, qs, by=("length", "mu")):
    """mean of per-query values grouped by grid variables -> {(a, b): (mean, n)}"""
    keys = np.stack([qs[b] for b in by], axis=1)
    return {tuple(float(x) for x in c): (float(vals[(keys == c).all(axis=1)].mean()), int((keys == c).all(axis=1).sum()))
            for c in np.unique(keys, axis=0)}


def fmt_table(tab, title=""):
    rows = sorted({k[0] for k in tab})
    cols = sorted({k[1] for k in tab})
    s = f"{title}\n" + " " * 8 + "".join(f"{c:>8g}" for c in cols) + "\n"
    for r in rows:
        s += f"{r:>8g}" + "".join(f"{tab[(r, c)][0]:8.3f}" if (r, c) in tab else " " * 8 for c in cols) + "\n"
    return s


def make_searcher(scheme="marginal", mu_s=0.1, go=8.0, ge=1.5, index=None, xdrop=12.0, t_ungapped=20.0, max_gapped=30,
                  evalue=10.0, rescore=None, margin_w=0.0, **index_kw):
    """Searcher reporting hits with E <= evalue under the config's own fitted statistics."""
    from probalign.index import build_index
    from probalign.search import Searcher
    seq, conf = load()
    st, _ = get_stats(scheme, mu_s, go, ge)
    ix = index if index is not None else build_index(seq, conf, **index_kw)
    return Searcher(get_pssm(scheme, mu_s), ix, go=go, ge=ge, xdrop=xdrop, t_ungapped=t_ungapped,
                    min_score=lambda m: st.min_score(m, evalue), stats=st, max_gapped=max_gapped, rescore=rescore, margin_w=margin_w)


def seed_eval(ix, qs, rnd):
    """(seeded bool[n], mean random seed hits per query in rnd, both strands)."""
    from probalign.index import seed_hits
    from probalign.genome import revcomp
    seeded = np.zeros(len(qs["queries"]), dtype=bool)
    for i, q in enumerate(qs["queries"]):
        qp = q if qs["strand"][i] == 1 else revcomp(q)
        h = seed_hits(qp, ix)
        if len(h):
            ts, te = qs["start"][i], qs["end"][i]
            seeded[i] = ((np.abs(h[:, 1] - h[:, 0] - ts) <= 15) & (h[:, 1] >= ts) & (h[:, 1] < te)).any()
    cost = float(np.mean([len(seed_hits(q, ix)) + len(seed_hits(revcomp(q), ix)) for q in rnd]))
    return seeded, cost


def random_shapes(weight, max_span, n, seed=0):
    """n distinct random spaced patterns of the given weight (first and last position care)."""
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        span = int(rng.integers(weight + 1, max_span + 1))
        inner = np.sort(rng.choice(np.arange(1, span - 1), size=weight - 2, replace=False))
        p = ["0"] * span
        for o in (0, span - 1, *inner):
            p[o] = "1"
        p = "".join(p)
        if p not in out:
            out.append(p)
    return out


PH11 = "111010010100110111"
FAM11 = ([PH11] + random_shapes(11, 18, 16, seed=11))[:8]  # as in E3c
FAM9 = random_shapes(9, 16, 16, seed=9)[:8]
FAM12 = random_shapes(12, 19, 16, seed=12)[:8]
SEEDINGS = {  # name -> build_index kwargs
    "ml-k11": dict(pattern=11), "ml-k9": dict(pattern=9), "ml-k7": dict(pattern=7),
    "fam-w12": dict(family=FAM12), "fam-w11": dict(family=FAM11), "fam-w9": dict(family=FAM9),
    "fam-w9+words": dict(family=FAM9, tau_abs=0.02, rho_rel=0.0),
    "adapt-k7": dict(pattern=7, g=1),
}
