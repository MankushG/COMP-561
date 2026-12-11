"""Z2: block-size sensitivity of the Y1 matched-FPR comparison (scores reused from y1_scores.py, no method is run).
Validation set of one family, block bootstrap only. usage: python3 z2_y1_blocksize.py BLOCK_BP B FAMILY"""
import json, sys, types
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
EVO2 = "evo:kappa=2.97,cpg=4.55"
METHODS = ("v9", "blast", "v7")


def _families():
    d = json.loads((RES / "team" / "evo3.json").read_text())
    evo3 = f"evo:kappa={round(d['kappa'], 2)},cpg={round(d['cpg_factor'], 2)}"
    ba = json.loads((RES / "team" / "burst_alpha.json").read_text())
    alpha = lambda f: (round(float(ba[f]["alpha_hat"]), 2) if float(ba[f]["alpha_hat"]) >= 0.05 else 0.0)
    return {"orig": dict(name="orig", sets=("dev", "devval"), scheme="marginal", burst_alpha=alpha("orig")),
            "real": dict(name="real", sets=("dev2", "devval2"), scheme=EVO2, burst_alpha=alpha("real")),
            "sim3": dict(name="sim3", sets=("dev3", "devval3"), scheme=evo3, burst_alpha=alpha("sim3")),
            "chim": dict(name="chim", sets=("devchim", "devvalchim"), scheme="marginal", burst_alpha=0.0)}


sys.modules["common"] = types.SimpleNamespace(RES=RES)
sys.modules["team_common"] = types.SimpleNamespace(families=_families)
sys.path.insert(0, str(Path(__file__).resolve().parent))
import y1_fpr_curves as y1


def main():
    block, B, fname = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    fam = _families()[fname]
    s = fam["sets"][1]
    D = {m: {"pos": y1.load(m, fam, s), **{ns: y1.load_null(m, fam, ns) for ns in ("nullc", "nullval", "nullrev")}}
         for m in METHODS}
    ref = D["v9"]
    blocks = {k: ref[k]["start"] // block for k in ("pos", "nullc", "nullval", "nullrev")}
    full = {k: np.arange(len(v)) for k, v in blocks.items()}
    j = y1.TARGETS.index(0.01)
    point = {}
    for m, d in D.items():
        c = y1.curve(d, y1.ALPHAS, full)
        point[m] = {ns: y1.at_fpr(c[ns], c["sens"], y1.TARGETS)[j] for ns in ("nullval", "nullrev")}
    rng = np.random.default_rng(561)
    reps = {m: {"nullval": [], "nullrev": []} for m in METHODS}
    for _ in range(B):
        ix = y1.resample(blocks, rng, "block")
        for m, d in D.items():
            c = y1.curve(d, y1.ALPHAS, ix)
            for ns in ("nullval", "nullrev"):
                reps[m][ns].append(y1.at_fpr(c[ns], c["sens"], y1.TARGETS)[j])
    out = {"block_bp": block, "B": B, "family": fname, "set": s, "n_pos": int(len(full["pos"])),
           "n_blocks_pos": int(len(np.unique(blocks["pos"]))), "target_fpr": 0.01, "v9_minus": {}}
    for m in METHODS[1:]:
        out["v9_minus"][m] = {}
        for ns in ("nullval", "nullrev"):
            dv = np.array(reps["v9"][ns]) - np.array(reps[m][ns])
            out["v9_minus"][m][ns] = {"pts": 100 * float(point["v9"][ns] - point[m][ns]),
                                      "ci_block_pts": [100 * x for x in np.nanpercentile(dv, [2.5, 97.5]).tolist()]}
    d = RES / "team" / "eval2" / "blocksize"
    d.mkdir(parents=True, exist_ok=True)
    (d / f"block_{block}_{fname}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out))


if __name__ == "__main__":
    main()
