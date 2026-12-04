"""Experiment X11: Confidence-guided strobemers (confstrobes) vs hash randstrobes, fixed spaced pairs,
ML contiguous k-mers, adaptive wildcards, and spaced shape families on orig and sim3 (especially indel & burst queries)."""
import json
import numpy as np
from probalign import genome, index, strobemer
from common import load, RES, SEEDINGS
import team_common as tc

seq, conf = load()
rng = np.random.default_rng(777)
rnd100 = [rng.integers(0, 4, 100, dtype=np.uint8) for _ in range(400)]

def eval_seeder(hits_fn, qs):
    seeded = np.zeros(len(qs["queries"]), dtype=bool)
    for i, q in enumerate(qs["queries"]):
        qp = q if qs["strand"][i] == 1 else genome.revcomp(q)
        h = hits_fn(qp)
        if len(h):
            ts, te = int(qs["start"][i]), int(qs["end"][i])
            seeded[i] = ((np.abs(h[:, 1] - h[:, 0] - ts) <= 20) & (h[:, 1] >= ts) & (h[:, 1] < te)).any()
    cost = float(np.mean([len(hits_fn(q)) + len(hits_fn(genome.revcomp(q))) for q in rnd100]))
    return seeded, cost

q_orig = tc.qset("dev")
q_sim3 = tc.qset("dev3")

seeders = [
    ("ML k=10", lambda: index.build_index(seq, conf, pattern=10), "idx"),
    ("ML k=9", lambda: index.build_index(seq, conf, pattern=9), "idx"),
    ("ML k=8", lambda: index.build_index(seq, conf, pattern=8), "idx"),
    ("adapt-k9 (g=1)", lambda: index.build_index(seq, conf, pattern=9, g=1), "idx"),
    ("fam-w9 (8 spaced)", lambda: index.build_index(seq, conf, **SEEDINGS["fam-w9"]), "idx"),
    ("fixed-pair ks=5 o=8", lambda: strobemer.build_strobe_index(seq, conf, ks=5, w_min=8, w_max=8, mode="fixed"), "str"),
    ("randstrobe ks=5 [6,13]", lambda: strobemer.build_strobe_index(seq, conf, ks=5, w_min=6, w_max=13, mode="rand"), "str"),
    ("confstrobe ks=5 [6,13]", lambda: strobemer.build_strobe_index(seq, conf, ks=5, w_min=6, w_max=13, mode="conf"), "str"),
    ("randstrobe ks=5 [6,17]", lambda: strobemer.build_strobe_index(seq, conf, ks=5, w_min=6, w_max=17, mode="rand"), "str"),
    ("confstrobe ks=5 [6,17]", lambda: strobemer.build_strobe_index(seq, conf, ks=5, w_min=6, w_max=17, mode="conf"), "str"),
    ("randstrobe ks=4 [5,12]", lambda: strobemer.build_strobe_index(seq, conf, ks=4, w_min=5, w_max=12, mode="rand"), "str"),
    ("confstrobe ks=4 [5,12]", lambda: strobemer.build_strobe_index(seq, conf, ks=4, w_min=5, w_max=12, mode="conf"), "str"),
    ("adapt-k7 (g=1)", lambda: index.build_index(seq, conf, pattern=7, g=1), "idx"),
]

out = {}
for name, builder, kind in seeders:
    ix = builder()
    hfn = (lambda q, x=ix: index.seed_hits(q, x)) if kind == "idx" else (lambda q, x=ix: strobemer.strobe_hits(q, x))
    s1, cost = eval_seeder(hfn, q_orig)
    s3, _ = eval_seeder(hfn, q_sim3)
    i1 = q_orig["indel"] == 0.02
    i3 = q_sim3["indel"] == 0.02
    s3_30 = q_sim3["length"] == 30
    out[name] = dict(
        rnd_hits_100bp=round(cost, 1),
        orig_all=round(float(s1.mean()), 4),
        orig_indel=round(float(s1[i1].mean()), 4),
        sim3_all=round(float(s3.mean()), 4),
        sim3_indel=round(float(s3[i3].mean()), 4),
        sim3_30bp=round(float(s3[s3_30].mean()), 4),
    )
    print(f"{name:24s} cost={cost:7.1f} | orig={s1.mean():.4f} (ind={s1[i1].mean():.4f}) | "
          f"sim3={s3.mean():.4f} (ind={s3[i3].mean():.4f}, 30bp={s3[s3_30].mean():.4f})", flush=True)

(RES / "team" / "diag" / "x11_strobemer.json").write_text(json.dumps(out, indent=1))
print("done")
