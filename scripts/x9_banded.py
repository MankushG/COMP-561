"""EXT-8: Single-thread speed and accuracy equivalence check for banded Gotoh (use_banded=True)
and LUT-accelerated glocal_burst_window."""
import time
import numpy as np
import v6, team_common as tc

qs = tc.qset("dev")
qs3 = tc.qset("dev3")
for label, kw, qsrc in (
    ("v8-full (clip=12+4lg)", dict(clip=(12.0, 4.0), use_banded=False), qs),
    ("v8-banded (clip=12+4lg)", dict(clip=(12.0, 4.0), use_banded=True), qs),
    ("v9-burst-LUT (sim3, alpha=0.67)", dict(scheme=tc.families()["sim3"]["scheme"], clip=(12.0, 4.0), burst_alpha=0.67, use_banded=True), qs3),
):
    scheme = kw.pop("scheme", "marginal")
    se = v6.build(scheme, margin=0.0, prune=0.3, clean=True, bins=v6.BINS_FULL, interp=True, drop_logm=True, **kw)
    # warmup
    for L in (30, 50, 100, 200):
        idx = np.nonzero(qsrc["length"] == L)[0][:5]
        for i in idx:
            se.search(qsrc["queries"][i])
    times = {}
    for L in (30, 50, 100, 200):
        idx = np.nonzero(qsrc["length"] == L)[0][:150]
        t0 = time.perf_counter()
        for i in idx:
            se.search(qsrc["queries"][i])
        times[L] = (time.perf_counter() - t0) / len(idx) * 1e3
    print(f"{label:36s}: " + "  ".join(f"{L}bp={times[L]:.2f}ms" for L in (30, 50, 100, 200)), flush=True)

# Check exact per-query agreement full vs banded on dev3 (has long indels up to 20 bp)
sf = v6.base_searcher(tc.families()["sim3"]["scheme"], margin=0.0, prune=0.3, clip=(12.0, 4.0), use_banded=False)
sb = v6.base_searcher(tc.families()["sim3"]["scheme"], margin=0.0, prune=0.3, clip=(12.0, 4.0), use_banded=True)
diff = 0
for i in np.nonzero(qs3["length"] >= 100)[0][:300]:
    q = qs3["queries"][i]
    hf, hb = sf.search(q), sb.search(q)
    if (len(hf) == 0) != (len(hb) == 0) or (len(hf) and abs(hf["score"][0] - hb["score"][0]) > 1e-2):
        diff += 1
print(f"Full vs banded top-hit score diffs on 300 sim3 >=100bp queries: {diff}/300")
