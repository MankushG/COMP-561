"""Diagnose why indel=0.02 queries fail in v9 across orig (devval), real (devval2), and sim3 (devval3).
Classifies each missed query into:
  1. seed_miss:       no seed hit within +-25 bp of true diagonal on true strand
  2. hsp_miss:        had seed hit near true diagonal, but no HSP >= t_ungapped near true diagonal
  3. pruned_or_cap:   had HSP >= t_ungapped near true diagonal, but not in final gapped/glocal hits (pruned/max_gapped/top10)
  4. wrong_locus:     true locus in final hits, but outscored by a false locus
  5. below_thr:       true locus IS top-1, but null-adjusted score < 1% FPR threshold
Also counts how many hsp_miss queries have >=2 sub-threshold HSPs (score >= t_ungapped - 6) near the true diagonal
that nearby-diagonal HSP chaining could potentially recover!
"""
import json, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import team_common as tc, v6
from probalign import genome, evaluate as ev, search as srch, index as ix_mod, metric

OUT = Path("results/team/diag/x14_indel_diag.json")
OUT.parent.mkdir(parents=True, exist_ok=True)


def seed_hits_near_true(q, ix, gstart, strand, tol=25):
    qq = q if strand == 1 else genome.revcomp(q)
    m = len(qq)
    F, k = ix.shapes.shape
    for j in range(m):
        for f in range(F):
            span = int(ix.spans[f])
            if j + span > m:
                continue
            key = 0
            for t in range(k):
                key = key * 4 + int(qq[j + ix.shapes[f, t]])
            u = int(ix_mod.lookup(ix.ukeys, int(ix.prefixes[f]) | key))
            if u < 0:
                continue
            for e in range(int(ix.starts[u]), int(ix.starts[u + 1])):
                d = int(ix.pos[e]) - j
                if abs(d - gstart) <= tol:
                    return True
    return False


def sub_hsps_near_true(searcher, q, gstart, strand, t_sub, tol=25):
    qq = q if strand == 1 else genome.revcomp(q)
    ix = searcher.index
    n, _, _ = srch.find_hsps(searcher.S, qq, ix.shapes, ix.spans, ix.prefixes, ix.ukeys, ix.starts, ix.pos,
                             searcher.xdrop, t_sub, searcher._diag, searcher._touched, searcher._out)
    hsps = searcher._out[:n]
    near = hsps[np.abs(hsps[:, 1] - gstart) <= tol]
    return near.copy()


def diagnose_family(fname, set_name):
    fam = tc.families()[fname]
    m_obj = v6.build(fam["scheme"], margin=0.0, prune=0.3, rescore="glocal", clean=True,
                     bins=v6.BINS_FULL, interp=True, drop_logm=True, clip=(12.0, 4.0),
                     burst_alpha=fam.get("burst_alpha", 0.0), use_banded=True)
    # Get calibrated thresholds (from cache if present)
    Ls, th, _ = tc.calibrate("v9", tc.v9, fam, owner="lead")
    qs = tc.qset(set_name)
    ind_mask = np.asarray(qs["indel"]) > 0
    ind_idxs = np.where(ind_mask)[0]
    sub_qs = {k: (v[ind_idxs] if isinstance(v, np.ndarray) and len(v) == len(ind_mask) else v) for k, v in qs.items()}
    sub_queries = [qs["queries"][i] for i in ind_idxs]
    hits = [m_obj.search(q) for q in sub_queries]
    sens = metric.sensitivity_at_fpr(hits, sub_queries, sub_qs, Ls, th)

    counts = dict(total_indel=int(ind_mask.sum()), detected=int(sens.sum()),
                  missed=0, seed_miss=0, hsp_miss=0, hsp_miss_chainable=0,
                  pruned_or_cap=0, wrong_locus=0, below_thr=0)
    by_len = {}
    for pos_i, idx in enumerate(ind_idxs):
        L = int(qs["length"][idx])
        dL = by_len.setdefault(str(L), dict(total=0, missed=0, seed_miss=0, hsp_miss=0, hsp_miss_chainable=0,
                                            pruned_or_cap=0, wrong_locus=0, below_thr=0))
        dL["total"] += 1
        if sens[pos_i]:
            continue
        counts["missed"] += 1
        dL["missed"] += 1
        q = qs["queries"][idx]
        gstart, gend, strand = int(qs["start"][idx]), int(qs["end"][idx]), int(qs["strand"][idx])
        h = hits[pos_i]
        # Check if true locus is top-1 or present in h
        if len(h):
            is_true = np.array([(hi["strand"] == strand and min(hi["gend"], gend) > max(hi["gstart"], gstart)) for hi in h])
            if is_true[0]:
                counts["below_thr"] += 1
                dL["below_thr"] += 1
                continue
            if is_true.any():
                counts["wrong_locus"] += 1
                dL["wrong_locus"] += 1
                continue
        # Not in returned hits: check searcher (short vs long)
        sr = m_obj.base.pick(len(q))
        near_full = sub_hsps_near_true(sr, q, gstart, strand, sr.t_ungapped, tol=25)
        if len(near_full) > 0:
            counts["pruned_or_cap"] += 1
            dL["pruned_or_cap"] += 1
            continue
        if not seed_hits_near_true(q, sr.index, gstart, strand, tol=25):
            counts["seed_miss"] += 1
            dL["seed_miss"] += 1
            continue
        counts["hsp_miss"] += 1
        dL["hsp_miss"] += 1
        near_sub = sub_hsps_near_true(sr, q, gstart, strand, max(6.0, sr.t_ungapped - 6.0), tol=25)
        if len(near_sub) >= 2:
            counts["hsp_miss_chainable"] += 1
            dL["hsp_miss_chainable"] += 1

    print(f"\n=== {fname} ({set_name}) indel=0.02 error breakdown ===", flush=True)
    print(f"  total={counts['total_indel']}  detected={counts['detected']} ({counts['detected']/counts['total_indel']:.4f})  missed={counts['missed']}", flush=True)
    for k in ("seed_miss", "hsp_miss", "hsp_miss_chainable", "pruned_or_cap", "wrong_locus", "below_thr"):
        print(f"    {k:20s}: {counts[k]:4d}  ({100*counts[k]/max(1,counts['missed']):5.1f}% of misses, {100*counts[k]/counts['total_indel']:4.2f}% of indel queries)", flush=True)
    for L, dL in sorted(by_len.items(), key=lambda x: int(x[0])):
        print(f"    L={int(L):3d}: missed={dL['missed']:3d}/{dL['total']}  seed={dL['seed_miss']} hsp={dL['hsp_miss']}(chain={dL['hsp_miss_chainable']}) prun={dL['pruned_or_cap']} wrong={dL['wrong_locus']} thr={dL['below_thr']}", flush=True)
    return dict(counts=counts, by_len=by_len)


def main():
    out = {}
    for fname, sname in [("orig", "devval"), ("real", "devval2"), ("sim3", "devval3")]:
        out[fname] = diagnose_family(fname, sname)
    OUT.write_text(json.dumps(out, indent=2))
    print(f"\nwrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
