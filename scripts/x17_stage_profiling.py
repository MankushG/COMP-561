"""Experiment X17: Stage-by-stage runtime profiling and genome-size scaling analysis for v9.
1. Measures exact per-query time spent in:
   (a) Seed lookup + ungapped X-drop (find_hsps)
   (b) Local gapped Gotoh (sw_align / sw_align_banded)
   (c) Soft-clipped glocal / Markov-burst rescoring (_rescore_glocal)
   (d) Composition-adjusted null subtraction (NullAdjusted.predict)
   across query lengths L in {30, 50, 100, 200} bp on orig (alpha=0) and sim3 (alpha=0.67).
2. Measures genome-length scaling (L_g in {150k, 300k, 450k, 604k}) for index build time, index memory,
   and per-query search latency.
"""
import json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import team_common as tc, v6
from probalign import genome, index, model, search as srch, sw
from common import RES, load

OUT = RES / "team" / "diag" / "x17_stage_profiling.json"
OUT.parent.mkdir(parents=True, exist_ok=True)


def profile_searcher(m_obj, queries):
    """Instrument a NullAdjusted(LengthAdaptive(Searcher)) call-by-call on a batch of single-length queries."""
    t_seed = 0.0
    t_sw = 0.0
    t_glocal = 0.0
    t_null = 0.0
    n_seed_hits = 0
    n_hsps = 0
    n_gapped = 0
    n_rescore = 0
    for q in queries:
        q = np.ascontiguousarray(q, dtype=np.uint8)
        m = len(q)
        se = m_obj.base.pick(m)
        S, ix = se.S, se.index
        L = S.shape[0]
        B, smin = se._band(m), se._min_score(m)
        hits_all = []
        best = 0.0
        for strand in (1, -1):
            qq = q if strand == 1 else genome.revcomp(q)
            t0 = time.perf_counter()
            n, nh, ne = srch.find_hsps(S, qq, ix.shapes, ix.spans, ix.prefixes, ix.ukeys, ix.starts, ix.pos,
                                       se.xdrop, se.t_ungapped, se._diag, se._touched, se._out)
            t_seed += time.perf_counter() - t0
            n_seed_hits += nh
            n_hsps += n
            t0 = time.perf_counter()
            cand = se._out[:n]
            cand = cand[np.argsort(-cand[:, 0], kind="stable")][: se.max_gapped]
            shits = []
            for sc_u, d, qs, qe in cand:
                if sc_u < se.prune_frac * best:
                    break
                d = int(d)
                g0, g1 = d + int(qs), d + int(qe)
                if any(min(h[1], g1) - max(h[0], g0) > 0.5 * (g1 - g0) and abs((h[0] - h[2]) - d) <= B for h in shits):
                    continue
                a, b = max(0, d - B), min(L, d + m + B)
                if se.use_banded and m > 2 * B:
                    sc, w0, w1, q0, q1 = sw.sw_align_banded(S[a:b], qq, se.go, se.ge, d - a, B)
                else:
                    sc, w0, w1, q0, q1 = sw.sw_align(S[a:b], qq, se.go, se.ge)
                n_gapped += 1
                if sc > best:
                    best = float(sc)
                if sc >= smin:
                    shits.append((a + w0, a + w1, q0, q1, strand, float(sc), np.nan))
            t_sw += time.perf_counter() - t0
            hits_all.extend(shits)
        hits = sw.dedupe(np.array(hits_all, dtype=srch.HIT_DTYPE))
        info = {"local_scores": hits["score"].copy()}
        t0 = time.perf_counter()
        if se.rescore == "glocal" and len(hits):
            n_rescore += min(len(hits), se.rescore_top)
            hits = se._rescore_glocal(q, hits, info)
        t_glocal += time.perf_counter() - t0
        t0 = time.perf_counter()
        _ = m_obj.predict(q)
        t_null += time.perf_counter() - t0
    nq = len(queries)
    tot = (t_seed + t_sw + t_glocal + t_null) / nq * 1e3
    return dict(
        n=nq,
        total_ms=round(tot, 3),
        seed_ms=round(t_seed / nq * 1e3, 3),
        sw_ms=round(t_sw / nq * 1e3, 3),
        glocal_ms=round(t_glocal / nq * 1e3, 3),
        null_ms=round(t_null / nq * 1e3, 3),
        seed_pct=round(100 * t_seed / max(1e-12, t_seed + t_sw + t_glocal + t_null), 1),
        sw_pct=round(100 * t_sw / max(1e-12, t_seed + t_sw + t_glocal + t_null), 1),
        glocal_pct=round(100 * t_glocal / max(1e-12, t_seed + t_sw + t_glocal + t_null), 1),
        mean_seed_hits=round(n_seed_hits / nq, 1),
        mean_hsps=round(n_hsps / nq, 1),
        mean_gapped=round(n_gapped / nq, 1),
        mean_rescore=round(n_rescore / nq, 1),
    )


def main():
    F = tc.families()
    qs_orig = tc.qset("devval")
    qs_sim3 = tc.qset("devval3")

    stage_out = {}
    for fname, qs in [("orig", qs_orig), ("sim3", qs_sim3)]:
        fam = F[fname]
        m_obj = v6.build(fam["scheme"], margin=0.0, prune=0.3, rescore="glocal", clean=True,
                         bins=v6.BINS_FULL, interp=True, drop_logm=True, clip=(12.0, 4.0),
                         burst_alpha=fam.get("burst_alpha", 0.0), use_banded=True)
        # Warm up JIT
        for L in (30, 100):
            _ = m_obj.search(qs["queries"][int(np.where(qs["length"] == L)[0][0])])
        print(f"\n=== Stage breakdown: v9 on {fname} (alpha={fam.get('burst_alpha', 0.0)}) ===", flush=True)
        stage_out[fname] = {}
        for L in (30, 50, 100, 200):
            idxs = np.where(qs["length"] == L)[0][:250]
            sub = [qs["queries"][i] for i in idxs]
            row = profile_searcher(m_obj, sub)
            stage_out[fname][str(L)] = row
            print(f"  L={L:3d}bp: total={row['total_ms']:5.2f}ms | seed={row['seed_ms']:5.2f}ms ({row['seed_pct']:4.1f}%) "
                  f"| sw={row['sw_ms']:5.2f}ms ({row['sw_pct']:4.1f}%) | glocal={row['glocal_ms']:5.2f}ms ({row['glocal_pct']:4.1f}%) "
                  f"| hits={row['mean_seed_hits']:.0f} hsps={row['mean_hsps']:.1f} sw_n={row['mean_gapped']:.1f}", flush=True)

    # Genome-size scaling (150k, 300k, 450k, 604k)
    seq, conf = load()
    q100 = [qs_orig["queries"][i] for i in np.where(qs_orig["length"] == 100)[0][:200]]
    q30 = [qs_orig["queries"][i] for i in np.where(qs_orig["length"] == 30)[0][:200]]
    scaling = []
    print("\n=== Genome-length scaling (single-thread) ===", flush=True)
    for Lg in (150000, 300000, 450000, len(seq)):
        s_sub, c_sub = seq[:Lg], conf[:Lg]
        S_sub = model.pssm_marginal(s_sub, c_sub, 0.1)
        t0 = time.perf_counter()
        ix6 = index.build_index(s_sub, c_sub, pattern=6, g=1)
        ix7 = index.build_index(s_sub, c_sub, pattern=7, g=1)
        t_build = time.perf_counter() - t0
        mem_mb = (ix6.ukeys.nbytes + ix6.starts.nbytes + ix6.pos.nbytes +
                  ix7.ukeys.nbytes + ix7.starts.nbytes + ix7.pos.nbytes) / 1e6
        se6 = srch.Searcher(S_sub, ix6, t_ungapped=14.0, max_gapped=60, min_score=10.0, rescore="glocal",
                            rescore_top=20, prune_frac=0.3, rescore_clip=lambda m: 12.0 + 4.0 * np.log2(m / 50.0), use_banded=True)
        se7 = srch.Searcher(S_sub, ix7, t_ungapped=20.0, max_gapped=30, min_score=13.0, rescore="glocal",
                            rescore_top=10, prune_frac=0.3, rescore_clip=lambda m: 12.0 + 4.0 * np.log2(m / 50.0), use_banded=True)
        _ = se6.search(q30[0]); _ = se7.search(q100[0])
        t0 = time.perf_counter()
        for q in q30:
            se6.search(q)
        ms30 = (time.perf_counter() - t0) / len(q30) * 1e3
        t0 = time.perf_counter()
        for q in q100:
            se7.search(q)
        ms100 = (time.perf_counter() - t0) / len(q100) * 1e3
        row = dict(L_genome=Lg, build_s=round(t_build, 3), index_mb=round(mem_mb, 2),
                   ms_30bp=round(ms30, 2), ms_100bp=round(ms100, 2))
        scaling.append(row)
        print(f"  L={Lg:7d}: build={t_build:.3f}s  idx={mem_mb:.2f}MB  30bp={ms30:.2f}ms/q  100bp={ms100:.2f}ms/q", flush=True)

    out = dict(stage_breakdown=stage_out, genome_scaling=scaling)
    OUT.write_text(json.dumps(out, indent=2))
    print(f"\nwrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
