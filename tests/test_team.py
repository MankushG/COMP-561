import hashlib, sys
from pathlib import Path
import numpy as np, pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))


def test_heldout4_unmodified_hash_only():
    """Checks bytes against SHA256SUMS without parsing the contents."""
    H = ROOT / "heldout4"
    for line in (H / "SHA256SUMS").read_text().splitlines():
        h, f = line.split()
        assert hashlib.sha256((H / f).read_bytes()).hexdigest() == h


def test_team_sets_are_clean_and_heldout_refused():
    import team_common as tc
    from probalign import regions
    for bad in ("heldout4/orig", "test", "null", "../heldout4/orig"):
        with pytest.raises(ValueError):
            tc.qset(bad)
    for s in ("dev", "devval", "dev2", "dev3", "devchim", "train1", "train2", "trainchim"):
        q = tc.qset(s)
        assert len(q["queries"]) > 1000 and not regions.overlaps(tc.RESV, q["start"], q["end"]).any()
    iv = tc.allowed_intervals()
    L = len(tc.load()[0])
    assert iv[-1, 1] <= int(0.8 * L) and not regions.overlaps(tc.RESV, iv[:, 0], iv[:, 1]).any()
    rng = np.random.default_rng(0)
    for kind in ("shuffled", "reversed"):
        assert [len(x) for x in tc.null_segments(40, 5, rng, kind)] == [40] * 5
    assert set(tc.families()) == {"orig", "real", "sim3", "chim"}


def test_compare_and_breakdown():
    import team_common as tc
    a = np.array([1, 1, 0, 1.0])
    b = np.array([1, 0, 0, 0.0])
    r = tc.compare(a, b)
    assert r[0] == 2 and r[1] == 0
    s = "devchim"
    x = np.ones(len(tc.qset(s)["queries"]))
    assert all(v == 1.0 for v in tc.breakdown(x, s, by=("hom", "flank")).values())


def test_qio_matches_frozen_loader(tmp_path):
    from probalign import qio, simulate
    rng = np.random.default_rng(0)
    qs = {"queries": [rng.integers(0, 4, n).astype(np.uint8) for n in (30, 50, 7, 200)], "start": np.arange(4), "end": np.arange(4) + 9,
          "strand": np.array([1, -1, 1, -1], dtype=np.int8), "mu": np.array([0, .1, .2, .05])}
    simulate.save_queryset(tmp_path / "x.npz", qs, {"a": 1})
    a, b = simulate.load_queryset(tmp_path / "x.npz"), qio.load_queryset(tmp_path / "x.npz")
    assert set(a) == set(b) and a["meta"] == b["meta"]
    for k in a:
        if k == "queries":
            assert all((x == y).all() and y.base is None for x, y in zip(a[k], b[k]))
        elif k != "meta":
            assert (a[k] == b[k]).all()


def test_v9_wiring():
    import team_common as tc, final_method as fm
    f_orig, f_sim3 = tc.families()["orig"], tc.families()["sim3"]
    assert f_orig["burst_alpha"] == 0.0 and f_sim3["burst_alpha"] > 0.5
    # Verify FINAL uses the cached length-interpolated null models + Bayesian clip + Markov burst DP + banded Gotoh
    fn = fm.FINAL(f_orig)
    na = fn.__self__
    assert na.interp is True and len(na.bins) == 8
    se50, se200 = na.base.pick(50), na.base.pick(200)
    assert callable(se50.rescore_clip) and abs(se50.rescore_clip(50) - 12.0) < 1e-6 and abs(se200.rescore_clip(200) - 20.0) < 1e-6
    assert se50.burst is None and se200.use_banded is True
    fn3 = fm.FINAL(f_sim3)
    assert fn3.__self__.base.pick(50).burst is not None and abs(fn3.__self__.base.pick(50).burst[3] - f_sim3["burst_alpha"]) < 1e-6
    # Verify ablation wiring (nulladj=False avoids refitting uncached null models during unit tests)
    se_noclip = tc.v9(f_orig, clip=None, nulladj=False).__self__
    assert se_noclip.pick(50).rescore_clip is None
    se_noburst = tc.v9(f_sim3, burst_alpha=0.0, nulladj=False).__self__
    assert se_noburst.pick(50).burst is None
    se_loc = tc.v9(f_sim3, rescore=None, nulladj=False).__self__
    assert se_loc.pick(50).rescore is None and se_loc.pick(50).rescore_clip is None and se_loc.pick(50).burst is None


def test_fast_sim3_search_at_reporting_threshold():
    import team_common as tc
    from probalign import genome, metric

    families = tc.families()
    family = families["sim3"]
    original = tc.v9(family)
    fast = tc.v9(family, fast_sim3=True)
    assert original.__self__.base.pick(50).burst_odds50 is None
    assert fast.__self__.base.pick(50).burst_odds50 is not None
    assert tc.v9(families["orig"], fast_sim3=True).__self__.base.pick(50).burst_odds50 is None
    lengths, thresholds, _ = tc.calibrate("v9 (Bayesian clip + Markov burst + banded)",
                                          tc.v9, family, owner="final4")
    cutoff = metric.threshold_for(50, lengths, thresholds)
    examples = [("GCCAGAGTCCTGTCCTCCGTCCTCGTCTGTTCTCGGACCTGAGGTCAATA", False),
                ("CACTGCCACTGTGCGAAGGACCGACGTCTCACCCCTCCTGAGGCCCGGAG", True)]
    for sequence, accepted in examples:
        q = genome.encode(sequence)
        hits = original(q)
        assert abs(max(hits["score"]) - cutoff) < 0.15
        calls = []
        for result in (hits, fast(q)):
            best = max(result["score"])
            calls.append({(h["gstart"], h["gend"], h["strand"]) for h in result
                          if h["score"] > cutoff and h["score"] >= best - 1e-9})
        assert calls[0] == calls[1]
        assert bool(calls[0]) == accepted
        for other_length in (q[:-1], np.tile(q, 2)):
            np.testing.assert_array_equal(original(other_length), fast(other_length))
