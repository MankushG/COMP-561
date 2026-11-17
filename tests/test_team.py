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
