import numpy as np
from probalign import genome, model
from probalign.index import build_index
from probalign.search import Searcher
from probalign.combine import LengthAdaptive, MultiMuGlocal


def test_length_adaptive_dispatch():
    la = LengthAdaptive([(40, "short"), (70, "mid"), (10 ** 9, "long")])
    assert [la.pick(m) for m in (10, 40, 41, 70, 71, 5000)] == ["short", "short", "mid", "mid", "long", "long"]


def test_multimu_keeps_true_locus_first_and_is_max_of_shifted_scores():
    seq, conf = genome.load_genome()
    seq, conf = seq[:30000], conf[:30000]
    S1, S2 = model.pssm_marginal(seq, conf, 0.1), model.pssm_marginal(seq, conf, 0.2)
    base = Searcher(S1, build_index(seq, conf, 7, g=1), min_score=12.0, rescore="glocal")
    Ls, th = np.array([30.0, 200.0]), np.array([5.0, 5.0])
    mm = MultiMuGlocal(base, {0.1: (S1, Ls, th), 0.2: (S2, Ls, th + 100.0)})  # mu=0.2 handicapped -> mu=0.1 wins
    q = seq[7000:7050].copy()
    q[10] = (q[10] + 1) % 4
    hb, hm = base.search(q), mm.search(q)
    assert (hm[0]["gstart"], hm[0]["gend"]) == (7000, 7050) and len(hm) == len(hb)
    assert np.isclose(hm[0]["score"], hb[0]["score"] - 5.0, atol=1e-3)
    assert (np.diff(hm["score"]) <= 1e-9).all()
    assert len(mm.search(np.zeros(3, dtype=np.uint8))) == 0
