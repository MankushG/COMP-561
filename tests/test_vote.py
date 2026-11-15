import numpy as np
from probalign import genome, model
from probalign.index import build_index
from probalign.vote import Voter, BAND, idf_weights


def test_voting_ranks_true_diagonal_first_and_resets():
    seq, conf = genome.load_genome()
    seq, conf = seq[:50000], conf[:50000]
    S = model.pssm_marginal(seq, conf, 0.1)
    ix = build_index(seq, conf, pattern=6)
    idf = idf_weights(ix, len(seq))
    assert len(idf) == len(ix.ukeys) and idf.min() < 0 < idf.max()
    rng = np.random.default_rng(0)
    for mode in (0, 1, 2):
        vt = Voter(S, ix, mode)
        ok = 0
        for _ in range(40):
            s = int(rng.integers(100, 49000))
            q = seq[s:s + 60].copy()
            for p in rng.integers(0, 60, 5):
                q[p] = (q[p] + 1) % 4
            d, v = vt.top_bands(q, 3)
            assert (vt.votes == 0).all() and (np.diff(v) <= 0).all()
            ok += abs(d[0] - s) <= BAND
        assert ok >= 36
    d, v = Voter(S, ix, 1).top_bands(np.zeros(4, dtype=np.uint8), 3)  # shorter than k: nothing
    assert len(d) == 0
