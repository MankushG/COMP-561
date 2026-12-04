import numpy as np
from probalign import genome, strobemer


def test_confstrobe_recovers_indel_and_avoids_low_conf_window():
    rng = np.random.default_rng(12)
    seq = rng.integers(0, 4, 2000, dtype=np.uint8)
    conf = np.full(2000, 0.99)
    # Plant a low-confidence cluster at 506..512 so strobe 2 at i=500 avoids it and picks 512..517
    conf[506:512] = 0.45
    ix = strobemer.build_strobe_index(seq, conf, ks=5, w_min=6, w_max=13, mode="conf")
    assert len(ix.pos) == ix.n_windows  # 1.0x expansion
    # Create a query with a 2-bp deletion inside the low-confidence gap (between strobe 1 and strobe 2!)
    q = np.concatenate([seq[500:507], seq[509:530]])
    # Also mutate the low-confidence positions in the gap
    q[6] = (q[6] + 1) % 4
    hits = strobemer.strobe_hits(q, ix)
    assert ((hits[:, 0] == 0) & (hits[:, 1] == 500)).any()
    # Randstrobe and fixed modes also run cleanly and find exact matches
    for mode in ("rand", "fixed"):
        ix2 = strobemer.build_strobe_index(seq, conf, ks=5, w_min=6, w_max=13, mode=mode)
        h2 = strobemer.strobe_hits(seq[800:830], ix2)
        assert ((h2[:, 0] == 0) & (h2[:, 1] == 800)).any()
