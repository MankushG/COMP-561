import numpy as np
from probalign import graph, genome


def test_build_gfa_structure():
    seq = genome.encode("ACGTACGT")
    conf = np.array([.99, .99, .5, .99, .99, .4, .3, .99])
    gfa, st, ln = graph.build_gfa(seq, conf, 0.8)
    S = [l.split("\t") for l in gfa.splitlines() if l.startswith("S")]
    Lk = [l for l in gfa.splitlines() if l.startswith("L")]
    assert [s[2] for s in S] == ["AC", "A", "C", "G", "T", "TA", "A", "C", "G", "T", "A", "C", "G", "T", "T"]
    assert st[1:].tolist() == [0, 2, 2, 2, 2, 3, 5, 5, 5, 5, 6, 6, 6, 6, 7] and ln[1:].tolist() == [2, 1, 1, 1, 1, 2] + [1] * 9
    assert len(Lk) == 4 + 4 + 4 + 16 + 4
    assert "L\t1\t+\t2\t+\t0M" in Lk and "L\t7\t+\t11\t+\t0M" in Lk


def test_parse_gaf_coordinates():
    st = np.array([0, 0, 2, 2, 2, 2, 3])
    ln = np.array([0, 2, 1, 1, 1, 1, 2])
    fwd = "0\t4\t0\t4\t+\t>1>4>6\t5\t1\t5\t4\t4\t60\tNM:i:0\tAS:f:20.5"
    rev = "1\t3\t0\t3\t+\t<6<3<1\t5\t1\t4\t3\t3\t60\tAS:f:7"
    h = graph.parse_gaf(fwd + "\n" + rev + "\n", 3, st, ln)
    assert (h[0][0]["gstart"], h[0][0]["gend"], h[0][0]["strand"], h[0][0]["score"]) == (1, 5, 1, 20.5)
    assert (h[1][0]["gstart"], h[1][0]["gend"], h[1][0]["strand"], h[1][0]["score"]) == (1, 4, -1, 7.0)
    assert len(h[2]) == 0
