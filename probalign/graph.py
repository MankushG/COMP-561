"""Variation-graph baseline: convert the probabilistic genome to a GFA graph (a 4-way single-base bubble wherever
the confidence is below a threshold) and parse GraphAligner's GAF output back to linear coordinates."""
import numpy as np
from .evaluate import HIT_DTYPE


def build_gfa(seq, conf, tau):
    """Returns (gfa text, node_start: int64 array giving the genome coordinate of each node, 1-based node ids,
    node_len). Confident runs become one node; a position with conf < tau becomes four nodes (A, C, G, T),
    all at the same coordinate."""
    L = len(seq)
    low = np.asarray(conf) < tau
    lines = ["H\tVN:Z:1.0"]
    starts = [0]
    lens = [0]  # index 0 unused
    prev = []  # node ids ending just before the current position
    i = 0
    def add(s, pos):
        starts.append(pos)
        lens.append(len(s))
        nid = len(starts) - 1
        lines.append(f"S\t{nid}\t{s}")
        return nid
    while i < L:
        if low[i]:
            cur = [add("ACGT"[b], i) for b in range(4)]
            i += 1
        else:
            j = i
            while j < L and not low[j]:
                j += 1
            cur = [add("".join("ACGT"[int(x)] for x in seq[i:j]), i)]
            i = j
        for p in prev:
            for c in cur:
                lines.append(f"L\t{p}\t+\t{c}\t+\t0M")
        prev = cur
    return "\n".join(lines) + "\n", np.array(starts, dtype=np.int64), np.array(lens, dtype=np.int64)


def parse_gaf(text, nq, node_start, node_len):
    """GAF lines -> list of HIT arrays (score = AS tag; evalue = nan). Every path visits one node per genome
    position, so path offsets map directly to linear coordinates."""
    rows = [[] for _ in range(nq)]
    for line in text.splitlines():
        f = line.split("\t")
        if len(f) < 12:
            continue
        qi = int(f[0].split()[0])
        q0, q1 = int(f[2]), int(f[3])
        path = f[5]
        p0, p1 = int(f[7]), int(f[8])
        score = np.nan
        for t in f[12:]:
            if t.startswith("AS:"):
                score = float(t.split(":")[2])
        first = int(path[1:].replace("<", ">").split(">")[0])
        if path[0] == ">":
            g0, g1, strand = node_start[first] + p0, node_start[first] + p1, 1
        else:
            end = node_start[first] + node_len[first]
            g0, g1, strand = end - p1, end - p0, -1
        rows[qi].append((g0, g1, q0, q1, strand, score, np.nan))
    out = []
    for r in rows:
        h = np.array(r, dtype=HIT_DTYPE)
        out.append(h[np.argsort(-h["score"], kind="stable")] if len(h) else h)
    return out
