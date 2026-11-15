"""Second, more realistic query simulator.
True ancestral bases are still sampled from the column distributions; the query then evolves under a Kimura
model with transition bias, optional CpG hypermutability, and the same indel process as before."""
import numpy as np
from .genome import revcomp
from .simulate import sample_true_bases, TRANSITION


def evolve(x, rng, mu=0.0, kappa=4.0, cpg_factor=1.0, indel=0.0, indel_ext=0.3):
    """Substitution probability mu per base, a fraction kappa/(kappa+2) of substitutions being transitions.
    A C followed by G, or a G preceded by C (in the TRUE sequence x), undergoes its transition with probability
    min(cpg_factor * mu*kappa/(kappa+2), 0.9) instead. Indels as in simulate.mutate."""
    n = len(x)
    out = []
    pts, ptv = mu * kappa / (kappa + 2.0), 2.0 * mu / (kappa + 2.0)
    i = 0
    while i < n:
        r = rng.random()
        if r < indel / 2:
            i += 1
            while i < n and rng.random() < indel_ext:
                i += 1
            continue
        if r < indel:
            out.append(int(rng.integers(0, 4)))
            while rng.random() < indel_ext:
                out.append(int(rng.integers(0, 4)))
        b = int(x[i])
        cpg = (b == 1 and i + 1 < n and x[i + 1] == 2) or (b == 2 and i > 0 and x[i - 1] == 1)
        a = min(pts * cpg_factor, 0.9) if cpg else pts
        u = rng.random()
        if u < a:
            b = int(TRANSITION[b])
        elif u < a + ptv:
            b = (int(TRANSITION[b]) + 1 + 2 * int(rng.integers(0, 2))) % 4
        out.append(b)
        i += 1
    return np.array(out, dtype=np.uint8)


def simulate_queries2(seq, conf, n, length, rng, region=None, mu=0.0, kappa=4.0, cpg_factor=1.0, indel=0.0,
                      indel_ext=0.3, min_len=12):
    lo, hi = region if region is not None else (0, len(seq))
    qs, st, en, sd = [], [], [], []
    while len(qs) < n:
        s = int(rng.integers(lo, hi - length + 1))
        x = sample_true_bases(seq[s:s + length], conf[s:s + length], rng)
        q = evolve(x, rng, mu, kappa, cpg_factor, indel, indel_ext)
        if len(q) < min_len:
            continue
        strand = 1 if rng.random() < 0.5 else -1
        qs.append(q if strand == 1 else revcomp(q))
        st.append(s)
        en.append(s + length)
        sd.append(strand)
    return {"queries": qs, "start": np.array(st), "end": np.array(en), "strand": np.array(sd, dtype=np.int8)}
