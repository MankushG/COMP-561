"""Simulated query generator for the probabilistic genome."""
import numpy as np
from .genome import revcomp

TRANSITION = np.array([2, 3, 0, 1], dtype=np.uint8)  # A<->G, C<->T


def sample_true_bases(seq, conf, rng, conf_gamma=1.0, ts_frac=None):
    """Sample the true sequence of a genome slice. P(correct) = conf**conf_gamma.
    When wrong: uniform over the 3 other bases, or (ts_frac given) the transition
    partner with prob ts_frac and each transversion with (1-ts_frac)/2."""
    seq = np.asarray(seq, dtype=np.uint8)
    n = len(seq)
    out = seq.copy()
    wrong = rng.random(n) >= np.asarray(conf, dtype=np.float64) ** conf_gamma
    idx = np.nonzero(wrong)[0]
    if ts_frac is None:
        out[idx] = (seq[idx] + rng.integers(1, 4, size=len(idx))) % 4
    else:
        ts = rng.random(len(idx)) < ts_frac
        tv = (TRANSITION[seq[idx]] + 2 * rng.integers(0, 2, size=len(idx)) + 1) % 4  # the 2 non-self, non-transition bases
        out[idx] = np.where(ts, TRANSITION[seq[idx]], tv)
    return out


def mutate(x, rng, mu=0.0, indel=0.0, indel_ext=0.3):
    """Substitutions at rate mu (to a different base); insertions and deletions each
    opened at rate indel/2 per base with geometric length (continue prob indel_ext)."""
    out = []
    i, n = 0, len(x)
    while i < n:
        r = rng.random()
        if r < indel / 2:  # deletion
            i += 1
            while i < n and rng.random() < indel_ext:
                i += 1
            continue
        if r < indel:  # insertion before x[i]
            out.append(int(rng.integers(0, 4)))
            while rng.random() < indel_ext:
                out.append(int(rng.integers(0, 4)))
        b = int(x[i])
        if rng.random() < mu:
            b = (b + int(rng.integers(1, 4))) % 4
        out.append(b)
        i += 1
    return np.array(out, dtype=np.uint8)


def simulate_queries(seq, conf, n, length, rng, region=None, mu=0.0, indel=0.0,
                     indel_ext=0.3, conf_gamma=1.0, ts_frac=None, min_len=12):
    """n queries whose origins lie fully inside region=(lo, hi). Returns a dict with
    'queries' (list of uint8 arrays, as given to the aligner, i.e. already reverse-
    complemented when strand == -1), and truth arrays 'start', 'end', 'strand'."""
    lo, hi = region if region is not None else (0, len(seq))
    qs, st, en, sd = [], [], [], []
    while len(qs) < n:
        s = int(rng.integers(lo, hi - length + 1))
        x = sample_true_bases(seq[s:s + length], conf[s:s + length], rng, conf_gamma, ts_frac)
        q = mutate(x, rng, mu, indel, indel_ext)
        if len(q) < min_len:
            continue
        strand = 1 if rng.random() < 0.5 else -1
        qs.append(q if strand == 1 else revcomp(q))
        st.append(s)
        en.append(s + length)
        sd.append(strand)
    return {"queries": qs, "start": np.array(st), "end": np.array(en), "strand": np.array(sd, dtype=np.int8)}


def random_queries(n, length, rng):
    """i.i.d. uniform queries (null model)."""
    return [rng.integers(0, 4, size=length).astype(np.uint8) for _ in range(n)]


def save_queryset(path, qs, meta=None):
    q = qs["queries"]
    off = np.concatenate([[0], np.cumsum([len(x) for x in q])]).astype(np.int64)
    extra = {k: v for k, v in qs.items() if k not in ("queries", "start", "end", "strand")}
    np.savez_compressed(path, data=np.concatenate(q), off=off, start=qs["start"], end=qs["end"],
                        strand=qs["strand"], meta=np.array(repr(meta or {})), **extra)


def load_queryset(path):
    z = np.load(path, allow_pickle=False)
    off = z["off"]
    out = {k: z[k] for k in z.files if k not in ("data", "off", "meta")}
    out["queries"] = [z["data"][off[i]:off[i + 1]] for i in range(len(off) - 1)]
    out["meta"] = str(z["meta"])
    return out
