"""Loading and encoding. A,C,G,T = 0,1,2,3; coordinates 0-based half-open, + strand."""
from pathlib import Path
import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
FA = DATA / "chr22.maf.ancestors.42000000.complete.boreo.fa.txt"
CONF = DATA / "chr22.maf.ancestors.42000000.complete.boreo.conf.txt"
_LUT = np.full(256, 255, dtype=np.uint8)
for _i, _ch in enumerate("ACGT"):
    _LUT[ord(_ch)] = _i
    _LUT[ord(_ch.lower())] = _i


def encode(s: str) -> np.ndarray:
    """DNA string -> uint8 codes. Raises on non-ACGT."""
    a = _LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
    if (a == 255).any():
        raise ValueError("non-ACGT character in sequence")
    return a


def decode(a: np.ndarray) -> str:
    return "".join("ACGT"[int(x)] for x in a)


def revcomp(a: np.ndarray) -> np.ndarray:
    return (3 - a[::-1]).astype(np.uint8)


def load_genome(fa=FA, conf=CONF):
    """Return (seq uint8[L], conf float64[L])."""
    seq = encode(Path(fa).read_text().strip())
    c = np.array(Path(conf).read_text().split(), dtype=np.float64)
    if len(seq) != len(c):
        raise ValueError(f"length mismatch: {len(seq)} bases vs {len(c)} confidences")
    if c.min() <= 0 or c.max() > 1:
        raise ValueError("confidence out of (0,1]")
    return seq, c


def column_probs(seq, conf) -> np.ndarray:
    """L x 4 matrix: conf for the predicted base, (1-conf)/3 for the others."""
    L = len(seq)
    P = np.repeat(((1.0 - conf) / 3.0)[:, None], 4, axis=1)
    P[np.arange(L), seq] = conf
    return P
