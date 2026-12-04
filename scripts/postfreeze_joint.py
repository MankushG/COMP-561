"""Forward sum over affine-gap paths and v9's two ancestral states; restart after a gap."""
import numpy as np
from numba import njit

@njit(cache=True)
def joint(odds0, odds1, conf, q, go, ge, alpha, clip):
    n = len(q)
    prev = np.zeros((n + 1, 4))
    row = np.zeros_like(prev)
    tail = 2.0 ** (-clip)
    gap = 2.0 ** (-go - ge)
    extend = 2.0 ** (-ge)
    total = 0.0
    cp = 0.9975
    for i in range(len(conf)):
        c = min(float(conf[i]), 0.9975)
        e = 1 - c
        t11 = (1 - alpha) * e + alpha * min(1.0, e / (1 - cp))
        t01 = (1 - alpha) * e + alpha * max(0.0, (e - (1 - cp)) / cp)
        for j in range(1, n + 1):
            (a, b, d, f) = prev[j - 1]
            restart = d + f + (1.0 if j == 1 else tail)
            row[j, 0] = ((1 - t01) * a + (1 - t11) * b + c * restart) * odds0[i, q[j - 1]]
            row[j, 1] = (t01 * a + t11 * b + e * restart) * odds1[i, q[j - 1]]
            (a, b, d, f) = prev[j]
            row[j, 2] = (a + b + f) * gap + d * extend
            (a, b, d, f) = row[j - 1]
            row[j, 3] = (a + b + d) * gap + f * extend
            total += (row[j, 0] + row[j, 1] + row[j, 2] + row[j, 3]) * (1.0 if j == n else tail)
        (prev, row) = (row, prev)
        cp = c
    return np.log2(total / len(conf))
