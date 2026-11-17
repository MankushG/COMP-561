"""Memory-efficient loader for saved query sets."""
import numpy as np


def load_queryset(path):
    with np.load(path, allow_pickle=False) as z:
        data, off = z["data"], z["off"]
        out = {k: z[k] for k in z.files if k not in ("data", "off", "meta")}
        out["meta"] = str(z["meta"])
    out["queries"] = [data[off[i]:off[i + 1]].copy() for i in range(len(off) - 1)]
    return out
