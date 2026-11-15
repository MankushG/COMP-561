"""Ablation of the final loop method (v3) under the primary score, on dev and devval."""
import numpy as np
from common import make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, psearcher, compare

CFG = {"v3 glocal+margin": ("marginal", "adapt-k7", "glocal", 0.5),
       "abl - margin (v2)": ("marginal", "adapt-k7", "glocal", 0.0),
       "abl - glocal (local + margin)": ("marginal", "adapt-k7", None, 0.5),
       "abl - marginal scores": ("ml", "adapt-k7", "glocal", 0.5),
       "abl - adaptive wildcard": ("marginal", "ml-k7", "glocal", 0.5),
       "abl - all (control, local, no margin)": ("ml", "ml-k7", None, 0.0)}
R = {}
for n, (sc, sd, rs, mw) in CFG.items():
    name = {"abl - margin (v2)": "v2 glocal", "abl - all (control, local, no margin)": "control ml-k7 ml local"}.get(n, n)
    R[n] = evaluate_method(name, psearcher(make_searcher(sc, 0.1, evalue=100.0, rescore=rs, margin_w=mw, **SEEDINGS[sd])), ("dev", "devval"))
for s in ("dev", "devval"):
    for n in list(CFG)[1:]:
        compare(R["v3 glocal+margin"][s], R[n][s], f"v3 vs '{n}' [{s}]")
