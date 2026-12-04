"""Registry of methods evaluated on heldout4 (FINAL, ablations, and baselines).
A factory takes a family dict (team_common.families()) and returns search(q)."""
import numpy as np
import team_common as tc
from common import load, make_searcher, SEEDINGS

FINAL_NAME = "v9 (Bayesian clip + Markov burst + banded)"


def FINAL(fam):
    return tc.v9(fam)


def ablations():
    """Leave-one-out ablations of FINAL (name -> factory)."""
    return {"FINAL - Bayesian soft-clipping (pure glocal)": lambda fam: tc.v9(fam, clip=None),
            "FINAL - Markov burst-error DP (indep. cols)": lambda fam: tc.v9(fam, burst_alpha=0.0),
            "FINAL - glocal re-rank (local scores)": lambda fam: tc.v9(fam, rescore=None),
            "FINAL - composition-aware null": lambda fam: tc.v9(fam, nulladj=False),
            "FINAL - uncertainty model (ML scores)": lambda fam: tc.v9(fam, scheme="ml", burst_alpha=0.0),
            "FINAL - evolutionary model (Jukes-Cantor)": lambda fam: tc.v9(fam, scheme="marginal"),
            "FINAL - short-query candidates": lambda fam: tc.v9(fam, short=False),
            "FINAL - adaptive wildcard": lambda fam: tc.v9(fam, wildcard=False)}


def references():
    return {"v7": tc.v7,
            "v3 (JC, glocal + margin)": lambda fam: make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"]).search,
            "control (ML sequence, k=7, local)": lambda fam: make_searcher("ml", 0.1, evalue=100.0, **SEEDINGS["ml-k7"]).search}


def blast_runner(fam=None):
    from probalign import blast
    db = blast.make_db(load()[0])
    return lambda qs: blast.run_blast(db, qs, task="blastn-w7", evalue=1000.0, threads=4)
