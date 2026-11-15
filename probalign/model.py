"""Scoring schemes. Each returns an L x 4 float32 matrix of scores in bits (a database-side PSSM)."""
import numpy as np

C_MAX = 0.9975  # conf is printed with 2 decimals: "1.00" means >= 0.995, not certainty
MU_MIN = 1e-3  # scorer divergence floor (keeps mismatch scores finite)
SCHEMES = ("ml", "expected", "marginal")


def effective_conf(conf, mu):
    """pi_i = P(query base == predicted base | homologous), marginalising the true base."""
    c = np.minimum(np.asarray(conf, dtype=np.float64), C_MAX)
    mu = max(mu, MU_MIN)
    return c * (1.0 - mu) + (1.0 - c) * mu / 3.0


def _fill(seq, match, mismatch):
    L = len(seq)
    S = np.repeat(np.asarray(mismatch, dtype=np.float64)[:, None], 4, axis=1)
    S[np.arange(L), seq] = match
    return S.astype(np.float32)


def pssm_marginal(seq, conf, mu):
    """s_i(y) = log2(P(y | column i) / 0.25), true base marginalised (proposed)."""
    pi = effective_conf(conf, mu)
    return _fill(seq, np.log2(4.0 * pi), np.log2(4.0 * (1.0 - pi) / 3.0))


def pssm_ml(seq, conf, mu):
    """Position-independent log-odds on the ML sequence. Uses the genome-wide mean
    effective confidence, i.e. the best *constant* match/mismatch scores (what a
    well-tuned BLAST on the ML sequence would use)."""
    pibar = float(effective_conf(conf, mu).mean())
    L = len(seq)
    return _fill(seq, np.full(L, np.log2(4.0 * pibar)), np.full(L, np.log2(4.0 * (1.0 - pibar) / 3.0)))


def pssm_expected(seq, conf, mu):
    """E_x[s(x, y)] under the column distribution: averages scores, not likelihoods."""
    mu = max(mu, MU_MIN)
    c = np.minimum(np.asarray(conf, dtype=np.float64), C_MAX)
    sm, smm = np.log2(4.0 * (1.0 - mu)), np.log2(4.0 * mu / 3.0)
    match = c * sm + (1.0 - c) * smm
    w = (1.0 - c) / 3.0
    return _fill(seq, match, w * sm + (1.0 - w) * smm)


def build_pssm(scheme, seq, conf, mu):
    return {"ml": pssm_ml, "expected": pssm_expected, "marginal": pssm_marginal}[scheme](seq, conf, mu)
