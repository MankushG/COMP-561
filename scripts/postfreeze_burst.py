"""Shared 50-base query generator and candidate rescoring for the sim3 comparison."""
import time
import numpy as np
from postfreeze_joint import joint
from probalign import evaluate, genome, simulate3, sw
from probalign.combine import null_features
from x15_confgap_and_forward import glocal_forward_clip_window
import team_common as tc
root = tc.RES / 'team' / 'postfreeze_sim3'
rng = np.random.default_rng(561928)
fam = tc.families()['sim3']
model = tc.v9(fam).__self__
se = model.base.pick(50)
(seq, conf) = tc.load()
(s0, s1, _, alpha) = se.burst
(odds0, odds1) = (np.exp2(s0.astype(float)), np.exp2(s1.astype(float)))
seq50 = seq[100:150]
w = slice(100, 176)
expected = glocal_forward_clip_window(se.S[w], seq50, se.rescore_go, se.ge, 12.0)
observed = joint(odds0[w], odds1[w], conf[w], seq50, se.rescore_go, se.ge, 0.0, 12.0)
assert abs(expected - observed) < 0.02, (expected, observed)
se.rescore = None

def work(item):
    (kind, q, truth) = item
    feat = null_features(q, model.Sbar, model.Svar)
    feat[1] = 0
    hits = se.search(q)[:se.rescore_top]
    scores = []
    correct = []
    times = np.zeros(3)
    for h in hits:
        qq = q if h['strand'] == 1 else genome.revcomp(q)
        pad = len(q) - h['qend'] + h['qstart'] + se.rescore_pad
        w = slice(max(0, h['gstart'] - pad), min(len(seq), h['gend'] + pad))
        start = time.perf_counter()
        a = sw.glocal_burst_window(s0[w], s1[w], conf[w], qq, se.rescore_go, se.ge, alpha, 12.0)
        t1 = time.perf_counter()
        b = glocal_forward_clip_window(se.S[w], qq, se.rescore_go, se.ge, 12.0)
        t2 = time.perf_counter()
        c = joint(odds0[w], odds1[w], conf[w], qq, se.rescore_go, se.ge, alpha, 12.0)
        times += np.diff([start, t1, t2, time.perf_counter()])
        scores.append((a, b, c))
        correct.append(bool(truth and evaluate.is_correct(h['gstart'], h['gend'], h['strand'], *truth)))
    best = np.full(3, -np.inf)
    credit = np.zeros(3)
    if scores:
        scores = np.array(scores)
        best = scores.max(0)
        tied = scores >= best - 1e-09
        credit = (tied * np.array(correct)[:, None]).any(0) / tied.sum(0)
    return (kind, feat, best, credit, times)

def queries(iv, kind, n):
    """Draw within the given intervals, reserving a 51st source base for deletions."""
    starts = np.concatenate([np.arange(a, b - 50) for (a, b) in iv if b - a >= 51])
    if kind == 'uncertain_indel':
        cs = np.r_[0, np.cumsum(conf, dtype=float)]
        weakest = np.min(np.stack([(cs[starts + j + 8] - cs[starts + j]) / 8 for j in range(43)]), axis=0)
        starts = starts[weakest < 0.8]
    for p in rng.choice(starts, n):
        if kind in ('shuffled', 'reversed'):
            q = seq[p:p + 50]
            yield (kind, rng.permutation(q) if kind == 'shuffled' else q[::-1].copy(), None)
        else:
            length = int(rng.choice([49, 51])) if kind == 'uncertain_indel' else 50
            q = simulate3.sample_true_bases_corr(seq[p:p + length], conf[p:p + length], rng, 0.8)
            q = simulate3.evolve3(q, rng, mu=0.1, cpg_factor=6.0)
            pos = rng.integers(1, length - 1)
            if length == 49:
                q = np.insert(q, pos, rng.integers(4)).astype(np.uint8)
            if length == 51:
                q = np.delete(q, pos)
            strand = int(rng.choice([-1, 1]))
            yield (kind, q if strand == 1 else genome.revcomp(q), (p, p + length, strand))
