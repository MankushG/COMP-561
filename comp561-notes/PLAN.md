# PLAN — pBLAST: local alignment of an exact query against a probabilistic genome

COMP 561 Final Project #2. Grading is on the report: 50% originality of the
approach, 30% quality of the evaluation, 20% presentation. The plan is therefore
built around (a) a clearly stated, defensible definition of "optimal alignment",
(b) one genuinely new algorithmic component (probabilistic seeding), and
(c) an evaluation that can separate *why* something works or fails.

## 0. Data (facts measured before planning)

- `data/*.fa.txt`: most-likely (ML) base per position, L = 604,466, no N/gaps.
- `data/*.conf.txt`: c_i = P(ML base is correct), 2 decimals, range 0.39–1.00,
  mean 0.927. 12% of positions have c < 0.8; 17% are printed as exactly 1.00.
- Column model: P_i(b_i) = c_i, P_i(x) = (1 − c_i)/3 for the other three bases.
- Uncertainty is substantial for seeding: an 11-mer of the ML sequence is fully
  correct with mean probability only 0.49 (5% of windows: < 0.05).
- c = 1.00 is a rounded value, not certainty: clamp c to ≤ 0.9975 (`C_MAX`).

## 1. What is an optimal alignment? (scoring model)

Generative model for a query Q homologous to genome interval starting at i:
true ancestral base x_i ~ P_i; query base y = x_i with prob 1 − μ, else one of
the other three (μ/3 each) — Jukes–Cantor divergence μ; indels via an affine
pair-HMM. The unknown true base is **marginalised**:

    P(y | column i) = Σ_x P_i(x) M_μ(x, y)
    π_i = c_i(1 − μ) + (1 − c_i) μ/3            ("effective confidence")
    s_i(y) = log2( P(y | i) / q(y) ),  q = 1/4
           = log2(4 π_i)            if y = b_i
           = log2(4 (1 − π_i)/3)    otherwise

**Definition.** The optimal alignment of Q to the genome is the local alignment
maximising Σ s_i(y_j) − (affine gap costs): the Viterbi log-odds (bits) of
"Q is homologous to this locus" vs. "Q is random". It is a *database-side PSSM*
(L × 4): confident columns reward/punish strongly (+1.9 / −3.9 bits at μ=0.05),
uncertain columns hardly at all (c=0.4: +0.6 / −0.3 bits).

Because s is an exact log-odds score, Σ_y q(y) 2^{s_i(y)} = 1 for *every*
column, so the ungapped Karlin–Altschul λ is exactly ln 2 per bit regardless of
the confidence profile. This is a testable prediction (Section 4).

Scoring schemes compared in the same engine (all are L × 4 matrices):

| name | definition | role |
|---|---|---|
| `ml` | ignore c: fixed match/mismatch log-odds for divergence μ on the ML sequence | what BLAST does |
| `expected` | E_x[s_ml(x, y)] under P_i (average the scores) | the "obvious" generalisation |
| `marginal` | log-odds of the marginal likelihood (above) | proposed |

Gap costs: open/extend in bits, from pair-HMM indel-open δ and extension ε
(start: open = 8, extend = 1.5 bits; tuned on dev only).

## 2. Algorithm

1. **Probabilistic seed index (main original component).** For each genome
   window (seed pattern of weight k, contiguous or spaced) index *every* word w
   with P_i(w) = Π_j P_{i+j}(w_j) ≥ τ, not just the ML word. Enumerated by DFS
   with branch-and-bound on the remaining maximum probability; stored as a
   direct-address CSR table over 4^k keys.
   Argument: every index entry costs the same expected number of random hits
   (m/4^k per query) and yields P_i(w) expected true hits, so for a fixed index
   size an absolute probability threshold maximises expected true seed hits
   (unit-cost knapsack). Variants compared: `ml` (τ = ML word only),
   `abs-τ`, and `top-M per window`; k ∈ {7…12}; one spaced pattern.
2. **Ungapped X-drop extension** of each seed hit along its diagonal using the
   PSSM; one extension per diagonal region (per-diagonal last-end array).
3. **Gapped extension**: HSPs with ungapped score ≥ T_u trigger banded affine
   (Gotoh) local alignment with traceback in a window around the diagonal.
4. **Both strands** (search reverse-complemented query), overlap de-duplication,
   hits sorted by score.
5. **Significance.** E = K·m·n·e^{−λS}, n = 2L. λ, K fitted (Gumbel) on maxima
   of random queries scored by the exhaustive aligner; ungapped λ checked
   against the theoretical ln 2.
6. **Mapping posterior.** P(hit j is the origin | Q) = 2^{S_j} / (Σ_k 2^{S_k} + Z0),
   Z0 = prior mass of "no/undetected locus". A MAPQ analogue; its calibration
   is evaluated.

**Exhaustive oracle**: full Gotoh local alignment of the query against the
entire PSSM (O(mL), numba). Not a practical tool, but it gives the ceiling of
the scoring model, so that losses can be attributed to *seeding heuristics* vs.
*the scoring definition* vs. *intrinsic ambiguity* (repeats, lost signal).

## 3. Evaluation

**Simulated queries** (as suggested in the handout): pick origin and strand,
sample each base from P_i (raw c), then apply substitutions (rate μ) and indels
(open rate ρ, geometric length). Truth = genome interval + strand.

**Split.** Origins in [0, 0.8L) = *dev*; origins in [0.8L, L) = *held-out*.
The database is always the whole genome. The held-out query set is generated
once (fixed seed) when the evaluator is written, hashed, and not touched until
the single final run (`scripts/final_eval.py`, which writes a lock file and
refuses to run twice). All tuning (k, τ, X-drop, T_u, gaps, μ, λ/K, Z0) uses
dev queries or random (non-genomic) queries only.

**Metrics.** A hit is correct if same strand and it overlaps the true interval
by ≥ 50% of the shorter interval.
- top-1 accuracy; recall of the true locus at E ≤ 1e-3 / 10 (any rank)
- false hits per query at E ≤ threshold; rank of true hit
- seed-stage recall (was the true diagonal ever seeded?) and #seed hits/query
- time per query, index size and build time
- binomial (Wilson) 95% CIs on all proportions; paired comparisons (McNemar)
  between methods on identical queries.

**Baselines.**
- B1: NCBI `blastn` 2.17 on the ML sequence: `megablast` (default), `blastn`
  (word 11), `blastn-short` (word 7); top hit by bit score.
- B2: our own engine with `ml` seeds + `ml` scores (controls for implementation
  differences vs. NCBI BLAST).
- Oracle: exhaustive alignment under each scoring scheme.

**Experiments** (dev unless stated):
- E1 Sanity: tests; brute-force cross-check of DP; λ = ln 2 check.
- E2 Scoring ablation with exhaustive search: `ml` vs `expected` vs `marginal`
  across length ℓ ∈ {30, 50, 100, 200} × μ ∈ {0, .05, .1, .2} × indels {0, .02}.
  Isolates the value of the scoring definition from seeding.
- E3 Seeding trade-off: seed-stage recall vs. index size / random-hit rate for
  `ml`, `abs-τ`, `top-M`, across k and a spaced pattern.
- E4 Full pipeline vs. baselines on the E2 grid; stratified by mean confidence
  of the origin window (where should the gain be? is it there?).
- E5 Significance: E-value calibration on random queries *and* on shuffled real
  queries; posterior (MAPQ) calibration.
- E6 Robustness to model misspecification: queries generated with
  mis-calibrated confidences (c^γ) and with transition-biased errors, μ
  mis-set in the scorer.
- E7 Failure analysis: categorise every miss (not seeded / seeded but lost in
  extension / outscored by another locus = repeat / below threshold).
- E8 Runtime and scaling (query length, index parameters; extrapolation caveat:
  600 kb genome).
- E9 (final, once) frozen configuration + baselines on held-out queries.

Known threats to validity, to be discussed honestly: queries are simulated from
the same column model the scorer assumes (E6 probes this); confidences are
independent per column in the model but spatially clustered in the data; the
genome is small; repeats make "the" true locus ambiguous.

## 4. Phases

| # | deliverable |
|---|---|
| 1 | package skeleton, data loading, PSSM scoring schemes, tests |
| 2 | simulator, evaluator, frozen held-out query set |
| 3 | exhaustive Gotoh aligner (oracle) + brute-force tests |
| 4 | seed index, ungapped + gapped extension, search pipeline |
| 5 | statistics: λ/K fitting, E-values, posterior |
| 6 | BLAST baseline wrapper |
| 7 | dev experiments E2–E8, figures |
| 8 | final held-out evaluation E9, results summary |

Stack: Python 3.12, numpy, numba, scipy, matplotlib, pytest (conda env `.env`);
NCBI BLAST+ in `.blastenv`.

## 5. Amendments made during the work (all decided on dev data; reasons in EXPERIMENTS.md)

- **`ml` scheme** uses the best constant match/mismatch log-odds (genome-mean effective confidence) instead of
  assuming conf = 1, so the baseline scorer is not a straw man.
- **Seeding.** Word enumeration alone (the original idea) gave only +2–4 points of seed recall at equal cost
  (E3). Added *confidence-adaptive seed shapes*: each genome window is indexed under the shape (from a family)
  that avoids its least-confident columns; the query is probed with every shape. `top-M per window` was dropped
  in favour of a relative threshold ρ (tested, worse than absolute τ). Final seedings: `adapt-k7` (contiguous
  7-mer with ≤ 1 wildcard; sensitive) and `fam-w9` (best of 8 spaced weight-9 shapes; fast).
- **Statistics.** The pooled 2-parameter Gumbel fit was replaced by a 3-parameter fit with a finite-length
  correction β (E1b). The theoretical λ = ln 2 is not used.
- **Two-hit / X-drop gapped extension** were not implemented; gapped stage is full DP in a diagonal window.
- **Scorer divergence** μ_s = 0.1 is the primary setting (judgment call between top-1 and extra hits); 0.2 is
  reported as a variant.
- E6 additionally covers transition-biased errors; "μ mis-set in the scorer" is covered by the μ_s sweep in E2.

## 6. Research phase and the chosen design v2 (2026-11-15; see RESEARCH.md, EXPERIMENTS.md P0–P6)

A time-boxed literature survey and idea phase was added after the first pipeline (v1) existed. Twelve ideas
were listed, five prototyped on dev queries only:

| prototype | verdict |
|---|---|
| P1 Forward (sum over alignments) rescoring | no significant gain (+0.2 points, p = 0.29) — not adopted |
| P2 per-query divergence (max over μ_s of −ln E) | +0.5 points (p = 0.004) but redundant once glocal is used — not adopted |
| P3 learned reranker + isotonic calibration | +0.8 points; ablation shows it only learned "the whole query aligns"; calibration not better — replaced by P3b |
| P3b query-global (glocal) re-ranking | **+1.2 points (p = 1e-5), no training — adopted** |
| P4 reversed-genome decoy null | valid decoy, but decoy-fitted E-values are 2× conservative instead of 2× optimistic — optional mode only |
| P5 soft diagonal voting (probability + IDF weighted) | fails on repeats and on short divergent queries (−9 points candidate recall) — not adopted |

**Chosen design v2 ("pBLAST-map")**
1. Index: contiguous 7-mers; each genome window may wildcard its least-confident interior position (`adapt-k7`).
2. Ungapped X-drop (12 bits) on the marginal PSSM (μ_s = 0.1); HSPs ≥ 20 bits go to windowed Gotoh alignment
   (gaps 8/1.5), at most 30 per strand; local hits kept at E ≤ 100 (3-parameter Gumbel statistics).
3. **Re-rank the 10 best local hits by a query-global alignment score in a padded window** (the definition of
   the optimal alignment for the mapping task: the whole query is aligned, uncertainty marginalised per column).
4. Report: glocal rank, local score/E-value, analytic posterior from local scores.

Definition of optimality, revised: for *mapping* a query assumed homologous over its whole length, the optimal
alignment maximises the query-global marginal log-odds; for *local homology search* (possibly partial matches)
the local definition of §1 stands — the stress test in P6 shows glocal loses when ≥ ~1/3 of the query is
non-homologous.

**Final evaluation** of v2, v1, the control and baselines: once, on `heldout2/` (`scripts/final_eval2.py`).
The first held-out set (`heldout/`) was consumed by v1 before this phase; its results are reported as the
pre-registered evaluation of v1.
