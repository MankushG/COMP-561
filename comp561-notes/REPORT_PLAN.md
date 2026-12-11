# REPORT_PLAN — everything that was done, why, what it showed, and how it led to the final method

> **CORRECTION (2026-11-16, EXPERIMENTS.md EXT-0):** the figure "v7 reports only 10% of correct hits at 50% flank" (N17) quoted in this file was largely an artifact of evaluating 70- and 140-bp queries with thresholds and a null model calibrated only at 30/50/100/200 bp. With calibration at those lengths v7 scores 0.87-0.89 on chimeric queries overall (0.55-0.78 in the worst cells: 35-bp homology, 50% flank); the local statistic scores 0.96-0.97 and BLAST 0.91-0.92. The correct statement: v7 is clearly worse than a local statistic on partly homologous queries, and it is mis-calibrated at query lengths it was not calibrated on.
>
> **UPDATE (2026-12-03, EXPERIMENTS.md EXT-1..EXT-FINAL-FREEZE-V9):** `v9` adds four validated upgrades over `v7`: (1) fixed length-interpolated composition-aware null (zeroed collinear `log(m)`, 8 clean bins, tie-preserving subtraction; +1.0–1.2 pts on `chim`); (2) Bayesian length-scaled soft-clipped glocal DP $C(m)=12+4\log_2(m/50)$ (`chim` **0.9647/0.9736**, +9.2/+8.4 pts over `v7`, beating `v7 local`, `hybrid N17`, and `BLAST-w7`); (3) self-estimated 2-state inhomogeneous Markov ancestral-error-burst DP (`glocal_burst_window`, exact $2^m$ marginalization, truth-free $\hat{\alpha}=0.008/0.010$ on `orig`/`real` and `0.669` on `sim3`; **21/2 $p=6.6\times 10^{-5}$** on `sim3 devval3` → **0.9146/0.9271**); (4) diagonal-banded Gotoh + LUT `_log2add` (0/300 diffs; D3 single-thread 6.98/8.67/5.16/11.74 ms vs `v7` 6.68/8.74/6.15/15.92 ms, i.e. faster only for queries of 70 bp and longer, and slower than `v7` with the burst DP on; A1). Registered as `FINAL` in `scripts/final_method.py`.
>
> **READ FIRST:** the verification checklist at the end of `RULES.md`. The final method is `v9`; nothing in this
> project is a valid upper bound for it; post-heldout4 ideas are future work only.
>
> **AUDIT (2026-12-04, EXPERIMENTS.md A1):** the numbers below were re-checked against `results/` and match, but several
> interpretations were corrected; the corrected wording is used below and in §1, §4, §13, §14. Read A1 before writing.
>
> **UPDATE (2026-12-04, EXPERIMENTS.md F4, D1–D3, R1–R3, X10–X17 — READY FOR DEC. 5 REPORT):**
> - **One-shot `heldout4/` (22,400 unseen queries + 12,000 nulls; SPENT):** `v9` sens@1%FPR = `orig` **0.9422**, `real` **0.9362**, `sim3` **0.9176**, `chim` **0.9651** (+6.56 / +9.13 / +8.99 / +4.94 pts over `BLAST-w7`, all $p \le 6\times 10^{-40}$; +8.17 pts over `v7` on `chim`, $p=2.2\times 10^{-64}$; the earlier "1.2–1.6× faster than `v7`" is withdrawn, A1). Pure held-out ablations confirm Bayesian soft-clipping (+7.41 on `chim`, $p=2.8\times 10^{-60}$, 0.00 loss on `orig`) and Markov burst-error DP (+0.27 on `sim3`, `27/10`, $p=0.0076$, lower FPR).
> - **Real Human chr22 Validation (`R1`–`R3`, `hg19:42–43.1 Mb` vs boreoeutherian ancestor, zero simulator!):**
>   - `R1` (2,204 held-out real human queries on `anc >= 300 kb`; truth-free $\hat{\mu}=0.0843, \hat{\kappa}=3.13, \text{CpG}=2.30, \hat{\alpha}=0.022\to 0$): **`v9` 0.9691 (`30 bp 0.8981`)** beats `BLAST-w7` 0.8956 (**`172/7`, $p=2.8\times 10^{-42}$, +7.35 pts, +26.1 pts at 30 bp; +28.2 to +33.9 pts at 30 bp where `conf < 0.95`**), `v9 − glocal` (`64/3`), `v9 − uncertainty` (`58/7`), and `v9 − evo` (`21/0`, $p=9.5\times 10^{-7}$).
>   - `R2` (808 real contiguous human queries crossing 202 human-only insertion junctions, median 427 bp, 83% of inserted bases repeat-masked in hg19; 4 queries per junction, so p-values are optimistic): **`v9` 0.4041 (`50+50`: `0.6931`)** beats `v7` 0.2760 (**`120/20`, $p=1.4\times 10^{-18}$, +12.81 pts**) and `BLAST-w7` 0.3738 (`59/34`, $p=0.0124$, +3.03 pts) while tying pure local (`0.4072`).
>   - `R3` (440,737 aligned columns, 5,132 gaps): ancestral posteriors are approximately calibrated (`obs_mm 8.6% -> 43.9%` vs predicted `9.2% -> 48.5%`), AND **real indels are 2.8–3.1× enriched at `conf < 0.70`** (`26.74/kb` vs `8.66–9.50/kb`).
> - **Theoretical bounds & resolved limitations (`X12`–`X17`, `X10`–`X11`):**
>   - Indel reference detectors (`X12`/`X16`): `v9` is `0.46–1.06` pts (`orig`) and `1.83–1.99` pts (`sim3`) below a composition-adjusted true-locus detector and above the unadjusted one on `orig`, so these are **not upper bounds** (A1); `X14`: only 1/600 pruned `L<=50` indel hits would clear 1% FPR (candidate recovery would not help).
>   - Limitation #9 partly addressed (`X13`, `probalign/stats.py` `POTTailStats`): POT right-tail E-values calibrate `v9` on `nullval` to `0.73–1.20×` (`E=0.01..1.0`) but are `2.91×` optimistic on `nullrev` at `E<=0.01`; logistic MAPQ `ECE = 0.0032` (`Brier = 0.01191`), dominated by confident queries.
>   - Post-`heldout4` follow-ups (cleanly separated from frozen `v9`): complexity-aware soft-clipping (`X10`) cuts `nullrev` FPR by 23–28% (`3.02–3.38% -> 2.32–2.42%`, same nulls, A1) with zero intact loss; confidence-adaptive gap-open (`X15a`) wins `12/1` combined at γ=4 ($p=0.0034$; γ picked among three on validation data, exploratory); Bayesian Forward glocal (`X15b`) wins `35/13` combined ($p=0.0019$; lower shuffled-null FPR, higher reversed-null FPR on `sim3` and real human); negative result `X11` (confidence-guided strobemers lose to `fam-w9`/`adapt-k7` at 2× cost).
>   - Idle profiling (`X17`): 1.33–1.39× latency growth for 4× genome length; glocal DP is only 5.7–23.5% of query time (`orig`).
> - **8 visually verified publication figures in `report/figures/` (PDF + PNG):** `fig_pipeline`, `fig_h4_main`, `fig_h4_ablation`, `fig_h4_conf_and_cells`, `fig_real_human`, `fig_burst_and_robust`, `fig_bound_and_timing`, `fig_calibration_and_profiling` (X12 panel removed, A1). Bibliography verified in `report/refs.bib` (21 entries). 105/105 pytest tests passing.

Purpose: this file is the single briefing for writing the COMP 561 Final Project #2 report. It tells the whole
story in order (what was tried, why, what was found, what that changed), gives the final numbers, lists every
negative result, and proposes a report outline. 

Status on 2026-11-15: method work is finished and frozen. The final evaluation has been run once. **The report
itself has not been started.**

---

## 0. How to use this file

- Every number here was copied from `EXPERIMENTS.md` / `results/`. If a number is needed that is not here, look it
  up there (entry IDs such as "E2", "N3", "F3" are given throughout). Do not quote numbers from memory.
- Where things live:
  | file | content |
  |---|---|
  | `EXPERIMENTS.md` | every experiment (kept and failed), commands, exact numbers; leaderboard at the top; final evaluation = entry F3 at the end |
  | `PROGRESS.md` | short summary per phase |
  | `RESEARCH.md` | literature survey: which papers were actually opened, idea list, novelty checks |
  | `NOVELTY.md` | conservative statement of what is and is not new |
  | `PLAN.md` | original design document and its amendments |
  | `results/final3/summary.json`, `results/final3.log` | final held-out results |
  | `figures/` | fig1–fig9 (see §11 for what each shows and which data it uses) |
- Rules that still apply (from `RULES.md`): cite only papers listed as *opened* in `RESEARCH.md`; claim no novelty
  beyond `NOVELTY.md`; all three held-out sets are spent, so no further tuning; never edit `probalign/evaluate.py`
  or `probalign/simulate.py`.
- Grading weights to keep in mind: 50% originality, 30% quality/honesty of the evaluation, 20% presentation.

---

## 1. The project in one page

**Task.** Build a BLAST-like tool that aligns a short, exactly known DNA query to a long *probabilistic* genome:
at each position the data give the most likely base and the probability that it is correct; if it is wrong the other
three bases are equally likely.

**Final method ("v9", frozen 2026-12-03; `scripts/final_method.py`, `team_common.v9`).** v7 plus three changes:
1. *Seeding:* 7-mer index in which each genome window may replace its least-confident interior column by a wildcard;
   queries of 70 bases or fewer use 6-mers and looser candidate thresholds.
2. *Scoring:* position-specific log-odds scores that marginalise over the uncertain genome base
   (P(query base y | column i) = Σ_x P_i(x)·M(x→y)), with the substitution model M estimated from training queries
   (Jukes–Cantor, or Kimura + CpG). Ungapped X-drop, then diagonal-banded affine-gap alignment (new in v9; same results).
3. *Re-ranking:* the best local hits are re-scored by a whole-query ("glocal") alignment in which either query end may
   be soft-clipped at a cost C(m) = 12 + 4·log2(m/50) bits (new in v9). When the estimated error-burst parameter α̂ is
   at least 0.05 (only `sim3`, α̂ = 0.67), this step uses a 2-state Markov model of correlated genome errors (new in v9).
4. *Composition-aware null:* the chance score for a query of this composition and length is predicted (8 length bins,
   interpolated) and subtracted.
5. *Decision:* the best hit is reported if the adjusted score exceeds a threshold calibrated on shuffled null segments
   for a 1% false-positive rate.

**Headline result (heldout4, run once; entry F4).** Fresh queries from 24 confidence-matched 3-kb chunks (6,400 per
family, 3,200 for `chim`). Sensitivity at 1% FPR [95% CI]:

| method | orig | real | sim3 | chim |
|---|---|---|---|---|
| **v9** | **0.942 [0.936, 0.948]** | **0.936 [0.930, 0.942]** | **0.918 [0.911, 0.924]** | **0.965 [0.958, 0.971]** |
| v7 | 0.942 [0.936, 0.947] | 0.937 [0.931, 0.943] | 0.915 [0.908, 0.922] | 0.883 [0.872, 0.894] |
| our control (most-likely sequence, same engine) | 0.884 | 0.857 | 0.840 | 0.929 |
| NCBI blastn, word size 7 | 0.877 [0.868, 0.884] | 0.845 [0.836, 0.854] | 0.828 [0.818, 0.837] | 0.916 [0.906, 0.925] |

v9 vs BLAST paired wins/losses: 438/7, 602/6, 622/12, 178/11. v9 vs v7 differs only on `chim` (269/12); elsewhere it is
a tie (sim3 40/24, p = 0.06). The earlier held-out result for v7 (heldout3, F3: 0.924 vs BLAST 0.825) is history.
Disclose: heldout4 is fresh queries, but 20 of its 24 chunks lie in the region used to develop v1–v7 (A1).

**Real human chr22 (R1, one 1.1 Mb region, BLAST-anchored truth, ancestral-null thresholds):** v9 0.969 vs BLAST 0.896
(172/7), mostly at 30 bp (0.898 vs 0.638); v9 ≈ v7 (5/1, p = 0.22); the burst model was not active (α̂ = 0.022).

**Three findings worth building the report around.**
1. Using the probabilities properly helps, but *how* matters: averaging scores over the base distribution is worse than
   ignoring the probabilities; a hard "any base allowed" representation (variation graph) is far worse; marginalising
   the likelihood works. On heldout4 the uncertainty model is worth 0.8 / 2.7 / 3.3 / 1.6 points (orig/real/sim3/chim),
   and on real human DNA 2.2 points (7.7 at 30 bp).
2. Most of the gain over BLAST comes from asking the right statistical question: whole-query ranking (2.8 / 3.2 / 2.5
   points on orig/real/sim3) and the per-query chance level (2.1 / 1.4 / 1.0 / 2.5). Soft-clipping keeps whole-query
   ranking from failing on partly homologous queries (+7.4 on `chim`) but raises the reversed-null FPR by ~1.3 points.
3. What remains is mostly in short (30 bp), divergent queries. v7 was at its search ceiling (exhaustive search gained
   nothing). Neither U1 nor X12/X16 is a valid upper bound for v9: on heldout4 30-bp indel-free queries v9 exceeds U1 at
   μ ≥ 0.05 (0.585 vs 0.514 at μ = 0.2). Present them only as reference detectors (A1).

**Main limitations.** Simulated queries except one real human region; realised FPR 1.2–1.35% (shuffled) and 3.2–3.4%
(reversed genomic), not 1%; v9 is not faster than v7 for short queries or with the burst model, and slower than BLAST
at its default settings; see §13.

---|---|---|
| **v7** | **0.924 [0.919, 0.928]** | 0.950 |
| NCBI blastn, word size 7 (best BLAST setting) | 0.825 [0.818, 0.831] | 0.887 |
| our own control (most-likely sequence only, same engine) | 0.834 [0.827, 0.840] | 0.893 |

Paired comparison v7 vs BLAST: 1,339 queries won, 12 lost.

**Three findings worth building the report around.**
1. Using the probabilities properly helps, but *how* matters: the "obvious" generalisation (averaging scores over the
   base distribution) is worse than ignoring the probabilities; a hard "any base allowed" representation (variation
   graph) is far worse; marginalising the likelihood works.
2. Most of the gain over BLAST did not come from the probabilistic model alone. It came from asking the right
   statistical question: rank by whole-query alignment (3.8 points on held-out) and compare each query against its
   own chance level (2.7 points). The uncertainty model is worth 2.5 points, concentrated where the genome is unsure.
3. The final method is at its search ceiling (exhaustive search gains nothing) and, for queries without indels, at a
   likelihood-ratio upper bound. What remains unsolved is information-limited: 30-base queries at 10–20% divergence.

**Main limitations.** Evaluated on simulated queries only; glocal ranking fails when only part of the query is
homologous; 2–4× slower than BLAST; realised false-positive rate on structured null sequences is 1.2–1.8%, not 1%.

---

## 2. Data facts (entry X0)

- Genome length L = 604,466; alphabet ACGT only.
- Confidence: min 0.39, mean 0.927; 2.5% of positions below 0.5, 12.1% below 0.8, 21% below 0.9, 17% exactly 1.00.
- Probability that a most-likely k-mer is entirely correct (mean over windows): k=7 0.62, k=11 0.49, k=16 0.38,
  k=28 0.21. So exact-word seeding on the most-likely sequence loses about half of all 11-mer seeds before any query
  divergence. *This observation motivated probabilistic seeding.*
- Low-confidence positions cluster: P(c < 0.8 | previous c < 0.8) = 0.25 against 0.12 overall. *This later explained
  why the variation-graph baseline fails (G1).*
- The last 20% of the genome (held-out region) is less confident than the first 80% (dev region): mean 0.903 vs
  0.933; 17.2% vs 10.8% of positions below 0.8. All methods score lower on held-out data for this reason.

---

## 3. Evaluation framework (the 30% "evaluation" part of the grade)

### 3.1 Simulated queries
No real queries exist for this genome, so queries are simulated (`probalign/simulate.py`, frozen after the first
commit): draw a segment, sample the *true* base at each position from the stated distribution, add substitutions at
rate μ and indels, optionally reverse-complement.
- Grid: lengths {30, 50, 100, 200} × μ {0, 0.05, 0.1, 0.2} × indel rate {0, 0.02}.
- A hit is **correct** if it is on the right strand and overlaps the true interval by at least 50%
  (`probalign/evaluate.py`, frozen).
- Split: origins in the first 80% of the genome = development; last 20% = held-out. The database is always the
  whole genome.
- A second, more realistic simulator was added later (`probalign/simulate2.py`, a new file): substitutions follow
  Kimura with κ = 4 and transitions out of CpG are 6× more likely. Its parameters are *assumed*, not measured.

### 3.2 Metrics, and why the primary metric changed
- *First metric (phases 1–9):* raw top-1 accuracy among hits reported at E ≤ 10 (or 100).
- *Problem noticed:* this does not control false positives; a method can gain by reporting more weak hits.
- *Primary metric from the improvement loop onward:* **top-1 sensitivity at 1% false-positive rate**
  (`probalign/metric.py`). A query counts only if its best hit is correct *and* its ranking score exceeds the 99th
  percentile of null queries of the same length. Null queries = shuffled genomic segments from the dev region
  (`devsets/null.npz`, 1,000 per length). The threshold is calibrated separately for each method.
- The change must be stated in the report: early numbers (v1, v2 held-out) are raw top-1; later ones are at fixed FPR.
  The final evaluation reports both for every version.

### 3.3 Discipline
- Acceptance rule: a change is kept only if it beats the current best on the dev working set (1,920 queries) **and**
  on a separate validation set with a new seed (`devsets/devval.npz`, 4,800 queries), by a paired McNemar test.
- 95% Wilson confidence intervals everywhere; paired McNemar tests for comparisons.
- An **exhaustive oracle** (full dynamic programming over the genome with the same scores) separates "the search
  heuristic missed it" from "the scoring cannot distinguish it".
- "Too good / too bad to be true" checks were done whenever a result was surprising (listed in §8.6).
- 85 unit tests; dynamic-programming code is cross-checked against slow reference implementations.

### 3.4 Held-out sets: three were used, and why (must be disclosed)
| set | used for | when | note |
|---|---|---|---|
| `heldout/` | design v1 | before the research phase | raw top-1 metric. Its top-line had been seen before v2 was designed |
| `heldout2/` | design v2 + ablation | after the research phase | generated before any research prototype; same region as `heldout/` |
| `heldout3/` | **final: v7, all earlier versions, baselines, ablations** | 2026-11-15, once | generated before the improvement loop began; never read until the final run |

All three come from the same genome region (last 20%) with different seeds. Each was used exactly once, guarded by a
lock file and a checksum. A dry run of the final script on dev data reproduced every dev number exactly before the
held-out set was opened.

---

## 4. The final method in detail, with the reason for each part

Code: `scripts/team_common.py` `v9(fam)` = `v6.build(SCHEME, margin=0.0, prune=0.3, clean=True, bins=v6.BINS_FULL,
interp=True, drop_logm=True, clip=(12.0, 4.0), burst_alpha=α̂, use_banded=True)`; SCHEME = `"marginal"` (orig, chim),
`"evo:kappa=2.97,cpg=4.55"` (real) or the `sim3` estimate from `results/team/evo3.json`. The table below is v7's design;
v9 adds the three rows marked "v9". Engine in `probalign/` (`index.py`, `search.py`, `sw.py`,
`model.py`, `submodel.py`, `combine.py`).

| step | what | why (evidence) |
|---|---|---|
| Score model | PSSM over the genome: s_i(y) = log2( Σ_x P_i(x)·M(x→y) / 0.25 ), M = substitution model at divergence 0.1 | This is the likelihood of the query base given everything known about the column. Beats ignoring confidences (E2), and "expected score" is worse than ignoring them |
| Substitution model M | Jukes–Cantor, or Kimura + CpG with parameters estimated from confidently aligned gap-free hits | +1.5–1.8 points when queries evolve with transition bias; nothing lost when they do not, because the estimate falls back to ≈ Jukes–Cantor (T1, T2, T5) |
| Seeds | contiguous 7-mers; each genome window may wildcard its least-confident interior column (one index entry per window) | covers the most likely place for a genome error at no extra index cost (E3). Small effect at fixed FPR: 0.5 points |
| Short-query candidates | for queries ≤ 70 bp: 6-mers, ungapped trigger 14 bits (otherwise 20), up to 60 gapped alignments (otherwise 30), keep local hits to E ≤ 1,000, re-rank the top 20 (otherwise 10) | under the final statistic the search was losing ~1 point on short divergent queries (N6); this recovers it (N8/N9) |
| Extension | ungapped X-drop (12 bits), then affine-gap alignment in a window (gap open 8, extend 1.5 bits) | standard BLAST design; gap costs barely matter (E2, T4, N15) |
| Re-ranking | re-score the best local hits with an alignment forced to cover the whole query (free ends on the genome side) | a query is a whole piece of the genome, so the right question is "where does the *whole* query fit". Largest single gain (P3b, N11, F3) |
| Composition-aware null | linear model per length (8 features: intercept, log length, exact mean and sd of the query's ungapped score at a random locus computed from its base counts and the PSSM's per-base moments, base entropy, dinucleotide entropy, longest homopolymer fraction, GC) predicts the chance-maximum score; subtract it | chance scores depend strongly on query composition; a length-only threshold is too strict for some queries and too loose for others (N3) |
| Soft-clipping (v9) | either query end may be left unaligned in the glocal step at cost C(m) = 12 + 4·log2(m/50) bits | whole-query ranking failed on partly homologous queries; +7.4 points on heldout4 `chim`, no loss elsewhere, but +1.3 points reversed-null FPR (EXT-5, F4, A1) |
| Markov error bursts (v9) | 2-state Markov chain over genome-error indicators, exact sum over trajectories; α estimated from training hits, used only if α̂ ≥ 0.05 | +0.27 points on heldout4 `sim3` (27/10); inactive on orig, real and real human (α̂ ≈ 0.01–0.02) (EXT-6, F4, R1) |
| Banded alignment (v9) | diagonal-banded Gotoh in the gapped stage | same top hits (0/300 differences), faster for queries ≥ 100 bp (EXT-8, D3) |
| Null fix (v9) | 8 length bins with log-length interpolation; collinear log(m) term removed | the old per-bin fit was unstable; +1.0–1.2 points on `chim` (EXT-1) |
| Decision | report the best hit if adjusted score > threshold for 1% FPR | — |
| Speed | compiled de-duplication of hits; stop processing candidates whose ungapped score is below 0.3× the best gapped score so far | identical per-query results on all four dev sets, 2–4× faster (N13) |

Not in the final method although once accepted: the **uniqueness margin** (added in v3, removed in v7; see §5.5).

Cost (D3, single thread, 30 / 50 / 100 / 200 bp): v9 6.98 / 8.67 / 5.16 / 11.74 ms; with the burst DP 7.86 / 10.35 /
7.40 / 19.53 ms; v7 6.68 / 8.74 / 6.15 / 15.92 ms. BLAST word 7: 2.2 / 2.6 / 3.7 / 6.0 ms at `-evalue 10` (E8), but
36 / 32 / 120 / 141 ms at the `-evalue 1000` needed for fixed-FPR evaluation (D3); report both. Memory: two seed indexes of about 4 MB each plus a 9.7 MB PSSM.

---

## 5. The story in order: what was done, why, what it showed, what it led to

Version names used throughout: control → v1 → v2 → v3 → v4 → v5 → v6 → v7.

### 5.1 Foundations (phases 0–6; entries X0, E1, E1b, B1, E3, E3c)

1. **Looked at the data first (X0).** Found the facts in §2. *Led to:* the idea that seeding, not only scoring,
   must handle uncertainty.
2. **Defined three scoring schemes** as PSSMs over the genome:
   - `ml`: ignore confidences (best constant match/mismatch scores, so it is a fair baseline, not a straw man);
   - `expected`: average the substitution score over the base distribution (the "obvious" generalisation);
   - `marginal`: log-odds of the marginal likelihood (formula in §4).
3. **Froze the simulator, evaluator and first held-out set** before any tuning.
4. **Statistics check (E1, E1b).** Theory says exact log-odds scores should have λ = ln 2 per bit. *Found:* pooled
   λ = 0.55; rises with query length (0.60 at 30 bp to 0.68 at 1,000 bp). Cause: a finite-length edge effect (a
   23-bit chance segment covers ≥ 12 columns, a large part of a 30-mer). *Led to:* a 3-parameter Gumbel fit with an
   edge correction (λ = 0.638, β ≈ 17) instead of the theoretical value. **A prediction that failed; report it.**
5. **BLAST baselines (B1).** megablast 0.224 top-1, blastn (word 11) 0.797, blastn-short 0.823, **blastn with word
   size 7: 0.915**. *Led to:* word-7 blastn is "the baseline to beat" everywhere; default settings would have been
   a straw man.
6. **Seeding experiments (E3, E3c).**
   - *Idea A, word enumeration:* index every k-mer whose probability exceeds a threshold (the approach of the
     uncertain-string literature). *Found:* only +2–4 points of seed recall at equal cost; an uncertain column needs
     3 extra entries and alternatives multiply. **The original seeding idea was weak.**
   - *Idea B, confidence-adaptive shapes (triggered by A's failure):* let each window wildcard its least-confident
     columns: one entry covers all four bases there. *Found:* +3.5 to +5 points of seed recall at zero extra cost.
   - *Honest control:* a single classical spaced seed (PatternHunter shape, no probabilities) gives most of the same
     gain. Per-window shape choice adds about +2 points on top and saturates with 2 shapes.
   - *Led to:* two seedings kept: `adapt-k7` (7-mers, one adaptive wildcard; most sensitive) and `fam-w9`
     (weight-9 spaced family; 14× fewer seed hits).

### 5.2 First full system, v1 (phases 7–8; entries E2, E4, E4a, E5, E6, E7, E8, E9)

7. **Scoring ablation with exhaustive search (E2)**, so that seeding cannot confound it. Top-1 at scorer divergence
   0.1: marginal 0.941, ml 0.932, expected 0.897 (marginal vs ml p = 0.0004).
   - *Found:* the gain of marginal scoring is confined to the lowest-confidence quartile of origins (0.896 vs 0.861;
     BLAST 0.822); elsewhere all methods tie.
   - *Found:* **"expected score" is worse than ignoring confidences** (averaging log scores over-penalises
     uncertain columns; Jensen's inequality).
   - *Decisions:* gaps 8/1.5 (gap costs made no difference); scorer divergence 0.1 as a compromise.
8. **Pipeline (E4).** `adapt-k7` + marginal = **v1**: 0.933 top-1 on dev; exhaustive oracle 0.941; BLAST 0.914; our
   control (plain 7-mers, ml scores) 0.919. *Found:* about a quarter of the gap to BLAST is implementation, not
   model, which is why the control is reported alongside BLAST everywhere. With weight-9 seeds the method only
   *ties* BLAST.
9. **Failure analysis (E7).** Of 129 misses: 43 unseeded and beyond the oracle too, 13 seeding losses, 18 extension
   losses, 20 below the E-value cut-off even for the oracle, 35 outscored by another locus. 95 are 30-mers.
   *Led to:* search heuristics can gain at most ~1.6 points; further progress needs better ranking/statistics.
10. **Calibration (E5).** E-values are accurate on uniform random queries, 2× optimistic on shuffled genomic
    sequence and 4–10× optimistic on reversed genomic sequence. Posterior probabilities usable above 0.5,
    over-confident below. *Led to (later):* the fixed-FPR metric and the composition-aware null.
11. **Robustness (E6).** The advantage over the control persists if the confidences are over-stated (it grows) or
    errors are transition-biased, and vanishes (p = 0.26) if the genome is more reliable than stated.
12. **Timing (E8).** Slower than BLAST for queries ≥ 50 bp. The first timing run was contaminated by machine load
    and discarded.
13. **First held-out evaluation (E9, `heldout/`).** v1 0.918 [0.913, 0.922] raw top-1; BLAST word 7 0.883; control
    0.891; exhaustive oracle 0.931. Lowest-confidence quartile: 0.848 vs 0.776 for BLAST.

### 5.3 Research phase and v2 (phase 9; `RESEARCH.md`, entries P0–P6, E10)

*Why:* After v1 existed, a literature survey and cross-field exploration were conducted. Nine sources were opened
(§10); twelve ideas were listed, ranked and the most promising prototyped on dev data only.

| prototype | borrowed from | result | conclusion |
|---|---|---|---|
| P1 Forward score (sum over all alignments) | profile HMMs (HMMER3) | 0.9349 vs 0.9328, p = 0.29 | no gain: for short DNA queries one alignment dominates |
| P2 per-query divergence (best of three scorers) | empirical Bayes | 0.9375, p = 0.004 | small gain; redundant once glocal ranking was in |
| P3 learned re-ranker (logistic, 15 features) | ML ranking | 0.9411, p = 0.0009 | **the whole gain was one feature: fraction of the query covered.** Confidence features had no effect |
| **P3b glocal re-ranking** | model-based version of what P3 learned | **0.9443–0.9448**, p ≈ 1e-5 | better than the learned model, no training. **Adopted → v2** |
| P4 decoy null (reversed genome) | proteomics target–decoy | turns a 2× optimistic error into a 2× conservative one | not better calibration; optional only |
| P5 soft diagonal voting | speech-lattice search + IR term weighting | candidate recall 0.86 vs 0.95 | failed: votes cannot separate repeat copies; short diverged queries have too few intact seeds |

- *Key insight of this phase:* the learned re-ranker pointed at a modelling fact. For *mapping*, the optimal
  alignment is the best alignment of the **whole query**, not the best local segment. This changes the answer to
  "what is the optimal alignment under this probabilistic model".
- *Suspicion check:* glocal ranking beat the *local* exhaustive oracle (0.944 vs 0.941). Not leakage: the oracle
  optimises a different objective.
- *Known weakness found immediately (P6 stress test):* with 50% non-homologous flank, glocal is worse than local
  (0.908 vs 0.945 raw top-1).
- **v2 = adaptive-wildcard 7-mers + marginal scores + glocal re-ranking.** Dev ablation: each part 0.7–1.2 points.
- **Second held-out evaluation (E10, `heldout2/`):** v2 0.933 [0.928, 0.937] raw top-1; v1 0.917; BLAST 0.879;
  control 0.887; local oracle 0.930. Lowest-confidence quartile: 0.888 vs 0.778 for BLAST (+11 points).

### 5.4 Improvement loop and v3 (phase 10; entries L0–L8, ceiling check)

*Why:* An iterative improvement loop was run with a fixed primary score. This is where the metric became sensitivity at 1% FPR
(§3.2). Baselines under the new metric (dev / validation): BLAST 0.862 / 0.869; control 0.871 / 0.876; v1 0.892 /
0.896; v2 0.910 / 0.915.

- Error analysis of v2: 5.0% true locus never among the hits; 3.4% correct top hit but below the threshold.
- **L3, uniqueness margin (accepted → v3):** add 0.5 × min(gap to the runner-up, 15 bits) to the best score. Idea: a
  chance maximum has close competitors, a true hit stands alone. +1.0 dev, +0.85 validation (p = 2e-9).
  **v3: 0.920 / 0.923.**
- Discarded: L1 more candidates (raw top-1 up, primary score unchanged: the extra loci are not significant); L2
  multiple divergences; L4 decoy-normalised score; L5 richer margins; L6 length-adaptive seed size (raw top-1 +1.0
  to +1.7 but no gain at fixed FPR); L7 learned significance (rediscovers glocal + margin, nothing more); L8 decoy as
  a competitor.
- **Ceiling check:** exhaustive glocal search with the same statistic: 0.922 vs v3 0.920 (p = 0.70). *Led to:* the
  search is no longer the limit; only a more informative *statistic* can help. The loop stopped after five
  consecutive ideas without a gain.
- Ablation of v3: adaptive wildcard seeds no longer significant under FPR control (0.3 points, p = 0.11).

### 5.5 "Step back" phase and v4 → v7 (phase 11; entries T, G, U, N)

*Why:* Five follow-up questions were examined: a more realistic evolutionary model, upper bounds,
graph-aligner baselines, new ideas, and a full ablation.

14. **Evolutionary model (T0–T2, T5) → v4.**
    - *Why:* real descendants do not mutate uniformly (transitions > transversions; CpG decay).
    - *What:* generalised the scorer to any substitution matrix (Kimura, HKY, GTR, CpG factor); built simulator 2;
      estimated the parameters from the queries themselves (align with v3, keep confident gap-free hits, count
      transitions/transversions at columns with confidence ≥ 0.99).
    - *Found:* estimates κ̂ = 2.97 (truth 4), CpG ×4.55 (truth 6), biased toward 1 because "confident" columns still
      contain some ancestral errors. On original-simulator queries the estimate is κ̂ = 1.07, CpG ×1.14 (truth 1, 1).
    - *Result on realistic queries:* Jukes–Cantor 0.903 / 0.902 → Kimura + CpG 0.921 / 0.917 (p ≤ 4e-7). True
      parameters would give 0.922 / 0.919, so estimation recovers ~90% of the gain. Original simulator: a tie.
    - **v4 = v3 with the estimated substitution model.**
15. **Graph-aligner baseline (G1).**
    - *Why:* a natural alternative is to represent uncertain positions as alternatives in a variation graph.
    - *Found:* GraphAligner on a graph with a 4-way bubble wherever confidence < 0.8: **0.504 / 0.517**. Same
      aligner on the plain most-likely sequence: 0.825 / 0.826. With bubbles below 0.95: 0.05.
    - *Why it fails (investigated because it looked too bad):* uncertain positions cluster, so the graph has runs of
      consecutive bubbles that match *any* sequence; null 200-mers reach alignment scores near 100 instead of 18.
    - *Conclusion:* a hard "allowed / not allowed" representation discards exactly the information the
      probabilities carry. Caveat: one aligner, one parameter set, designed for long reads.
16. **Upper bounds (U1).**
    - *Why:* to know how much headroom is left.
    - Single-locus likelihood-ratio test (knows the origin): power 1.0 everywhere, so it is useless as a bound.
    - Genome-wide bound: the true-locus likelihood ratio must beat the 99th percentile of the chance maximum over
      the genome. 1.0 everywhere except 30 bp (0.993 / 0.964 / 0.892 / 0.514 at μ = 0 / 0.05 / 0.1 / 0.2) and 50 bp
      at μ = 0.2 (0.944).
    - *Led to:* the remaining gap is in three cells only (30 bp at μ ≥ 0.1; 50 bp at μ = 0.2).
17. **Attempts to close that gap that failed.** T3 matching the scorer's divergence to the query: even an oracle
    that knows the true μ gains only 0.5 points. T4 stiffer gap costs: nothing; indel queries lose.
18. **Composition-aware null (N3) → v5.**
    - *Why:* after T3/T4 the gap was in short queries, and the threshold depended only on length, although chance
      scores depend on composition (E5 had shown this).
    - *Result:* v3 0.920 / 0.923 → 0.927 / 0.936 (validation p = 1e-14); realistic simulator 0.921 / 0.917 →
      0.929 / 0.925.
    - *Suspicion checks (N4, N5):* realised FPR on untouched nulls rose slightly (0.77% → 1.15%), so both methods
      were re-calibrated on one common 10,000-query null: the gain remained (validation 62/5, p = 1e-13). The gain
      is not a looser threshold.
    - A richer predictor gave nothing; R² of the predictor is only 0.23–0.49.
19. **The search gap reopened (N6), then closed (N8/N9) → v6.**
    - With the sharper statistic, exhaustive search scored 0.9365 against v5's 0.927: the heuristics were losing a
      point again, in short divergent queries.
    - The short-query candidate settings that had been *rejected* in the loop (L6) were re-tested and now passed:
      0.934 / 0.940 (original simulator), 0.944 / 0.9375 (realistic).
    - *Lesson:* a rejected idea can become useful after another component changes. The extra loci were found
      before too, but only became *significant* once the null was composition-aware.
20. **Ablation of v6 (N10) → v7.** Removing the uniqueness margin *improved* the score: +0.7 / +0.5 on the original
    simulator (p ≤ 2e-4), neutral on the realistic one. Likely reason: the composition-aware null already captures
    what the margin approximated, and short queries now carry 20 candidates so close runners-up are common even for
    true hits. **v7 = v6 without the margin: 0.941 / 0.945 and 0.946 / 0.939.**
    - *Lesson:* an accepted component had to be removed later; ablations must be repeated after every change.
21. **Checks on v7 (N12, N16).** Exhaustive ceiling for v7's statistic 0.9401 vs v7 0.9406 (p = 1.0). Realised FPR on
    fresh nulls: 1.2% shuffled genomic, 1.6% uniform, 1.8% reversed genomic. A 20,000-query calibration null leaves
    v7 unchanged (0.940 / 0.944; realised 1.28%).
22. **Speed (N13).** Profiling showed 29 of 41 ms in a pure-Python de-duplication; compiled it; added candidate
    pruning. Identical per-query outcomes, 2–4× faster.
23. **More negative results.** N7 confidence re-calibration (the calibration map is recovered well, but the gain is
    +0.3 to +0.7 and not significant on validation); N14 heteroscedastic null; N15 gap costs matched to the indel
    process.
24. **Partial homology (N17), an important limitation.** Chimeric queries with a random flank:

    | method | dev | validation | 30% flank | 50% flank |
    |---|---|---|---|---|
    | v7 | 0.941 | 0.945 | 0.930 | **0.100** |
    | local statistic (v7 without glocal) | 0.909 | 0.9115 | 0.960 | 0.940 |
    | hybrid (better of the two, each on its calibrated scale) | 0.937 | 0.940 | 0.964 | 0.9275 |

    v7 still ranks the right locus first 95% of the time on half-chimeric queries, but the glocal score falls below
    the significance threshold. The hybrid fixes this at a cost of 0.4–0.6 points on fully homologous queries, so it
    failed the acceptance rule and is offered as a "robust mode", not as the main method.

### 5.6 Final evaluation (phase 12; entry F3) — see §6.

### 5.7 Development leaderboard (sensitivity at 1% FPR, dev / validation)

| version | what was added | original simulator | realistic simulator |
|---|---|---|---|
| BLAST word 7 | — | 0.862 / 0.869 | 0.852 / 0.840 |
| control | our engine, most-likely sequence only | 0.871 / 0.876 | — |
| v1 | marginal scores + adaptive wildcard seeds | 0.892 / 0.896 | — |
| v2 | + glocal re-ranking | 0.910 / 0.915 | — |
| v3 | + uniqueness margin | 0.920 / 0.923 | 0.903 / 0.902 |
| v4 | + estimated substitution model | 0.920 / 0.923 | 0.921 / 0.917 |
| v5 | + composition-aware null | 0.927 / 0.936 | 0.929 / 0.925 |
| v6 | + short-query candidates | 0.934 / 0.940 | 0.944 / 0.9375 |
| **v7** | − uniqueness margin | **0.941 / 0.945** | **0.946 / 0.939** |
| GraphAligner, linear / variation graph | — | 0.825 / 0.826 and 0.504 / 0.517 | — |

---

## 6. Final held-out results (entry F3; `results/final3/`)

12,800 queries (800 per length × divergence cell; half with indels), original simulator, origins in the last 20% of
the genome. Thresholds calibrated per method on dev-region nulls. "Fresh FPR" = realised rate on 4,000 new shuffled
segments from the held-out region.

| method | sensitivity at 1% FPR [95% CI] | raw top-1 | fresh FPR | v7 vs it (wins / losses) |
|---|---|---|---|---|
| **v7** | **0.9238 [0.9191, 0.9283]** | 0.9495 | 1.00% | — |
| v6 | 0.9172 [0.9123, 0.9218] | 0.9495 | 0.88% | 100 / 15, p = 1e-16 |
| v5 | 0.9105 [0.9055, 0.9154] | 0.9325 | 0.83% | 203 / 33 |
| v3 | 0.9024 [0.8971, 0.9074] | 0.9325 | 0.97% | 301 / 26 |
| v2 | 0.8945 [0.8891, 0.8997] | 0.9325 | 1.27% | 393 / 17 |
| v1 | 0.8714 [0.8655, 0.8771] | 0.9181 | 1.15% | 683 / 12 |
| control | 0.8339 [0.8273, 0.8402] | 0.8932 | 1.03% | 1,217 / 12 |
| BLAST word 7 | 0.8248 [0.8181, 0.8313] | 0.8870 | 0.85% | 1,339 / 12 |
| hybrid (robust mode) | 0.9177 [0.9128, 0.9223] | 0.9454 | 1.03% | 83 / 4, p = 3e-20 |

(v4 is identical to v3 on this simulator, so it has no separate row.)

**Ablation of v7 on held-out data** (sensitivity when one component is removed; points lost):

| removed | sensitivity | points lost | v7 wins / losses |
|---|---|---|---|
| glocal re-ranking | 0.8859 | 3.8 | 505 / 20 |
| composition-aware null | 0.8966 | 2.7 | 365 / 16 |
| uncertainty model (use most-likely-sequence scores) | 0.8984 | 2.5 | 367 / 42 |
| short-query candidates | 0.9124 | 1.1 | 162 / 16 |
| adaptive wildcard seeds | 0.9188 | 0.5 | 103 / 39, p = 8e-8 |

**Per cell** (columns μ = 0, 0.05, 0.1, 0.2):

| length | v7 | v3 | BLAST word 7 |
|---|---|---|---|
| 30 bp | 0.953 0.901 0.754 0.420 | 0.935 0.861 0.693 0.313 | 0.843 0.681 0.487 0.158 |
| 50 bp | 0.994 0.990 0.975 0.828 | 0.991 0.983 0.956 0.743 | 0.963 0.934 0.840 0.478 |
| 100 bp | 1.000 0.999 0.999 0.971 | 1.000 0.999 0.999 0.968 | 0.996 0.989 0.984 0.855 |
| 200 bp | 1.000 1.000 0.999 1.000 | 1.000 1.000 0.999 1.000 | 1.000 1.000 0.999 0.993 |

**How to read it (say this in the report):**
- Every method is lower than on dev (v7 0.941 / 0.945 there; BLAST 0.862 / 0.869) because the held-out region has
  lower confidence (§2). It is not overfitting specific to v7: the baselines drop more (BLAST −3.7 to −4.4 points,
  v7 −1.7 to −2.1), so the gap over BLAST *widens* to 9.9 points from 7.6–7.9.
- The order of all versions and the sign of every ablation match dev.
- The uncertainty model matters more here (2.5 points) than on dev (1.0–1.4), as expected with lower confidence.
- The adaptive wildcard, not significant on dev under FPR control, is significant here but small.
- All gains are in short and/or divergent queries; at ≥ 100 bp and μ ≤ 0.1 every method is near 1.0.
- Not covered by held-out data: the realistic simulator, chimeric queries, timing.

---

## 7. What each component is worth (dev ablation of v7, entry N11)

Points lost when removed (dev / validation):

| component | original simulator | realistic simulator |
|---|---|---|
| glocal re-ranking | 3.1 / 3.4 | 3.3 / 2.9 |
| composition-aware null | 3.0 / 2.9 | 2.9 / 2.1 |
| uncertainty model | 1.4 / 1.0 | 2.7 / 2.85 |
| evolutionary model (vs Jukes–Cantor) | n/a | 1.6 / 1.5 |
| short-query candidates | 1.15 / 0.9 | 1.7 / 1.2 |
| adaptive wildcard seeds | 0.5 / 0.4 | 0.4 (p = 0.14) / 0.4 |
| adding the margin back (= v6) | 0.7 / 0.5 | 0.2 / 0.1 (n.s.) |

Honest framing for the report: the two largest contributors (glocal ranking, composition-aware null) are not about
the probabilistic genome as such; they would help an ordinary aligner too. The parts specific to the probabilistic
genome (uncertainty model, wildcard seeds) are worth about 1.5–3 points, more where confidence is low.

---

## 8. Supporting analyses

### 8.1 Search ceiling
Exhaustive search with the same statistic vs the heuristic pipeline (dev): v3 0.922 vs 0.920 (p = 0.70); v5 0.9365
vs 0.927 (gap reopened); v7 0.9401 vs 0.9406 (p = 1.0). The final method loses nothing to its heuristics.

### 8.2 Upper bound vs v7 (validation set, original simulator; 150 queries per cell)

| length, μ | bound | indel-free: BLAST / v3 / v7 | with indels: BLAST / v3 / v7 |
|---|---|---|---|
| 30, 0 | 0.993 | 0.939 / 0.993 / 0.993 | 0.897 / 0.933 / 0.947 |
| 30, 0.05 | 0.964 | 0.869 / 0.956 / 0.973 | 0.792 / 0.873 / 0.913 |
| 30, 0.1 | 0.892 | 0.692 / 0.827 / 0.893 | 0.513 / 0.747 / 0.800 |
| 30, 0.2 | 0.514 | 0.213 / 0.400 / 0.540 | 0.260 / 0.373 / 0.520 |
| 50, 0.1 | 0.995 | 0.937 / 0.993 / 0.993 | 0.893 / 0.947 / 0.980 |
| 50, 0.2 | 0.944 | 0.619 / 0.860 / 0.920 | 0.489 / 0.747 / 0.860 |
| 100, 0.2 | 1.000 | 0.963 / 1.000 / 1.000 | 0.892 / 0.947 / 0.953 |

Caveats to state: the bound knows the origin and μ, ignores gaps, and uses a threshold that depends on length only.
v7's threshold adapts to composition, so v7 can nominally exceed it (0.540 vs 0.514); with 150 queries per cell the
uncertainty is ±4–8 points. No bound was computed for queries with indels or for the realistic simulator.

### 8.3 False-positive rate actually achieved
Nominal 1%. On nulls never used for fitting or calibration: shuffled genomic 1.2%; uniform random 1.6%; reversed
genomic (keeps low-complexity structure) 1.8%; with a 20,000-query calibration null 1.28%; on held-out-region
shuffled nulls 1.00%. The null used for calibration has no repeats, so the real rate on genuine non-homologous
sequence is unknown and probably higher.

### 8.4 E-values and posteriors (older, raw-score statistics; E5, E6, E9, E10)
E-values are calibrated for uniform random queries, optimistic by 2× on shuffled genomic and 4–10× on reversed
genomic nulls. Posterior of the top hit: reliable above 0.5; over-confident below (v1), under-confident below (v2,
because the posterior is built from local scores while ranking is glocal). Not fixed.

### 8.5 Robustness to a wrong model (E6, N7, T2)
- Confidences over-stated (true P = c²): advantage over the control grows. Under-stated (√c): advantage vanishes.
- Errors 80% transitions: advantage unchanged.
- Re-calibrating confidences from aligned queries recovers the true map well (0.80 → 0.64, truth 0.64) but gains only
  0.3–0.7 points.
- Wrong substitution model costs 0.2–0.7 points; right one gains 1.5–1.8.

### 8.6 "Suspicious result" checks that were made
- Glocal beat the local exhaustive oracle → different objective, not leakage (P3b, E10).
- Pipeline correct where the oracle is wrong on a few queries → oracle found a higher-scoring repeat copy (E4).
- Diagonal voting looked too bad → verified on exact 200-mers; the idea fails, not the code (P5).
- GraphAligner looked too bad → null queries score ~100 on the bubble graph (G1).
- Null adjustment gain → re-checked on a common calibration null and fresh nulls (N4, N5).
- A 10-bp block-shuffled "null" turned out not to be a null (blocks still match their origin) and was discarded (P4).
- Final script dry-run on dev reproduced every leaderboard number exactly before the held-out run (F3).

---

## 9. Negative results (all of them; "failed ideas count")

| idea | why tried | outcome | why it failed |
|---|---|---|---|
| λ = ln 2 from theory | exact log-odds scores | λ = 0.55–0.68 | finite-length edge effect; asymptotics approached slowly |
| "expected score" scoring | obvious generalisation | 0.897 vs 0.932 for ignoring confidences | averaging log scores over-penalises uncertain columns |
| word enumeration index | uncertain-string indexing literature | +2–4 points seed recall at equal cost | alternatives multiply across uncertain columns |
| weight-9 spaced family as main seeding | fewer seed hits | ties BLAST on dev | too insensitive for 30-mers |
| Forward rescoring | HMMER3 | +0.2, n.s. | one alignment dominates for short DNA queries |
| per-query divergence / multi-μ / oracle-μ | empirical Bayes; close the bound gap | ≤ +0.5 even with the true μ | shifts true and null scores alike |
| learned re-ranker; learned significance | ML ranking; Percolator | no better than glocal (+ margin) | only rediscovers query coverage |
| isotonic posterior calibration | conformal protein search | no better overall | fixes one end, breaks the middle |
| decoy (reversed-genome) statistics; decoy-normalised score; decoy competitor | proteomics | conservative instead of optimistic; noisy | decoy score too noisy per query |
| soft diagonal voting | speech lattices + IR | −9 points candidate recall | repeats; too few intact seeds in short queries |
| more candidates under v3 | 5% loci never found | raw top-1 up, primary 0 | extra loci not significant (later rescued by the new null) |
| richer uniqueness margins | refine v3 | within noise | — |
| **uniqueness margin itself** | chance hits have close runners-up | +1.0 in v3, **−0.7 in v6** | superseded by the composition-aware null |
| stiffer / matched gap costs | sharpen significance | no gain | an indel in a 30-mer simply removes ~9 bits of evidence |
| richer or heteroscedastic null predictor | improve R² | no gain | predicted spread hardly varies between queries |
| confidence re-calibration | stated confidences may be wrong | +0.3–0.7, n.s. | mis-calibration costs little to begin with |
| k = 5 seeds, very relaxed thresholds | even more candidates | same as k = 6 at 4–5× the time | already at the ceiling |
| variation-graph aligner | pangenomics | 0.50 | runs of bubbles match anything |
| hybrid glocal/local as the main method | partial homology | −0.4 / −0.6 on standard queries | pays for robustness the benchmark does not test |
| beating BLAST on speed | — | 2–4× slower | Python control flow; full-window DP instead of X-drop |

Listed but never tried (say so): confidence-selected sparse index, optimised seed-shape family, error-budget seeds,
exact ungapped filter, importance-sampled λ, FM-index/strobemer/learned seeds, real descendant sequences.

---

## 10. Related work, citations and novelty

**Papers actually opened (the only ones that may be cited as read; full list with URLs in `RESEARCH.md` §1):**
Gabory et al. 2024 (space-efficient indexes for uncertain strings); Barton et al. 2017 (indexing weighted
sequences); Eddy 2011 (accelerated profile HMM searches); Roddy, Rich, Wheeler 2024 (nail); Groot Koerkamp 2024
(A*PA2); Park, Sheetlin, Spouge 2009 (importance sampling for the Gumbel parameter); Hoang, Zheng, Kingsford 2022
(DeepMinimizer); Boger et al. 2024 (conformal protein search); Maier & Sahlin 2022 (seed entropy).

**Seen only as search-result summaries (do NOT cite as read; open them first if they are to be cited):** BWBBLE,
PoSSuMsearch/ESAsearch, MOODS, BWA-MEME, strobealign, Qtip, speech keyword-search papers. Standard references the
report will need but that were not opened in this project either: BLAST (Altschul et al.), Karlin–Altschul
statistics, PatternHunter, Kimura 1980, GraphAligner, composition-based statistics for BLAST, Percolator, Gotoh.
**To do before submitting: open and verify each of these.**

**Novelty (copy the tone of `NOVELTY.md`; do not strengthen):**
- Not novel: marginal PSSM scoring (it is profile scoring with the profile on the database side); word enumeration;
  edge-corrected Gumbel fit; glocal alignment as a technique; substitution models.
- Not found in a short search (plausibly new combinations, not claimed as new algorithms): confidence-adaptive
  wildcard seed shapes chosen per genome window; the composition-aware per-query null built from the PSSM's
  per-base score moments (composition-based statistics are standard for protein BLAST).
- Defensible contributions: (1) a clear probabilistic definition of the optimal alignment and the argument that for
  mapping it should be query-global; (2) a careful decomposition of where accuracy is gained and lost (oracle,
  ceiling, bound, ablations on two simulators and held-out data); (3) informative negative results with
  explanations (expected score, variation graph, Forward, margin reversal).

---

## 11. Figures and tables

Existing figures (`figures/`; made by `scripts/make_figures.py` and `make_figures2.py`):

| file | shows | data | use in report? |
|---|---|---|---|
| fig1_seeding_tradeoff | seed recall vs chance hits for seed designs | dev (E3, E3c) | yes (seeding section) |
| fig2_heldout_accuracy | raw top-1 by length and divergence | `heldout2`, v2 | superseded by a held-out-3 version |
| fig3_heldout_by_confidence | accuracy by confidence quartile of the origin | `heldout2`, v2 | yes, or redo for v7 |
| fig4_calibration | E-value calibration on three nulls | dev (E5) | yes (motivates the null adjustment) |
| fig5_timing | time per query vs length | dev (E8, v1) | outdated; redo with N13 numbers |
| fig6_ablation | v2 ablation | `heldout2` | superseded |
| fig7_methods_fixed_fpr | all versions at 1% FPR | **dev** | redo with held-out-3 numbers |
| fig8_ablation_v7 | v7 ablation, both simulators | **dev** | keep; add held-out ablation |
| fig9_bound | v7 vs upper bound per cell | validation set | yes |

**Figures still to make (none exist for held-out set 3):**
1. Version progression on held-out data (bar chart with CIs: BLAST, control, v1…v7), from `results/final3/summary.json`.
2. Per-cell heat map or grouped bars (length × divergence) for v7 vs BLAST on held-out data.
3. Held-out ablation of v7 (optionally next to the dev ablation).
4. Accuracy by confidence quartile of the origin for v7 on held-out data (needs the per-query arrays in
   `results/final3/*.npz` plus the origins; requires re-reading `heldout3/test.npz` truth fields — allowed now for
   analysis, but no tuning).
5. Pipeline schematic of the five steps (hand-drawn or diagram).
6. Updated timing figure.

Suggested tables: final held-out table (§6); ablation (§6/§7); bound vs v7 (§8.2); negative results (§9, shortened);
chimeric-query table (§5.5 item 24).

---

## 12. Proposed report outline

1. **Introduction.** Ancestral genome reconstruction gives probabilities, not bases; standard tools discard them.
   Question: what is the optimal alignment of an exact query to such a genome, and can a BLAST-style heuristic find
   it? Summary of findings (the three in §1).
2. **Problem formulation and model.** Column distributions; marginal likelihood score; why not expected score
   (with the E2 numbers); substitution models; local vs query-global optimal alignment.
3. **Algorithm.** The five steps of §4, with the schematic. Complexity and memory.
4. **Evaluation design.** Simulators; correctness criterion; fixed-FPR metric and why it replaced raw top-1; dev /
   validation / held-out protocol; baselines (BLAST settings and why word 7; own control; GraphAligner); oracle,
   ceiling and bound.
5. **Results.** Held-out table and per-cell results; ablation; by-confidence analysis; realistic simulator (dev
   only, say so); ceiling and bound; FPR achieved; speed.
6. **What did not work.** Selected negative results from §9 with explanations; the margin reversal as a lesson on
   interacting components.
7. **Limitations.** §13 below.
8. **Related work and novelty.** §10.
9. **Conclusion and future work.** Per-query null with exact score distributions; bound with indels; real
   descendant sequences; X-drop gapped stage; hybrid statistic for partial homology.
Appendix: full version history table and reproduction commands.

Narrative thread that ties it together: *each step was chosen by measuring where the previous system lost* — data
inspection → seeding; failure analysis → ranking; learned re-ranker → glocal; fixed-FPR metric → statistics;
ceiling check → "stop improving search"; bound → "gap is in short queries"; calibration failure → composition-aware
null; new null → search gap reopens → short-query candidates; ablation → remove the margin.

---

## 13. Limitations to state plainly (revised 2026-12-04 after audit A1)

1. Most queries are simulated, and the simulators share the scorer's assumptions. The one real test (R1–R3) covers a
   single 1.1 Mb region, uses BLAST-anchored truth (42% of windows anchor), and has non-independent queries (4 per anchor
   or junction), so its p-values are optimistic.
2. False-positive rate: nominal 1%; realised on fresh held-out nulls 1.18–1.35% (shuffled) and 3.15–3.40% (reversed
   genomic). Soft-clipping raised the reversed-null FPR from ~2% to ~3.4%. On real human non-homologous DNA it is unknown:
   thresholds come from shuffled ancestral segments.
3. Held-out data: four sets were used, one per design. heldout4 is fresh queries, but 20 of its 24 chunks lie in the
   region used to develop v1–v7. The primary metric changed mid-project.
4. Partial homology: soft-clipping fixes the simulated case (`chim` 0.965), but on real insertion junctions (R2) v9 only
   ties pure local alignment (0.404 vs 0.407), and absolute rates are low.
5. The largest gains (whole-query ranking, per-query null) are not specific to probabilistic genomes.
6. Speed: v9 is faster than v7 only for queries ≥ 70 bp and slower with the burst model; it is slower than BLAST at
   default settings. The genome is 0.6 Mb; the 1.33–1.39× growth for a 4× larger genome (X17) is one measurement.
7. The Markov burst model helped only on the simulator built with correlated errors (`sim3`); on real human DNA it
   estimated α ≈ 0 and was inactive.
8. No valid upper bound exists: v9 exceeds both U1 (indel-free) and the X12/X16 indel reference (A1). They use a
   single threshold from few nulls (300 / 500), a different statistic and different query sets.
9. E-values and posteriors (X13) are calibrated on shuffled nulls only; 2.9× optimistic on reversed nulls at E ≤ 0.01.
10. Thresholds, the null model and the substitution-model estimate need queries and nulls from the target setting.
11. Indel uncertainty in the reconstruction itself is not modelled, although R3 shows real indels are about 3× more
    frequent at low-confidence ancestral sites (a correlation; X15a's confidence-dependent gap cost is exploratory only).
12. Post-heldout4 ideas (X10, X15a, X15b) were evaluated on validation data only and chosen after looking; they are
    future work, not results.

---

## 14. Reproduction

```
.env/bin/python -m pytest -q                        # 105 tests, from the repo root
cd scripts
PYTHONPATH=.. ../.env/bin/python final_eval4.py --dry-run-dev 60   # final script on dev (the real run is locked)
PYTHONPATH=.. ../.env/bin/python r1_real_human.py                  # real human chr22 benchmark
PYTHONPATH=.. ../.env/bin/python r3_real_human_indels_and_bursts.py
PYTHONPATH=.. ../.env/bin/python d3_timing_mem.py                  # clean single-thread timing
PYTHONPATH=.. ../.env/bin/python a1_x10_fpr.py                     # saved realised FPR of v9 and X10 (A1)
```
Use v9 on a query: `import team_common as tc; search = tc.v9(tc.families()["orig"]); hits = search(q)`
(q = uint8 array, A,C,G,T = 0..3).

---

## 15. Glossary

- **PSSM:** position-specific scoring matrix; here an L×4 table of log-odds scores, one row per genome position.
- **Marginal score:** log-odds of the query base given the column's base distribution and a substitution model.
- **Local / glocal:** best-scoring segment pair vs best alignment that uses the entire query (free ends on the
  genome side only).
- **Sensitivity at 1% FPR:** fraction of queries whose best hit is correct and scores above the level that only 1%
  of null queries reach.
- **Control:** the same engine using only the most-likely sequence (plain 7-mers, constant scores, local ranking).
- **Oracle / ceiling:** exhaustive dynamic programming with the same statistic; shows what the heuristics lose.
- **Bound:** likelihood-ratio statistic at the true locus with the true divergence, against the genome-wide chance
  maximum.
- **Original / realistic simulator:** uniform substitutions (`simulate.py`) vs Kimura + CpG (`simulate2.py`).
- **dev / validation / held-out:** working set (1,920), fresh-seed check set (4,800), one-shot final set (12,800).

## Post-freeze results available for Discussion · 2026-12-04

Use selective X10 as the specificity example and burst + Forward as the sensitivity tradeoff. Identify these as development-region follow-ups. Distinguish separate calibration from matching realized false-positive rates. For a runtime example, the optional 50-base sim3 fast path reproduced accepted placements on 1,000 queries with median time 19.02 → 15.93 ms on one Mac. Keep this comparison separate from the original D3 benchmark. The trained router supplied little incremental benefit over selective X10. Experiment details and per-query records are indexed in EXPERIMENTS.md.

### Discussion evidence from the completed comparisons

The human junction benchmark has 808 queries from 202 junctions. Use the following table when discussing the speech transfer. The comparison fixes the observed reversed-control count at 46/3,012, so v9 uses a tighter threshold than in the primary R1/R2 results.

| Human chr22 outcome | v9 at matched threshold | Selective X10 | Speech-inspired background |
|---|---:|---:|---:|
| Junction placement credit / 808 | 323.5 | 317.5 | 339.5 |
| Intact placement credit / 2,204 | 2,106 | 2,136 | 2,061 |
| Reversed false hits / 3,012 | 46 | 46 | 46 |
| Shuffled false hits / 3,012 | 5 | 39 | 22 |

The speech-inspired model gained 1.98 percentage points of junction credit and lost 2.04 points on intact queries versus matched v9. On fresh simulated queries with fixed human thresholds, the corresponding differences were +2.5/800 with uniform flanks and −5/800 on intact queries. With a genuine second genomic locus as the flank, both methods recovered the designated core only 4/800 times. Present the human comparison as exploratory: thresholds were matched on the observed reversed controls, and the pilot reused the human benchmark that motivated it. [Human comparison](../results/team/diag/pilot_speech_background.json) · [Simulation](../results/team/diag/pilot_speech_uniform.json) · [Two-locus stress test](../results/team/diag/pilot_speech_confirmation.json)

For reproducibility, cite commit `2f379af`: 106 tests passed in a fresh environment, and the human benchmark regenerated four identical CSVs using committed calibration. For runtime, the clean clone reproduced a 14.8% median latency reduction on the same Mac and the same 1,000 50-base sim3 queries. [Experiment log](EXPERIMENTS.md)

## Pointer · Y1–Y3 extra evaluations (2026-12-10)
Matched-realised-FPR curves (v9, v7, control, BLAST-w7), confidence controls (true / mean / permuted) and top-k recall on dev/validation sets: EXPERIMENTS.md "Y1–Y3", data in `results/team/eval2/`, figures `report/figures/fig_y1_sens_vs_fpr.{pdf,png}` and `fig_y2_conf_controls.{pdf,png}`.

## Pointer · clustered robustness checks Z1–Z2 (2026-12-11)
Use for the heldout4 uncertainty in Results: chunk-clustered 95% CIs (24 clusters), chunks favouring v9, leave-one-chunk-out ranges and simultaneous ablation intervals in `results/team/eval2/z1_cluster_h4.json` (EXPERIMENTS.md Z1). The Wilson CIs and McNemar p-values in §1 treat queries as independent; prefer the Z1 intervals. Do not call the burst-model or adaptive-wildcard gains significant. The 4 chunks outside the development partition are a descriptive sensitivity analysis, not external validation (earlier held-out sets came from that region). Y1 block-size check: EXPERIMENTS.md Z2, `results/team/eval2/blocksize/`.
