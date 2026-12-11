# PROGRESS

## Phase 0 — setup (2026-11-14)
- Read the handout; data already in `data/` (L = 604,466; mean conf 0.927; 12% of positions < 0.8).
- Env: conda `.env` (pip numba does not build on this Intel Mac), BLAST 2.17 in `.blastenv`.
- PLAN.md and RULES.md written.

## Phase 1–2 — model, simulator, evaluator, frozen query sets (2026-11-14)
- `probalign/genome.py`, `model.py` (3 scoring schemes as L×4 PSSMs), `simulate.py`, `evaluate.py`; 14 tests pass.
- Tested property: the `marginal` PSSM satisfies Σ_y q(y)·2^s = 1 in every column (so ungapped λ = ln 2 per bit).
- Design change vs. first draft of the plan: the `ml` baseline scheme uses the *best constant* match/mismatch
  log-odds (genome-mean effective confidence) rather than pretending conf = 1, so it is not a straw man.
- Query sets generated once: `devsets/dev.npz` and `heldout/test.npz`, 12,800 queries each
  (4 lengths × 4 μ × 2 indel rates × 400). **`simulate.py`, `evaluate.py` and `heldout/` are now frozen.**

## Phase 3–6 — oracle, seed index, pipeline, statistics, BLAST baseline (2026-11-14)
- `sw.py` exhaustive Gotoh aligner (oracle, ~0.09 s/query wall for 100-mers), `index.py` probabilistic seed
  index (word enumeration + per-window shape choice from a family), `search.py` pipeline, `stats.py`
  (Gumbel fit with edge correction, E-values, posterior), `blast.py`. 51 tests pass.
- Findings so far (details and numbers in EXPERIMENTS.md):
  - E1/E1b: predicted λ = ln 2 not reached (0.55 pooled; 0.64 with edge correction β≈17; 0.68 at m=1000).
  - B1: best BLAST baseline on dev is `blastn -word_size 7`, top-1 0.915.
  - E3/E3c: word enumeration helps only modestly; per-window shape choice over spaced shapes is the best
    seeding (same seed recall as ML contiguous at ~4× fewer random hits), but a single classical spaced
    seed already gives most of that gain.

## Intermediate status (2026-11-14)
- RUNNING/possibly finished in background: `scripts/e2_scoring.py` → `results/e2.log`, `results/e2/`
  (scoring ablation with exhaustive search). Not yet read or logged.
- Written but NOT yet run: `scripts/e4_pipeline.py` (full pipeline vs. baselines), `scripts/e5_calibration.py`.
- Not started: posterior calibration, E6 robustness, E7 failure analysis, E8 timing, figures,
  `scripts/final_eval.py` and the single held-out run (held-out set untouched).

## Phase 7 — dev experiments E2–E8 (2026-11-15)
(Supersedes "Intermediate status" above. Numbers from `results/`, details in EXPERIMENTS.md.)
- E2 scoring (exhaustive search, 1920 dev queries): marginal 0.941 vs ml 0.932 vs expected 0.897 top-1
  (μ_s=0.1); marginal vs ml paired p = 0.0004; the gain is confined to the lowest-confidence quartile
  (0.896 vs 0.861; BLAST 0.822). "Expected score" is worse than ignoring confidences.
- E4 pipeline: adapt-k7/marginal 0.933 (oracle 0.941, BLAST-w7 0.914, our ML control 0.919);
  fam-w9/marginal 0.915 = BLAST-w7 (p = 0.33) with 14× fewer seed hits than k=7.
- E7: 95 of 129 misses are 30-mers; 63 are beyond the oracle too; 13 seeding losses, 18 extension losses.
- E5: E-values calibrated on uniform random queries, 2× optimistic on shuffled genomic, 4–10× on reversed
  genomic sequence. Posterior usable above 0.5, over-confident below.
- E6: advantage over ML control persists under mis-calibrated confidences and transition-biased errors;
  disappears (p = 0.26) when the genome is more reliable than stated.
- E8: 2–55 ms/query vs BLAST 1.5–7 ms; slower than BLAST for queries ≥ 50 bp (gapped stage). First timing run
  was contaminated and discarded.
- Figures: `figures/fig1_seeding_tradeoff.png`, `fig4_calibration.png`, `fig5_timing.png`.

## Phase 8 — first held-out evaluation, design v1 (2026-11-15)
- `heldout/` used once (`FINAL_EVAL.lock`): pBLAST-sensitive 0.918 [0.913, 0.922] vs BLAST `-word_size 7`
  0.883, control 0.891, exhaustive oracle 0.931. Lowest-confidence quartile: 0.848 vs 0.776 (BLAST).
- The held-out region is less confident than the dev region (0.903 vs 0.933), so all numbers are 2–3 points
  below dev while the gap to BLAST is larger (+3.4 vs +1.9).

## Phase 9 — research and idea phase (2026-11-15; requested after phases 1–8 were under way)
- `RESEARCH.md`: 9 sources opened (others were behind login walls and are not cited), cross-field transfers,
  12 ideas with novelty checks and ranking.
- Prototypes on dev only (EXPERIMENTS.md P0–P6): Forward rescoring (no gain), per-query divergence (+0.5,
  redundant later), learned reranker (+0.8, learned only query coverage), **glocal re-ranking (+1.2, adopted)**,
  decoy null (over-corrects; optional), soft diagonal voting (failed on repeats and short queries).
- Design v2 = adaptive wildcard 7-mer seeds + marginal scores + glocal re-ranking; dev ablation: each part
  0.7–1.2 points (all p < 0.001); glocal loses when half the query is non-homologous.
- Because `heldout/` was already spent, a second set `heldout2/` was generated before the prototypes and used
  once for v2: **v2 0.933 [0.928, 0.937]**, v1 0.917, v2 − marginal 0.914, v2 − wildcard 0.915, control 0.887,
  BLAST 0.879, local oracle 0.930. Lowest-confidence quartile: 0.888 vs 0.778 (BLAST).
- Figures: `fig1_seeding_tradeoff`, `fig2_heldout_accuracy`, `fig3_heldout_by_confidence`, `fig4_calibration`,
  `fig5_timing`, `fig6_ablation` (fig2/3/6 from `heldout2`).

## What did not work / open problems (for the report's discussion)
- λ = ln 2 prediction not reached at practical lengths; E-values 2–10× optimistic on genomic-composition nulls.
- Word enumeration (the original seeding idea) gave little; a classical spaced seed gives most of the seeding gain.
- "Expected score" scoring is worse than ignoring confidences.
- Forward scoring, learned reranking/calibration, decoy statistics and soft voting did not earn a place.
- Slower than BLAST for queries ≥ 50 bp (Python-driven O(m²) gapped stage).
- Posterior not matched to glocal ranking; glocal assumes whole-query homology; simulation shares the model's
  assumptions; contiguous dev/held-out split differs in difficulty; second held-out set shares the region of the first.
- Not done: the written report.


## Phase 10 — improvement loop (2026-11-15) — summary for the report
Primary score changed to **top-1 sensitivity at 1% false-positive rate** (threshold calibrated on null queries);
changes kept only if they also held on a fresh dev-validation set. Leaderboard and every idea: top of / end of
EXPERIMENTS.md. Final evaluation not run; `heldout3/` is frozen and unread.

**Final method (v3).** (1) index contiguous 7-mers, each genome window may wildcard its least-confident interior
column; (2) ungapped X-drop then windowed affine alignment on the marginal PSSM (genome uncertainty marginalised
per column, μ_s = 0.1); (3) re-rank the 10 best local hits by a query-global alignment score; (4) add a uniqueness
margin to the best hit (0.5 × gap to the runner-up, capped at 15 bits); (5) report it if the result exceeds a
length-dependent threshold calibrated on null queries.

**Scores (dev / devval, sensitivity at 1% FPR):** v3 0.920 / 0.923; v2 0.910 / 0.915; v1 0.892 / 0.896;
control 0.871 / 0.876; BLAST word 7 0.862 / 0.869. Exhaustive glocal oracle with margin: 0.922 (dev).

**What contributed most (devval ablation):** glocal ranking 2.6 points; marginal scores 1.0; uniqueness margin
0.85; adaptive wildcard seeds 0.3 (not significant under FPR control, although worth 1.8 points of raw top-1 on
held-out data). All components together: +4.7 over the control, +5.4 over BLAST.

**What did not work in the loop:** more candidates (found more loci, none significant); multi-divergence scoring;
decoy-normalised scores; richer margins; length-adaptive seed size (raw top-1 +1.0–1.7 but no gain at fixed FPR);
Percolator-style learned significance; decoy as an extra competitor.

**Remaining gaps:**
- v3 is at its search ceiling: exhaustive search gains nothing at 1% FPR (0.922 vs 0.920, p = 0.70). What is left
  is information-limited: 30-bp queries (0.39 at μ = 0.2, 0.75 at μ = 0.1) and 50-bp queries at μ = 0.2 (0.81).
- The null model for calibration is shuffled genomic sequence: no repeats, no low-complexity structure; the
  achieved FPR on real non-homologous sequence is unknown and probably higher (E5).
- The margin penalises true multi-copy loci (by design); glocal ranking assumes whole-query homology (P6).
- Speed: still slower than BLAST for queries ≥ 50 bp; nothing in the loop addressed it.
- The simulation shares the model's assumptions; all loop decisions were made on one genome region.


## Phase 11 — "step back" exploration (2026-11-15/16) — summary for the report
Final evaluation still NOT run (`heldout3/` frozen, unread). Details: EXPERIMENTS.md (T, G, U, N entries).

**What was explored**
1. *Evolutionary substitution model* (Kimura + CpG; HKY/GTR implemented) with parameters estimated from confidently
   aligned queries, and a second, more realistic simulator (new files). On realistic queries +1.5–1.8 points over
   Jukes–Cantor scoring; on the old simulator the estimate collapses to ≈ Jukes–Cantor and nothing is lost.
2. *Upper bounds.* A likelihood-ratio test that knows the origin is trivially perfect for one locus; the meaningful
   bound (true-locus likelihood ratio vs. the chance maximum over the genome) is 1.0 except for 30-bp queries
   (0.99 / 0.96 / 0.89 / 0.51 at μ = 0 / 0.05 / 0.1 / 0.2) and 50 bp at μ = 0.2 (0.94).
3. *Graph-aligner baseline.* GraphAligner on a variation graph with bubbles at low-confidence positions: 0.50
   (0.83 on the plain most-likely sequence). Clustered uncertain positions form bubble runs that match anything.
4. *Composition-aware null* (new idea this phase): predict each query's chance-maximum score from its composition and
   subtract it. +0.6 / +1.2 at first; ~3 points in the final system.
5. *Short-query candidate generation* (k=6 seeds, relaxed thresholds for ≤ 70 bp): rejected earlier, accepted once
   the null adjustment made the extra loci significant (+0.5 to +1.5).
6. *Ablation → removal of the uniqueness margin*, which had become harmful (+0.5–0.7 when removed).
7. *Speed*: compiled de-duplication and candidate pruning, 2–4× faster with identical results.

**Final method (v7-fast)**

**Scores (sensitivity at 1% FPR, dev / validation)**
| | old simulator | realistic simulator |
|---|---|---|
| v7 | 0.941 / 0.945 | 0.946 / 0.939 |
| v3 (end of the improvement loop) | 0.920 / 0.923 | 0.903 / 0.902 |
| NCBI blastn word 7 | 0.862 / 0.869 | 0.852 / 0.840 |
| GraphAligner, variation graph / linear | 0.504 / 0.517 and 0.825 / 0.826 | — |
| exhaustive ceiling for v7's statistic | 0.940 (dev) | — |

**What contributes (points lost when removed from v7; old / realistic simulator, validation sets):** glocal ranking
3.4 / 2.9; composition-aware null 2.9 / 2.1; uncertainty model 1.0 / 2.85; evolutionary model – / 1.5; short-query
candidates 0.9 / 1.2; adaptive wildcard seeds 0.4 / 0.4.

**What did not work this phase:** divergence matching (even an oracle that knows μ gains 0.5); stiffer gap costs;
a richer null predictor; confidence re-calibration (map recovered well, gain +0.3–0.7, not significant on
validation); k=5 seeds; the variation-graph aligner.

**Caveats to state in the report**
- Realised FPR on fresh nulls is 1.2–1.8%, not 1%; higher on low-complexity nulls.
- Simulator 2's parameters (κ = 4, CpG × 6) are assumed; the scorer belongs to the same model family.
- v7 is 2–4× slower than BLAST single-threaded.
- Per-cell numbers rest on 120–300 queries; the remaining gap to the bound is in the shortest, most diverged queries.
- Two held-out sets are spent; v3–v7 have never been run on held-out data.

**Added after the summary above (N14–N17):** a heteroscedastic null and matched gap costs gave nothing; a 20,000-query
calibration null leaves v7 unchanged (0.940 / 0.944; realised FPR 1.3%); on indel-free queries v7 sits on the
likelihood-ratio bound in every cell. **Important limitation:** with half of the query non-homologous, v7 reports
only 10% of correct hits at 1% FPR (it still ranks the right locus first 95% of the time). A hybrid of the glocal
and local statistics reports 93% there at a cost of 0.4–0.6 points on fully homologous queries — recommended when
partial homology is possible. Figures for the final method: `fig7_methods_fixed_fpr`, `fig8_ablation_v7`, `fig9_bound`.

## Phase 12 — final evaluation on `heldout3/` (2026-11-15, run once)
12,800 held-out queries (original simulator, last 20% of the genome), thresholds calibrated on dev-region nulls.
Sensitivity at 1% FPR: **v7 0.924 [0.919, 0.928]**, v6 0.917, v5 0.911, v3 0.902, v2 0.895, v1 0.871, control 0.834,
BLAST word 7 0.825 [0.818, 0.831]; v7 vs BLAST 1339/12 paired wins/losses. Raw top-1: v7 0.950, BLAST 0.887.
Realised FPR of v7 on fresh held-out-region nulls: 1.00%. Ablation (points lost): glocal 3.8, null adjustment 2.7,
uncertainty model 2.5, short-query candidates 1.1, adaptive wildcard 0.5.
All methods score lower than on dev (v7 0.941/0.945 there) because the held-out region has lower confidence (mean
0.903 vs 0.933); the ordering and every ablation sign are unchanged. Not covered by held-out data: the realistic
simulator, partly homologous queries, timing. `heldout3/` is spent; the design is frozen. Details: EXPERIMENTS.md F3.

## Phase 13 — extended four-family evaluation & v8 (2026-11-16 to 2026-12-03)
- Added two harder query families (`sim3`: correlated AR(1) column errors, repeat/low-complexity origins, power-law
  indels; `chim`: 35/70-bp homologous core + 30%/50% random flank) and a confidence-matched frozen `heldout4/` set
  (24 × 3 kb chunks across the genome; `heldout4/` still untouched).
- Fixed memory bug in queryset loading via `probalign/qio.py` (peak RSS 10.2 GB → 224 MB).
- **EXT-1 (accepted):** fixed collinear `log(m)` bug in `NullAdjusted` per-bin fits, expanded to 8 clean length bins
  `(20, 30, 50, 70, 100, 140, 200, 240)` with smooth `log(m)` interpolation, preserved top-hit ties, and clamped high-μ
  CpG boosts in `submodel.py`. Gain: +1.16 / +0.97 pts on `chim` ($p \le 1.2\times 10^{-4}$), neutral on all other sets.
- **EXT-2 (accepted → v8):** added single-pass soft-clipped glocal DP (`glocal_clip_window`, flat flank-clipping
  penalty $C = 14$ bits). **v8** clean dev/val sens@1%FPR: `orig` `0.9389 / 0.9427`, `real` `0.9431 / 0.9384`,
  `sim3` `0.9104 / 0.9221`, `chim` **`0.9597 / 0.9714`** (**+8.66 / +8.17 pts over `v7`**, $p = 2\times 10^{-40}$ /
  $6\times 10^{-72}$; beats `v7 local`, `hybrid N17`, and `BLAST-w7` on `chim` with zero significant loss on
  `orig`/`real`/`sim3`, in one DP pass).
- **Discarded:** two-piece concave affine gaps + one-sided clipping (`EXT-3`: +0.31 pts on `dev3` $p=0.031$, +0.15 pts
  on `devval3` $p=0.146$, worse FPR); localized low-complexity null features + mixed shuffled/reversed fit (`EXT-4`:
  reduced `nullrev` FPR from 3.1–3.4% to 2.3–2.4%, but cost −0.19 pts on `sim3 devval3`, $p=0.0039$).
- **v8** registered as `FINAL` in `scripts/final_method.py`, ready for dry-run verification and the one-shot `heldout4/`
  evaluation. Details: `EXPERIMENTS.md` EXT-0 through EXT-FINAL-FREEZE.
- **EXT-5 (accepted):** Bayesian length-scaled soft-clipping $C(m) = 12 + 4\log_2(m/50)$ beat flat `clip=14` with
  zero losses on `chim` (`8/0` $p=0.0078$ dev, `7/0` $p=0.0156$ val → **`0.9647 / 0.9736`**, **+9.16 / +8.39 pts over `v7`**).
- **EXT-6 (accepted):** self-estimated 2-state inhomogeneous Markov ancestral-error-burst DP (`glocal_burst_window`,
  exact $2^m$ trajectory marginalization preserving exact per-site marginals $(c_i, 1-c_i)$). Truth-free estimator
  yields $\hat{\alpha} = 0.008 / 0.010$ on `orig`/`real` (collapses to independent columns) and `0.669` on `sim3`,
  winning **`21/2` ($p=6.6\times 10^{-5}$, +0.40 pts)** over independent columns on `sim3 devval3` → **`0.9146 / 0.9271`**.
- **EXT-8 (accepted):** diagonal-banded Gotoh (`sw_align_banded`, 0/300 diffs on `sim3`, −29% runtime at 200 bp) +
  linear-LUT `_log2add` (~3× faster burst DP). Same-run clean timing (D3, single thread, 30/50/100/200 bp): `6.98 / 8.67 / 5.16 / 11.74 ms` vs `v7` `6.68 / 8.74 / 6.15 / 15.92 ms`
  (faster than `v7` only from 70 bp up; slower with the burst DP on `sim3`; corrected in A1).
- **Discarded:** composition-specific Karlin–Altschul $\lambda_q$ null feature (`EXT-6b`: no CV $R^2$ gain over
  `null_features`); wider `rescore_top` / `short_cut` candidate recovery (`EXT-7`: +0.05 pts at 2–3× slower speed).
- **`v9` frozen as `FINAL`** in `scripts/final_method.py`, ready for dry-run verification and one-shot `heldout4/`.

## Phase 14 — final four-family evaluation on `heldout4/` (2026-12-04, run once)
- 22,400 unseen queries (`orig` 6,400, `real` 6,400, `sim3` 6,400, `chim` 3,200) + 12,000 held-out nulls from 24
  confidence-matched chunks (`heldout4/FINAL_EVAL.lock`, `results/final4/summary.json`, `results/final4.log`).
- **`v9` sens@1%FPR:** `orig` **0.9422**, `real` **0.9362**, `sim3` **0.9176**, `chim` **0.9651**.
- **vs `BLAST-w7`:** +6.56 (`orig`), +9.13 (`real`), +8.99 (`sim3`), +4.94 (`chim`) — paired wins/losses `438/7`, `602/6`,
  `622/12`, `178/11` (all $p \le 6\times 10^{-40}$).
- **vs `v7`:** +0.02 (`orig`, $p=1.0$), −0.06 (`real`, $p=0.52$), +0.26 (`sim3`, $p=0.060$), **+8.17 (`chim`, `269/12`,
  $p=2.2\times 10^{-64}$)**, (the earlier "1.2–1.6× faster" came from wall times that include null runs; withdrawn in A1, see D3).
- **New-component held-out ablations:** Bayesian soft-clipping **+7.41 pts on `chim`** ($p=2.8\times 10^{-60}$, 0.00 loss
  on `orig`); Markov burst-error DP **+0.27 pts on `sim3`** (`27/10`, $p=0.0076$) with lower FPR.
- Held-out FPR of `v9`: shuffled `1.18–1.35%` (nominal 1%), reversed `3.15–3.40%` (similar to `BLAST-w7`'s `3.18%`, but worse
  than `v7`'s `1.92–2.35%` and than `v9` without soft-clipping, `1.88–2.13%`: the clipping costs ~1.3 pts of reversed FPR).
  `heldout4/` is now SPENT. Details: `EXPERIMENTS.md` F4.

## Phase 15 — real human chr22 biology validation, theoretical bounds, calibration, & post-`heldout4` follow-ups (2026-12-04)
- **Real Human chr22 intact benchmark (`R1`, `hg19:42–43.1 Mb`, `n=2,204` held-out queries on `anc >= 300 kb`; truth-free params from `anc < 300 kb`: $\hat{\mu}=0.0843, \hat{\kappa}=3.13, \text{CpG}=2.30, \hat{\alpha}=0.022\to 0$):**
  - **`v9` 0.9691 (`30 bp: 0.8981`)** vs `v7` 0.9673 (`5/1`), `v9 − evo` 0.9596 (**`21/0`**, $p=9.5\times 10^{-7}$), `v9 − uncertainty` 0.9471 (**`58/7`**, $p=4.3\times 10^{-11}$, −7.7 pts at 30 bp), `v9 − glocal` 0.9415 (**`64/3`**, $p=6.8\times 10^{-16}$), `control` 0.9006 (`159/6`), **`BLAST-w7` 0.8956 (`172/7`, $p=2.8\times 10^{-42}$, +7.35 pts overall, +26.1 pts at 30 bp; +28.2 to +33.9 pts at 30 bp where `conf < 0.95`)**.
- **Real Human primate-insertion chimeras (`R2`, 202 human-only insertion junctions, median 427 bp, 83% of inserted bases repeat-masked in hg19; 4 queries per junction, so p-values are optimistic; `n=808` real contiguous human queries):**
  - **`v9` 0.4041 (`50+50`: `0.6931`)** beats `v7` 0.2760 (**`120/20`**, $p=1.4\times 10^{-18}$, **+12.81 pts**), `BLAST-w7` 0.3738 (`59/34`, $p=0.0124$, +3.03 pts), `control` 0.3651 (`48/20`, +3.90 pts), while tying pure local `0.4072` ($p=0.36$).
- **Real Human empirical calibration & 3× indel enrichment (`R3`, 440,737 real aligned columns, 5,132 gaps):**
  - Boreoeutherian posteriors are approximately calibrated (`obs_mm` `8.6% -> 43.9%` vs `pred 9.2% -> 48.5%`, up to 4.6 pts off), real indels are **2.8–3.1× more frequent at `conf < 0.70`** (`26.74/kb` vs `8.66–9.50/kb`; a correlation), and uncertain sites show weak lag-1..5 mismatch autocorrelation (`+0.063..+0.090` after the A1 bug fix).
- **Indel reference detectors & error-stage audit (`X12`, `X14`, `X16`):** `v9` is `0.46–1.06` pts (`orig`) and `1.83–1.99` pts (`sim3`) below a composition-adjusted true-locus detector, and above the unadjusted one on `orig`, which shows these are **not valid upper bounds** (A1). Only `1/600` pruned `L<=50` `sim3` indel hits would clear 1% FPR, so candidate recovery would not help.
- **Calibrated POT E-values & MAPQ (`X13`, `probalign/stats.py`):** POT right-tail exponential calibrates `v9` on `nullval` to `0.73–1.20×` across `E = 0.01..1.0` (`1.17×` at `E<=0.01`) but is `2.91×` optimistic on `nullrev` at `E<=0.01`; logistic MAPQ reaches `ECE = 0.0032`, `Brier = 0.01191` on `devval` (dominated by the 0.9–1.0 bin; middle bins are off). Limitation #9 is partly, not fully, addressed.
- **Post-`heldout4` follow-up discoveries (not merged into frozen `v9`):**
  - Complexity-aware soft-clipping (`X10`, $\beta=10$): cuts `nullrev` FPR by 23–28% (`orig` `3.02% -> 2.32%`, `real` `3.18% -> 2.33%`, `sim3` `3.38% -> 2.42%` (same dev-region nulls; saved in `results/team/diag/a1_x10_fpr.json`, A1)) with zero loss on `orig`/`real`/`sim3` (`p=1`) and only −0.27 pts on `chim`.
  - Confidence-adaptive gap-open (`X15a`, motivated by `R3`): at $\gamma=4$ `12/1` combined ($p=0.0034$; `sim3` `6/0`, real human `4/0`); $\gamma=6$ gives `6/0` on real human. Three $\gamma$ values tried on validation sets without correction: exploratory only.
  - Bayesian Forward glocal marginalization (`X15b`): `35/13` combined ($p=0.0019$), `17/6` ($p=0.035$, +0.87 at 30 bp) on `sim3`; lower `nullval` FPR everywhere but higher `nullrev` FPR on `sim3` and real human.
  - Negative result: confidence-guided strobemers (`X11`, `probalign/strobemer.py`) lose to `fam-w9`/`adapt-k7` at 2× cost because the query lacks reference confidences and bursts collapse strobe-2 diversity.
- **Idle profiling & figures (`X17`, `make_figures_extra.py`):** 1.33–1.39× latency growth for 4× genome length; 8 visually verified vector PDF + PNG figures in `report/figures/`; **105/105 pytest tests passing**. Report drafting starts Dec. 5 as requested.

## Phase 16 — audit of the final method (2026-12-04; EXPERIMENTS.md A1)
- All heldout4, R1–R3 and X/D numbers re-checked against `results/`: they match. 105/105 tests pass. heldout4 was run once.
- Withdrawn or reworded:
  - v9's speed advantage over v7 (not true at 30 bp or with the burst DP).
  - The X12/X16 "upper bound" (v9 exceeds it, so it is not a bound).
  - "Limitation #9 resolved" (X13).
  - X15's combined significance (mixed γ, post-hoc).
  - "Alu/L1" (only repeat-masking was checked: 83%).
  - "Well-calibrated" (R3).
  - FPR framing (clipping costs ~1.3 pts of reversed-null FPR).
- R1 caveats: the burst model is inactive on real data, v9 ≈ v7 there (5/1), thresholds come from ancestral nulls, and the truth is BLAST-anchored.
- heldout4 = fresh queries, but 20/24 of its chunks lie in the region used to develop v1–v7; disclose.
- Bug fixed: R3's autocorrelation skipped the last gap-free run of each anchor. Re-run: uncertain-site lag-1..5 r = +0.063..+0.090.
- X10 FPR re-measured and saved (`results/team/diag/a1_x10_fpr.json`): reversed-null FPR cut is 23–28% (3.02–3.38% -> 2.32–2.42%), not ~30%.
- U1 is not a valid bound for v9 either (v9 exceeds it at 30 bp, mu >= 0.05); figures relabelled, the X12 panel removed (A1 items 11).

## Post-freeze follow-up · 2026-12-04

Selective X10 reduced reversed-control false hits from 165 to 126 on 6,000 fresh controls with identical intact and partial placement credit. A trained router added little over that rule. Joint burst + Forward scoring recovered seven net difficult placements but added seven net reversed-control false hits. The clearest engineering gain was a 16.2% reduction in median search latency on 50-base sim3 queries, with identical reported placements on all 1,000 benchmark queries. Frozen v9 remains the primary method. See the post-freeze experiment entries for settings, denominators and artifact locations.

## Follow-up decisions and verification · 2026-12-04

- **Retain frozen v9 as the primary method.** Selective clipping reduced false hits on reversed human controls from 100 to 46 out of 3,012. It preserved intact credit but lost nine net junction credits. Seven of the twelve losses fell below the reporting threshold. Five still produced a passing hit, and three other queries gained credit.
- **Joint burst + Forward scoring did not sustain its initial sensitivity gain.** At 29 reversed-control false hits per 3,000 for each method, joint scoring gained 16 difficult placements on the first draw and lost six on confirmation. [Confirmation](../results/team/postfreeze_sim3/confirmation/sensitivity.json)
- **The speech-inspired background favored junctions.** At 46 reversed-control false hits, it gained 16 junction credits and lost 45 intact credits versus matched v9. The gain on simulated uniform-flank queries was 2.5 credits out of 800. [Human comparison](../results/team/diag/pilot_speech_background.json) · [Simulated comparison](../results/team/diag/pilot_speech_uniform.json)
- **The optional fast path and original human results reproduced in a clean clone.** All 106 tests passed, all four human CSVs matched byte for byte, and the 50-base sim3 optimization reduced median latency by 14.8% with identical accepted hits on 1,000 queries. [Experiment log](EXPERIMENTS.md)

## Matched-FPR curves, confidence controls and top-k recall · 2026-12-10 (EXPERIMENTS.md Y1–Y3)

On the validation sets, with thresholds calibrated on `nullc` and FPR measured on the independent `nullval`/`nullrev`, v9 beats BLAST-w7 at an equal realised 1% FPR on every family and both nulls (+5.3 to +9.8 pts shuffled, +8.6 to +13.7 pts reversed; block-bootstrap CIs exclude 0). A nominal 1% threshold is really 1.4–1.5% (shuffled) and 3.0–3.4% (reversed) for v9, and at equal reversed-null FPR v7 is ahead of v9 on orig (−1.58 pts) and real (−1.40 pts); v9's clear gain over v7 remains on chim. Rebuilding v9 with genome-mean or permuted confidences (everything refit, thresholds recalibrated) lowers sens@1% on all four families (e.g. sim3 0.9267 → 0.8962 mean, 0.882–0.885 permuted; McNemar p ≤ 2e-7), with most of the loss at low-confidence origins. Top-k recall shows that most v9 and BLAST misses are not near-misses: gated top-10 adds under 1 pt for v9. Results: `results/team/eval2/`; figures `report/figures/fig_y1_sens_vs_fpr` and `fig_y2_conf_controls`.

## Clustered robustness checks · 2026-12-11 (EXPERIMENTS.md Z1–Z2)

Read-only re-analysis; no method run or tuned. heldout4 queries were grouped by their 24 reserved 3-kb chunks and CIs recomputed by resampling chunks. v9 beats BLAST-w7 in 24 of 24 chunks in every family (orig +6.56 [+5.57, +7.71], real +9.13 [+7.78, +10.64], sim3 +8.99 [+7.65, +10.29], chim +4.94 [+3.46, +6.72] pts); leaving out any one chunk moves these by at most 0.5 pts. v9 − v7 is a tie on orig/real, +0.26 [−0.02, +0.58] on sim3 (not significant) and +8.17 on chim. With simultaneous intervals over the 27 ablation comparisons, the Markov burst gain (+0.27, [−0.05, +0.58]), the adaptive wildcard and the uncertainty model on orig/chim no longer exclude 0; report them as effect sizes. On the 4 chunks outside the development partition v9 − BLAST is +7.5 to +10.8 pts (descriptive only). The Y1 matched-FPR conclusions are unchanged with 1, 3, 10 or 30 kb blocks (CIs move by at most about 1 pt). Data: `results/team/eval2/z1_cluster_h4.json`, `results/team/eval2/blocksize/`.

## Extra statistics · 2026-12-11 (EXPERIMENTS.md Z4–Z7)

Dev/validation score dumps and saved per-query results only; v9 frozen, no heldout set read. With family-wise control over the 40 matched-FPR comparisons per split, v9's advantage over BLAST-w7, the ML control and Bowtie2 survives on orig/real/sim3 under both nulls and on chim under the shuffled null; chim under the reversed null and every v9-vs-v7 non-chimeric comparison do not survive. The v9 < v7 reversed-null deficit is real when dev and validation are pooled (orig −1.53, real −1.54 pts) but small, limited to 50-bp queries, driven by soft-clipped low-complexity reversed nulls at ≥100 bp, and its interval width comes from the nulls. On heldout4 v9 and v7 are equivalent within ±0.14 (orig) and ±0.19 pts (real) at nominal 1%. Clustering the human benchmarks by anchor (R1) or insertion event (R2) keeps every conclusion; R2 v9 − BLAST is +3.03 [+0.67, +5.32]. Scoring-only constant confidences (seeding unchanged, substitution model fixed, burst off) cost 1.0–2.4 pts at matched shuffled FPR, so the confidence gain is in the scoring itself. Matched-FPR ablations confirm glocal re-ranking, the evolutionary model and the composition null; soft-clipping's chim gain holds under the shuffled null only and costs 1.2–1.7 pts at matched reversed FPR elsewhere; the burst gain is not distinguishable from 0. Data: `results/team/eval2/{z4,z5,z6,z7_ablation_matched.json}`.
