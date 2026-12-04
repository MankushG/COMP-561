# NOVELTY — what is and is not new here (kept deliberately conservative)

"Checked" means a short targeted web search plus the sources listed in RESEARCH.md; it is not a systematic review.
"Not found" means *I did not find it*, not that it does not exist.

| component | status | basis |
|---|---|---|
| Marginal log-odds scoring of a query against a per-position base distribution (database-side PSSM) | **Not novel in principle.** It is profile/PSSM scoring with the profile on the database side; the marginalisation formula is elementary. | profile-HMM literature (HMMER3 paper opened) |
| Finding that "expected score" scoring is worse than ignoring confidences | Empirical observation on this data; not checked for prior reports | E2 |
| Word enumeration index (all k-mers with probability ≥ τ) | **Not novel**: same idea as weighted-string indexes / z-estimation | Gabory et al. 2024; Barton et al. 2017 (opened) |
| Confidence-adaptive seed shapes (each genome window indexed under the shape that avoids its least-confident columns; query probes all shapes) | **Not found** in a short search; plausibly a new combination of multiple spaced seeds with reference-side shape choice. Its measured benefit over one classical spaced seed is small (+2 points seed recall) and it is not significant under FPR control. | E3c, loop ablation |
| Finite-length (edge) correction in the Gumbel fit | **Not novel** (BLAST length adjustment is standard) | general knowledge |
| Query-global ("glocal") re-ranking | **Not novel** as a technique; its use as the definition of the optimal alignment for mapping to a probabilistic genome is an application | general knowledge |
| Uniqueness margin inside the significance statistic | **Not novel** as an intuition (mapping quality); the specific statistic was not searched for | loop L3 |
| Evaluation design: exhaustive oracle to separate search loss from scoring loss; sensitivity at fixed FPR with null calibration; ceiling check | Standard methodology, applied carefully | — |

Added in the "step back" phase:

| component | status | basis |
|---|---|---|
| Evolutionary substitution model marginalised over the uncertain ancestor; parameters estimated from aligned queries | **Not novel**: standard models (Kimura, HKY, GTR, CpG) and a standard estimation idea | textbook models; no claim |
| Composition-aware null: per-query prediction of the chance-maximum score from the PSSM's per-base score moments and query complexity, subtracted before thresholding | Composition-based statistics are standard for protein BLAST (general knowledge, **not opened**). This specific form for a probabilistic genome was **not found**, but the search was short. Largest single statistical gain in the project (~3 points). | N3, N11 |
| Finding: a variation-graph/IUPAC-style hard representation fails because clustered uncertain positions match anything | Empirical observation with one aligner and one parameter set; BWBBLE-type tools were seen only in search summaries (**not opened**) | G1 |
| Genome-wide likelihood-ratio bound | Methodology | U1 |
| Uniqueness margin | Accepted, later **removed** (harmful once the null adjustment existed) | N10 |
| Single-pass soft-clipped glocal DP (`clip = 14` bits) + length-interpolated composition-aware null (`v8`) | **Not novel** as a DP primitive (end-clipping penalties are standard in mappers like BWA-MEM); used here as a unified probabilistic objective bridging whole-query and single-flank partial homology on a probabilistic genome without the two-pass hybrid tax | EXT-1, EXT-2 |
| Bayesian multiplicity-scaled soft-clipping $C(m) = C_0 + \gamma \log_2(m/50)$ (`v9`) | Principled breakpoint-multiplicity scaling of end-clipping penalty; empirically beats flat `clip=14` (`8/0` and `7/0` on `chim`) with zero `orig` loss | EXT-5 |
| Self-estimated 2-state inhomogeneous Markov ancestral-error-burst DP (`glocal_burst_window`, `v9`) | **Not found** in prior literature: couples adjacent genome columns with a Fréchet–Hoeffding Markov chain preserving exact per-site marginals $(c_i, 1-c_i)$, exactly marginalizes all $2^m$ binary error trajectories in $O(Wm)$ DP, reduces identically to independent marginal PSSM at $\alpha=0$, and self-estimates $\hat{\alpha}$ via closed-form method of moments (`0.008/0.010` on independent vs `0.669` on AR(1)-correlated queries; `21/2` $p=6.6\times 10^{-5}$ on `sim3` validation; **`27/10` $p=0.0076$** on unseen `heldout4/sim3`) | EXT-6, F4, D1 |
| Real-biology empirical finding: boreoeutherian ancestral posteriors are approximately calibrated on real human chr22 (up to 4.6 pts off), and real human-vs-ancestor indels are **2.8–3.1× more frequent** at low-confidence (`<0.70`) ancestral sites (`26.74/kb` vs `8.66–9.50/kb`) | Empirical observation (a correlation) on one 1.1 Mb region of the provided reconstruction + `hg19` chr22; gap placement by the aligner may contribute. Not checked against prior reports | R1, R2, R3 |
| Complexity-aware soft-clipping $C(m, q)$ (`X10`, post-`heldout4`) | Simple, targeted extension: applying local dinucleotide entropy exclusively to the soft-clipping penalty cuts reversed-genomic FPR by 23–28% (`3.02–3.38% -> 2.32–2.42%` on dev-region nulls) with no significant intact loss (−0.27 pts on `devvalchim`); post-heldout4, validation data only | X10 |
| Confidence-adaptive gap-open penalty $g_o(i) = \max(2, g_o - \gamma(1-c_i))$ (`X15a`, post-`heldout4`) | Directly motivated by `R3`'s 3× empirical indel enrichment at uncertain ancestral sites; profile-HMM position-specific gap costs are known in general (Durbin et al.); the confidence-driven form was **not found** in a short search. Exploratory only: `12/1` combined at γ=4, with γ chosen among three values on validation data | R3, X15 |
| Soft-clipped Bayesian Forward glocal marginalization (`X15b`, post-`heldout4`) | Forward partition-function scoring is standard (HMMER3); combining it with length-scaled soft-clipping and composition-aware null adjustment gave a small gain (`35/13` combined $p=0.0019$; lower shuffled-null FPR, higher reversed-null FPR) where unadjusted local Forward (`P1`) gave none. Post-heldout4, not in `v9` | P1, X15 |
| Negative result: confidence-guided strobemers (`confstrobes`, `X11`) | Strobemers are standard (Sahlin 2021); reference-side confidence selection beats `randstrobe` on i.i.d. errors but loses on burst errors and loses to `fam-w9`/`adapt-k7` at 2× cost because the query cannot mirror reference-side confidence choices | X11 |
| Peaks-Over-Threshold right-tail E-values (`POTTailStats`, `X13`) | Standard extreme-value theory (Pickands–Balkema–de Haan), applied here to correct the bias of a full-sample Gumbel fit on composition-adjusted soft-clipped glocal scores (`0.73–1.20×` on `nullval`, but `2.91×` optimistic on `nullrev` at E ≤ 0.01; logistic MAPQ `ECE = 0.0032`, dominated by confident queries) | X13 |

Nothing in this project should be described as a new algorithm without that qualification. The defensible claims are:
(1) a clear probabilistic definition of the optimal alignment, (2) a careful decomposition of where accuracy is gained
and lost (checked on four simulated families and, with the caveats in EXPERIMENTS.md A1, on one region of real human chr22), and (3) several negative results with explanations.
