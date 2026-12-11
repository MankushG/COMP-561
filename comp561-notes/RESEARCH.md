# RESEARCH — survey, cross-field transfer, and candidate ideas (2026-11-15)

Time-boxed to ~30 minutes of searching/reading. Inserted after the first full pipeline existed
(phases 1–7 done, first held-out evaluation already launched — see "Held-out status" at the end).

## 1. Sources actually opened

Only pages that were fetched and readable are listed. "Depth" says how much was read.

| # | Paper | Depth | How it applies here |
|---|---|---|---|
| S1 | *Space-Efficient Indexes for Uncertain Strings*. E. Gabory, C. Liu, G. Loukides, S. P. Pissis, W. Zuba. 2024 (ICDE). https://arxiv.org/abs/2403.14256 | abstract + HTML body (partly via summary) | Same data model as ours (a distribution per position). Indexes **exact** occurrences with probability ≥ 1/z using minimizers over a "z-estimation". No mismatches/indels, no scoring: it is our "word enumeration with absolute threshold τ = 1/z" taken to full pattern length. Confirms that thresholded enumeration is the established approach — and that approximate matching on top of it is open. |
| S2 | *Indexing Weighted Sequences: Neat and Efficient*. C. Barton, T. Kociumaka, C. Liu, S. P. Pissis, J. Radoszewski. 2017. https://arxiv.org/abs/1704.07625 | abstract | z-estimation: ⌊z⌋ ordinary strings that together contain every factor of probability ≥ 1/z. Our DFS enumeration is the k-mer special case. |
| S3 | *Accelerated Profile HMM Searches*. S. R. Eddy. 2011 (PLoS Comput Biol). https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1002195 | main text (truncated) | MSV = optimal ungapped multi-segment score used as a filter; Viterbi scores Gumbel, Forward-score tail exponential "of the same slope"; sensitivity gain attributed partly to "Forward scores summed over the alignment ensemble". Our genome PSSM *is* a profile, so Forward scoring transfers directly (idea I1). |
| S4 | *nail: software for high-speed, high-sensitivity protein sequence annotation*. J. W. Roddy, D. H. Rich, T. J. Wheeler. 2024 (bioRxiv). https://www.biorxiv.org/content/10.1101/2024.01.27.577580v1.full | abstract verbatim, body partly via summary | Forward/Backward restricted to a sparse cloud of cells around a seed alignment recovers "more than half of MMseqs2's lost sensitivity" at ~26× HMMER3 speed. Justifies computing Forward only in our candidate windows. |
| S5 | *A\*PA2: Up to 19× Faster Exact Global Alignment*. R. Groot Koerkamp. 2024 (WABI). https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.WABI.2024.17 | abstract | A\* with seed heuristics is an exact **global, edit-distance** aligner. Not directly usable for local alignment with position-specific real-valued scores; the transferable part is "use an admissible bound to prune" (idea I7). |
| S6 | *Estimating the Gumbel scale parameter for local alignment of random sequences by importance sampling with stopping times*. Y. Park, S. Sheetlin, J. L. Spouge. 2009 (Ann. Stat.). https://arxiv.org/abs/0909.0645 | abstract | Importance sampling estimates gapped λ far faster than crude simulation. Relevant to our slow (~1.5 min) null fits and to the λ ≠ ln 2 finite-length issue (idea I11). |
| S7 | *DeepMinimizer: A Differentiable Framework for Optimizing Sequence-Specific Minimizer Schemes*. M. Hoang, H. Zheng, C. Kingsford. 2022 (RECOMB). https://par.nsf.gov/biblio/10328097 | abstract | Seed sampling can be optimised for one specific reference. Transfer: choose which genome windows/shapes to index using the reference's own confidence profile (ideas I6, I9). |
| S8 | *Functional protein mining with conformal guarantees*. R. S. Boger, S. Chithrananda, A. N. Angelopoulos, P. H. Yoon, M. I. Jordan, J. A. Doudna. 2024 (bioRxiv). https://www.biorxiv.org/content/10.1101/2024.06.27.601042v1.full | first third verbatim, rest via summary | Black-box search scores → calibrated probabilities by isotonic regression, hit sets with FDR/FNR control by conformal risk control on a calibration set; needs exchangeability of calibration and test queries. Direct fix for our mis-calibrated posterior and genomic-null E-values (idea I2). |
| S9 | *Entropy predicts sensitivity of pseudo-random seeds*. B. D. Maier, K. Sahlin. 2022/2023 (bioRxiv). https://www.biorxiv.org/content/10.1101/2022.10.13.512198v2.full | first third verbatim | "a seed's entropy (randomness) is a good predictor for seed sensitivity": de-correlating neighbouring seeds helps. Consistent with our E3c result (per-window choice among spaced shapes ≈ extra randomness) and motivates I10. |

Could not be opened (login/cookie walls or unreadable PDFs) and therefore **not cited as read**: the HMMER3 and nail
PMC copies, A\*PA (Bioinformatics 2024), strobealign (Genome Biology 2022), the Nature Communications version of S8,
and two speech-recognition keyword-search papers (Karakos et al. 2013; Chia, Li, Ng 2007).

## 2. How other fields find a pattern in uncertain data (and what transfers)

| Field | What they do | Transfer |
|---|---|---|
| Speech keyword search over ASR lattices (*known to me only from search-result snippets; papers not opened*) | index every lattice word with its posterior; a detection's score is a posterior; thresholds are normalised per keyword using expected counts | weight each seed hit by the probability mass of the indexed word and accumulate *expected* evidence per diagonal instead of counting binary hits (I5) |
| Information retrieval | TF-IDF/BM25: rare terms carry more evidence | weight seed hits by rarity of the k-mer in the genome (I5) |
| Profile-HMM search (S3, S4) | sum over all alignments (Forward), not the best one | Forward log-odds in candidate windows for ranking and posteriors (I1) |
| Proteomics (target–decoy; general knowledge, not surveyed) | estimate the null from decoy sequences searched identically | reversed-genome decoy PSSM as an empirical, composition-aware null (I3) |
| ML ranking / conformal prediction (S8) | learn P(correct) from features; calibrate on held-out data | learned reranker + isotonic posterior (I4, I2) |
| Statistics: empirical Bayes | estimate a nuisance parameter per case | per-query divergence μ instead of one fixed μ_s (I8) |
| Graph search (S5) | admissible bounds prune exact search | exact filter from per-diagonal upper bounds (I7) |

## 3. Where the current system loses (from E4/E7, dev), to target the ideas

129 misses of 1920 for the best configuration: 13 seeding losses, 18 extension losses, 20 below the E ≤ 10 threshold
even for the oracle, 35 outscored by another locus, 43 unseeded and beyond the oracle. So (a) search heuristics can
gain at most ~1.6 points; (b) anything beyond requires better *scoring/ranking* than Viterbi; (c) E-values are
2–10× optimistic on genomic nulls and the posterior is over-confident below 0.5; (d) speed is worse than BLAST.

## 4. Candidate ideas

Novelty check = a targeted web search plus the sources above; "not found" means *I did not find it in a short search*,
not that it does not exist.

| # | Idea (one line) | Inspiration | Should improve | Novelty check |
|---|---|---|---|---|
| I1 | **Forward rescoring**: sum over all local alignments in each candidate window; rank and compute posteriors with it | HMMER3 (S3), nail (S4) | ranking of ambiguous hits, posterior | Forward scoring itself is standard (S3). Applying it to a database-side probabilistic genome: not found, but it is a direct transfer — **incremental, not novel** |
| I2 | **Calibrated posterior + FDR-controlled hit sets**: isotonic regression / conformal risk control on dev | S8 | posterior calibration, honest FDR on genomic queries | Method exists (S8); application to this problem not found — application-level novelty only |
| I3 | **Decoy null**: search each query against the reversed (not complemented) PSSM; use decoy scores as the null | proteomics target–decoy | E-value calibration on real-composition queries | Reversed-sequence nulls are a standard benchmarking device; per-query use here is a transfer — **not novel** |
| I4 | **Learned reranker**: logistic model on hit features (Viterbi, Forward, score gap, length, mean confidence, identity) | ML ranking; Qtip (search snippet only) | top-1 among ambiguous loci, posterior | Learned mapping quality exists (Qtip, snippet); with confidence-profile features on a probabilistic genome: not found |
| I5 | **Soft diagonal voting**: short seeds (k≈5–6), each hit adds log-odds weight (word probability × rarity) to its diagonal band; extend only top bands | speech-lattice expected counts + IR term weighting | sensitivity for short divergent queries; fewer extensions | Diagonal/seed voting is old (FASTA, chaining). Probability-and-rarity-weighted votes on an uncertain reference: not found — **plausibly new combination** |
| I6 | **Confidence-selected sparse index**: index only windows whose ML-word mass is a local maximum (reference-side sampling); query probes every position | sequence-specific minimizers (S7) | index size and chance hits at small recall loss | Reference-only sampling is known; selecting by *confidence* instead of hash order: not found |
| I7 | **Exact ungapped filter** (MSV-like scan of all diagonals, then gapped only where the bound passes) | HMMER3 MSV (S3), A\* bounds (S5) | oracle-level sensitivity without seeds | It *is* the MSV filter — **not novel**; O(mL) so slow on big genomes |
| I8 | **Per-query divergence**: rescore candidates under several μ_s and pick/marginalise μ per query | empirical Bayes; BLAST matrix series | accuracy across the μ grid, fewer chance hits at low μ | Multiple scoring matrices are classical; marginalising μ jointly with base uncertainty: not found — modest novelty |
| I9 | **Reference-optimised seed family**: hill-climb the shape family to maximise analytic expected seed-hit probability under the genome's confidence profile | S7 | seed recall at equal cost | Seed optimisation is classical (PatternHunter); optimising for a confidence profile: not found. Overfitting risk |
| I10 | **Error-budget seeds**: index every window under *all* one-wildcard shapes (not only the best), so one error is tolerated wherever it comes from (genome uncertainty or query divergence) | S9 (seed randomness), 1-mismatch seeds (BLAT; general knowledge) | recall for short divergent queries | "k-mer with one mismatch" seeds are classical — **not novel**; tested as a comparator to adaptive shapes |
| I11 | **Importance-sampled λ/K** | S6 | faster statistics fits | Done (S6) for standard scoring; PSSM case is a transfer. Low expected gain here (fits take 1–2 min) |
| I12 | **Decoy-informed posterior**: replace the K·m′·n null mass in the posterior with the query's own decoy mass | I3 + S8 | posterior calibration at low values | Combination not found; depends on I3 working |

## 5. Ranking (novelty N, feasibility F, expected gain G; 1–5 each)

| rank | idea | N | F | G | note |
|---|---|---|---|---|---|
| 1 | I4 learned reranker (+ I1 Forward as a feature) | 3 | 4 | 4 | attacks the largest recoverable class (35 "outscored" + 20 "below threshold") |
| 2 | I8 per-query divergence | 3 | 5 | 3 | E2 showed top-1 and chance hits pull μ_s in opposite directions |
| 3 | I3 + I12 decoy null | 2 | 5 | 4 | fixes the clearest documented defect (E5) |
| 4 | I2 isotonic / conformal calibration | 2 | 5 | 3 | fixes posterior over-confidence |
| 5 | I5 soft diagonal voting | 4 | 3 | 3 | most original; uncertain gain; could cut gapped work |
| 6 | I10 error-budget seeds vs I6 sparse index | 2 | 5 | 2 | cheap seed-recall experiments |
| 7 | I9 optimised family | 3 | 3 | 2 | E3c suggests saturation (F=2 ≈ F=16) |
| 8 | I7 exact filter | 1 | 4 | 2 | pipeline already within 0.8 points of oracle |
| 9 | I11 importance sampling | 2 | 2 | 1 | no bottleneck |

**Prototype order** (dev only): P1 = I1 (Forward) → P2 = I8 (per-query μ) → P3 = I4 (reranker using P1/P2 features)
with I2 calibration → P4 = I3/I12 (decoy null) → P5 = I5 (soft voting) and I10/I6 as cheap seed experiments.
Then combine winners and ablate one part at a time.

## 6. Held-out status (important)

The single evaluation on `heldout/test.npz` for the first design was already running when this phase was requested;
that set is therefore spent. It is left to finish, but **no held-out output is read or analysed until the new design
is frozen**. A second set, `heldout2/test.npz` (same held-out region and grid, new seed), is generated *before* any
prototype and will be used once for the final comparison of the old design, the new design, and baselines.
Caveat to report: the top-line held-out accuracies of BLAST and the first design (first five log lines) were seen
before this phase; they were not used for any decision below.

## 7. Second research round (2026-11-15, "step back" phase)

**Leads from web searches — search-result summaries only; these papers were NOT opened and must not be cited as read.**
| lead | what the summary says | relevance | status |
|---|---|---|---|
| BWBBLE (Huang, Popic, Batzoglou; "multi-genome" FM-index over the IUPAC alphabet) | reads match any reference character whose IUPAC code contains the base; search branches at variant sites, slower than a plain FM-index | the hard-threshold analogue of our problem: bases become "allowed / not allowed" instead of weighted. Our wildcard seeds are the k-mer-index version of the same idea | covered by the graph baseline (G1) |
| PoSSuMsearch / ESAsearch (Beckstette et al.), MOODS | PSSM matching on enhanced suffix arrays with lookahead scoring; computing score thresholds for a p-value from the exact score distribution | roles are reversed here (the database is the PSSM, the query the pattern), so the index does not transfer; the exact score-distribution idea could give a per-query null | untried (idea N3) |
| BWA-MEME (learned index for exact seeding) | constant-time exact-match lookup; identical output to BWA-MEM | speed only; our index is 4–12 MB and lookup is not the bottleneck | not pursued |
| AGNES (GNN seed chaining for nanopore, 2025 preprint) | synthetic data only, low recall | not applicable to 30–200 bp queries | not pursued |
| ASR uncertainty literature | posterior per site is the standard output; nothing found on searching *against* a reconstructed ancestor | supports "not found" for prior work on this exact task | — |

**New ideas of this round**
| # | idea | inspiration | novelty check | status |
|---|---|---|---|---|
| N1 | Evolutionary substitution model in the scorer (Kimura/HKY + CpG), parameters estimated from confidently aligned queries | molecular evolution; follow-up item 1 | standard models; marginalising them over an uncertain ancestor is elementary (not novel) | **tested: works on realistic queries (T2)** |
| N2 | Neyman–Pearson bounds (single-locus and genome-wide) per condition | statistics; follow-up item 2 | methodology, not a method | tested (U1) |
| N3 | Composition-aware null: predict each query's chance-maximum score from its base composition/complexity and subtract it | PSSM p-value literature (lead above), BLAST composition-based statistics (general knowledge) | composition-based statistics exist for protein BLAST; not found for this setting | to test |
| N4 | Variation-graph baseline with an off-the-shelf graph aligner | pangenomics; follow-up item 3 | baseline, not a method | tested (G1) |
| N5 | Confidence re-calibration: fit a monotone map c → true accuracy from aligned queries (the stated confidences may be mis-calibrated in real data) | E6 robustness result (gain grows when confidences are over-stated) | not searched | to test on mis-calibrated queries |
| N6 | X-drop / banded gapped stage for speed (secondary score) | BLAST | standard | untried |

## Context for the burst + Forward follow-up · 2026-12-04

Probabilistic alignment with uncertainty and marginal alignment probabilities informed the Forward comparison. The paper studies sequence quality scores; this project models uncertainty in ancestral reference bases. [Probabilistic alignments with quality scores](https://doi.org/10.1093/bioinformatics/btr537)

Arribas-Gil and Matias use a context-dependent pair hidden Markov model for statistical alignment. This provides precedent for modeling dependence along an alignment. Our prototype instead carries v9’s ancestral-error state between adjacent matched reference positions and restarts it after a gap. [A context dependent pair hidden Markov model for statistical alignment](https://doi.org/10.2202/1544-6115.1733)

## A filler model from speech keyword spotting

A keyword spotter must locate a short stretch of target speech inside a longer utterance. A filler model assigns likelihood to the surrounding speech. At an insertion junction, the analogous target is the ancestral segment within a longer human query. The pilot compared the evidence for matching each query base against its probability under a first-order DNA background. Specifically, it added log₂[0.25 / P(current base | previous base)] to each aligned column’s v9 score, using the marginal base frequency at the start of the oriented query. Predictable transitions then contribute less evidence for homology. Candidate generation, gap costs and end-clipping penalties came from v9. [Speech keyword-spotting source](https://www.isca-archive.org/interspeech_2005/szoke05_interspeech.pdf) · [Pilot implementation](../scripts/pilot_speech_background.py)

At equal observed reversed-control false hits, the fitted background gained 16 real junction credits over v9 and lost 45 intact credits. The experiment establishes a tradeoff on these queries. The mechanism behind individual gains, and transfer to a different chromosome, remain open. [Pilot results](../results/team/diag/pilot_speech_background.json)

## Reranking accepted placements across domains

Information retrieval systems combine evidence from multiple ranked views of the same item. Speaker verification provides a related example of combining numerical scores. For ancestral alignment, the reporting threshold and choice of locus are distinct decisions. A testable adaptation is to reuse v9's accept/reject decision and use an equal-weight mean of v9 and filler alignment scores to rank existing candidate loci. These are two correlated alignment scores in bits. The mean serves as a ranking heuristic, without a posterior-probability interpretation. [TREC retrieval fusion](https://trec.nist.gov/pubs/trec31/papers/umcp.R.pdf) · [Speaker-verification score fusion](https://www.isca-archive.org/interspeech_2024/wang24l_interspeech.html)

Computer vision offers another approach: classify several crops from the same image at test time. For a long query with weak whole-query coverage, each end can provide an independent search view and nominate a locus overlooked by the full-query search. Statistical signal detection suggests adjusting evidence for the length and number of windows searched. The pilot uses empirical length-specific v9 thresholds and a fixed one-bit switching penalty for two end views. This is a heuristic; the scan-statistic results concern different noise models. [Multi-crop image classification](https://proceedings.neurips.cc/paper_files/paper/2012/file/c399862d3b9d6b76c8436e924a68c45b-Paper.pdf) · [Scale-dependent scan calibration](https://arxiv.org/abs/2008.06136)
