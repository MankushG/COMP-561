# Rules for working on this project

Project: COMP 561 Final Project #2 — BLAST-like aligner for an exact query vs.
a probabilistic genome. Design and experiments are in `PLAN.md`.

## Environment
- Python: `.env/bin/python` (conda env: numpy, numba, scipy, matplotlib, pytest).
- BLAST: `.blastenv/bin/blastn`, `.blastenv/bin/makeblastdb`.
- Tests: `.env/bin/python -m pytest -q`. Run from the repo root.
- Encoding everywhere: A,C,G,T = 0,1,2,3; reverse complement = 3 − x reversed.
  Genome coordinates are 0-based, half-open, always on the + strand.

## Hard rules
1. **Evaluator is frozen.** Once `probalign/evaluate.py` and
   `probalign/simulate.py` are committed with the held-out set, do not edit
   them. If a real bug is found, record it in EXPERIMENTS.md, fix it, and
   regenerate/re-run everything that depended on it — never patch silently.
2. **Held-out data is frozen and used once.** Never edit, regenerate, inspect,
   or run any method on `heldout/` before the final evaluation. The only code
   allowed to read it is `scripts/final_eval.py`, which runs once and writes
   `heldout/FINAL_EVAL.lock`. No tuning of any kind after it has run.
   *Amendment 2026-11-15:* `heldout/` was consumed by the first design before the research phase was
   requested. Its results must not be read or analysed until the research-phase design is frozen.
   `heldout2/` (generated before any research-phase prototype) is governed by the same rule: only
   `scripts/final_eval2.py` may read it, once.
7. **Never claim novelty that was not checked**, and cite only papers actually opened (RESEARCH.md).
3. **Log every experiment** in `EXPERIMENTS.md` — including failures, bugs,
   negative results and abandoned ideas — with date, command, config, result,
   and a one-line interpretation. Log before moving on, not at the end.
4. **Test every function.** Each public function gets a pytest test; DP code is
   cross-checked against a slow pure-Python reference on random inputs.
5. **Suspect results that look too good.** Before believing a strong result,
   check for leakage (truth passed to the method, queries used for tuning),
   off-by-one in the correctness criterion, and compare against the exhaustive
   oracle (a heuristic cannot beat its own oracle except by tie-breaking).
   Shuffled/random queries must not produce "correct" hits.
6. **Report honestly.** Numbers in PROGRESS.md / EXPERIMENTS.md come from saved
   result files in `results/`, never from memory. Include CIs. Say what did
   not work.

## Workflow
- Implement phase by phase (PLAN.md §4); commit after each phase; append a
  short summary to `PROGRESS.md` after each phase.
- All randomness is seeded; experiment scripts live in `scripts/` and write
  JSON/NPZ to `results/` and figures to `figures/`.
- Tuning uses dev queries (origins in the first 80% of the genome) or random
  non-genomic queries only.
- Do not commit `.env/`, `.blastenv/`, caches, or BLAST databases.

## Improvement loop (added 2026-11-15)
- Primary score: top-1 sensitivity at 1% false-positive rate (`probalign/metric.py`; threshold on the method's
  ranking score calibrated on `devsets/null.npz`, shuffled dev-region genomic segments). Secondary: ms/query, memory.
- Work on the 1920-query dev subsample (`loop_common.qset("dev")`); keep a change only if it also holds on
  `devsets/devval.npz` (fresh seed, dev region). Harness: `scripts/loop_common.py`.
- Leaderboard at the top of EXPERIMENTS.md; every idea logged (kept or discarded, and why).
- *2026-11-15: final evaluation run; `heldout3/` is now SPENT too (EXPERIMENTS.md F3). No tuning after it.*
- `heldout/` and `heldout2/` are spent. `heldout3/` is frozen for the single final evaluation. Never read it before then.
- Stop after 5 consecutive ideas without a meaningful (CI-supported) gain; then write the summary in PROGRESS.md.

## Extended evaluation and held-out set 4 (added 2026-11-16)
- `heldout4/` (families orig, real, sim3, chim + null) is FROZEN. Do not read, load, inspect, or
  evaluate it prior to the final run. Only `scripts/final_eval4.py` may read it, once.
  `heldout/`, `heldout2/`, `heldout3/` are spent and must not be used either (no tuning on `results/final*`).
- Its origins are the chunks in `devsets/reserved4.npy` (24 x 3 kb over the whole genome). Every tuning, training,
  and null sequence must avoid these chunks: load sets through `scripts/team_common.py` (`qset`,
  `null_segments`, `allowed_intervals`), which filters old sets and refuses held-out names.
- Calibration null: `devsets/nullc.npz`; realised FPR: `nullval`, `nullrev` (never fit or calibrate on these two).
- Families and acceptance: a change is accepted only if it beats the current best on the dev AND validation set of
  a family (paired McNemar, p <= 0.05 on each, same direction) and loses significantly on no set of any family.
- `probalign/simulate.py`, `probalign/evaluate.py` stay frozen; `probalign/simulate2.py`, `simulate3.py`,
  `chimera.py`, `regions.py` and `scripts/h4_setup.py` are frozen too now that heldout4 exists.
- Query sets are loaded with `probalign/qio.py` (via `team_common.qset` / `common.dev`), never with
  `simulate.load_queryset`, which uses ~10-15 GB for a 12,800-query set.

## Verification checklist for anyone reading or writing about these results (added 2026-12-04, audit A1)
Audit A1 (EXPERIMENTS.md, last entry) found that the numbers were right but several *interpretations* were not.
Before quoting anything:
1. **Open the result file.** Quote numbers from `results/**.json|npz` or the matching log, never from the notes alone.
   If a claim has no saved file (e.g. something only printed to the terminal), re-run it and save it first.
2. **Compare like with like.** Before computing a difference, check that both numbers come from the same query set,
   the same nulls, the same region and the same run. Mixing heldout4 and dev-region nulls produced a wrong "~30%" (X10).
3. **Speed claims need same-run timing.** Use D3 (`d3_timing_mem.json`). Wall times in `final4.log` include null runs
   and worker start-up. N13/E8 are older, separate runs. BLAST timing depends on `-evalue` (10 vs 1000): give both.
4. **Nothing in this project is a valid upper bound for v9.** v9 exceeds both U1 and X12/X16. If a method beats an
   "oracle", the oracle is wrong (RULES.md rule 5).
5. **Check multiplicity and independence before quoting a p-value.**
   - R1 has 4 query lengths per anchor and R2 has 4 queries per junction, so their p-values are optimistic.
   - X15 picked gamma among three values on validation data.
   - Do not combine counts across settings (e.g. gamma=4 and gamma=6).
6. **Report both nulls.** Quote FPR on shuffled *and* reversed nulls. A gain on one can be a loss on the other
   (soft-clipping, X15b).
7. **Biological labels need evidence.** Do not name repeat families (Alu/L1) or call something "primate-specific"
   or "well-calibrated" unless a check in the repo shows it. Only RepeatMasker soft-masking was checked (83%).
8. **Post-heldout4 work is exploratory.** X10, X15a and X15b were evaluated on validation data after heldout4 was
   spent; describe them as future work, never as results of the final method.
9. **heldout4 = fresh queries, not unseen regions.** 20 of its 24 chunks lie in the region used to develop v1–v7.
10. **The final method is v9** (`scripts/final_method.py`, `team_common.v9`). It is frozen and must not be re-tuned.
11. **No AI attribution or watermarks** in any file or commit (no Co-Authored-By / "Generated with" lines, no hidden
    characters, no provenance metadata).
