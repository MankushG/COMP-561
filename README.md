# COMP 561 Final Project: Probabilistic Genome Aligner

BLAST-style aligner for mapping short DNA queries against a probabilistic ancestral genome sequence (`probalign/`).

## Setup

Create the Python environment (conda is needed for numba on macOS):

```bash
conda create -p .env -c conda-forge python=3.12 numpy numba scipy matplotlib pytest
```

Optional (for running NCBI BLAST baselines):

```bash
conda create -p .blastenv -c bioconda -c conda-forge blast
```

## Running tests

From the repo root:

```bash
.env/bin/python -m pytest -q
```

## Running the aligner and experiments

Scripts are meant to be run from `scripts/` with the repo root on `PYTHONPATH`:

```bash
cd scripts
PYTHONPATH=.. ../.env/bin/python n13_fast.py                # v7 on dev/validation sets
PYTHONPATH=.. ../.env/bin/python n11_ablation.py            # component ablations
PYTHONPATH=.. ../.env/bin/python r1_real_human.py           # real human chr22 benchmark (hg19)
PYTHONPATH=.. ../.env/bin/python r2_real_human_chimera.py   # real human insertion-junction chimeras
PYTHONPATH=.. ../.env/bin/python r3_real_human_indels_and_bursts.py  # empirical calibration & indel enrichment
PYTHONPATH=.. ../.env/bin/python x13_calibrated_evalue_mapq.py       # POT right-tail E-values & MAPQ
PYTHONPATH=.. ../.env/bin/python make_figures3.py           # heldout4 & D1-D3 figures
PYTHONPATH=.. ../.env/bin/python make_figures_extra.py      # pipeline, real human, calibration & profiling figures
```

## Results and caveats

The final method is `v9` (`scripts/final_method.py`), evaluated once on `heldout4/`
(`results/final4/summary.json`). When quoting results:
- take numbers from the files in `results/`;
- report false-positive rates on both shuffled and reversed-genome nulls;
- use `results/team/diag/d3_timing_mem.json` for speed;
- do not describe the likelihood-ratio references (U1, X12/X16) as upper bounds, because `v9` exceeds them.

To call the final aligner (`v9`) directly in Python:

```python
import sys
sys.path.insert(0, "scripts")
import v6
from probalign import genome

aligner = v6.build("marginal", margin=0.0, prune=0.3, clean=True,
                   bins=v6.BINS_FULL, interp=True, drop_logm=True,
                   clip=(12.0, 4.0), use_banded=True)
q = genome.encode("ACGTACGTACGTACGTACGTACGTACGTAC")
hits = aligner.search(q)
```

For the frozen sim3 configuration, `team_common.v9(team_common.families()["sim3"], fast_sim3=True)`
enables probability-domain burst rescoring on 50-base queries. The option precomputes
two float64 odds tables (about 37 MiB for this reference). Other query lengths use the
standard scorer. Candidate scores can differ slightly from the log-domain approximation.

For accepted placements on the calibrated human chr22 benchmark, construct
`place = team_common.v9_human_placements()` once and call `place(q)` on each
encoded query. It returns all tied top hits, or an empty hit array. Frozen v9
sets the acceptance threshold; partially covered winners trigger fusion on the
existing candidate windows. Use `method="v9"` for v9-only placement. The
returned fusion score ranks loci within an accepted query.

Use `team_common.v9_human_placements(method="junction")` for the experimental
mixed-domain junction ranker. Its saved coefficients combine alignment evidence
with reference confidence and 11-mer abundance around each competing locus.
It uses the same v9 reporting gate. See the
[paired evaluation](results/team/junction_ranker/summary.json) for intact,
junction and simulated performance before choosing a mode.
