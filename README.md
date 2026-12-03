# COMP 561 Final Project: Probabilistic Genome Aligner

BLAST-style aligner for mapping short DNA queries against a probabilistic ancestral genome sequence (`probalign/`).

## Setup

Create and activate the conda environment from the repo root (conda makes installing `numba` much easier on macOS):

```bash
conda create -p .env -c conda-forge python=3.12 numpy numba scipy matplotlib pytest
conda activate ./.env
```

If you also want to run the NCBI BLAST baselines, install `blast` into `.blastenv/` (which `probalign/blast.py` expects):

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
PYTHONPATH=.. ../.env/bin/python n13_fast.py       # v7 on dev/validation sets
PYTHONPATH=.. ../.env/bin/python n11_ablation.py   # component ablations
PYTHONPATH=.. ../.env/bin/python n12_v7_checks.py  # ceiling, FPR, and timing checks
```

To call the final aligner (`v7`) directly in Python:

```python
import sys
sys.path.insert(0, "scripts")
import v6
from probalign import genome

aligner = v6.build("marginal", margin=0.0, prune=0.3)
q = genome.encode("ACGTACGTACGTACGTACGTACGTACGTAC")
hits = aligner.search(q)
```
