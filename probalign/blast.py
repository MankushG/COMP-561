"""Baseline: NCBI blastn on the most-likely sequence."""
import subprocess, tempfile
from pathlib import Path
import numpy as np
from .genome import decode
from .evaluate import HIT_DTYPE

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / ".blastenv" / "bin"
TASKS = {
    "megablast": ["-task", "megablast"],
    "blastn": ["-task", "blastn"],
    "blastn-short": ["-task", "blastn-short"],
    "blastn-w7": ["-task", "blastn", "-word_size", "7"],
}


def make_db(seq, dbdir=ROOT / "results" / "blastdb", name="mlgenome"):
    dbdir = Path(dbdir)
    dbdir.mkdir(parents=True, exist_ok=True)
    fa = dbdir / f"{name}.fa"
    if not (dbdir / f"{name}.nsq").exists():
        fa.write_text(f">{name}\n{decode(seq)}\n")
        subprocess.run([str(BIN / "makeblastdb"), "-in", str(fa), "-dbtype", "nucl", "-out", str(dbdir / name)],
                       check=True, capture_output=True)
    return str(dbdir / name)


def parse_tabular(text, nq):
    rows = [[] for _ in range(nq)]
    for line in text.splitlines():
        f = line.split("\t")
        qi, s0, s1, bits, ev, q0, q1 = int(f[0]), int(f[1]), int(f[2]), float(f[4]), float(f[5]), int(f[6]), int(f[7])
        strand = 1 if f[3] == "plus" else -1
        rows[qi].append((min(s0, s1) - 1, max(s0, s1), q0 - 1, q1, strand, bits, ev))
    out = []
    for r in rows:
        h = np.array(r, dtype=HIT_DTYPE)
        out.append(h[np.argsort(-h["score"], kind="stable")] if len(h) else h)
    return out


def run_blast(db, queries, task="blastn", evalue=10.0, threads=4, extra=()):
    """Returns a list of HIT_DTYPE arrays (score = bit score), sorted by score.
    DUST filtering is off (our tool has no low-complexity masking)."""
    with tempfile.TemporaryDirectory() as td:
        qf = Path(td) / "q.fa"
        qf.write_text("".join(f">{i}\n{decode(q)}\n" for i, q in enumerate(queries)))
        cmd = [str(BIN / "blastn"), "-db", db, "-query", str(qf), *TASKS[task], "-evalue", str(evalue),
               "-dust", "no", "-num_threads", str(threads), "-max_hsps", "50",
               "-outfmt", "6 qseqid sstart send sstrand bitscore evalue qstart qend", *extra]
        r = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return parse_tabular(r.stdout, len(queries))
