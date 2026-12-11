"""Baseline: Bowtie2 (local mode) on the most-likely sequence."""
import re, subprocess, tempfile
from pathlib import Path
import numpy as np
from .genome import decode
from .evaluate import HIT_DTYPE

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / ".bt2env" / "bin"
INDEX = ROOT / "results" / "bt2db" / "mlgenome"
MINSC = ["--score-min", "G,1,4"]
PRESETS = {
    "bt2_vsl": ["--very-sensitive-local"],
    "bt2_vsl_l10": ["--very-sensitive-local", "-L", "10"],
    "bt2_s1": ["--local", "-L", "8", "-N", "1", "-i", "C,1,0", "-D", "100", "-R", "5"],
}
_CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def ensure_index(fa, index=INDEX):
    index.parent.mkdir(parents=True, exist_ok=True)
    if not Path(str(index) + ".1.bt2").exists():
        subprocess.run([str(BIN / "bowtie2-build"), "--threads", "4", str(fa), str(index)], check=True, capture_output=True)
    return str(index)


def parse_sam(text, nq):
    rows = [[] for _ in range(nq)]
    for line in text.splitlines():
        f = line.split("\t")
        flag = int(f[1])
        if flag & 4:
            continue
        as_ = next(float(x[5:]) for x in f[11:] if x.startswith("AS:i:"))
        q0, ref, qlen = 0, 0, 0
        ops = _CIG.findall(f[5])
        for j, (n, op) in enumerate(ops):
            n = int(n)
            if op in "MDN=X":
                ref += n
            if op in "MIS=X":
                qlen += n
            if op == "S" and j == 0:
                q0 = n
        qend = q0 + sum(int(n) for n, op in ops if op in "MI=X")
        p = int(f[3]) - 1
        rows[int(f[0])].append((p, p + ref, q0, qend, -1 if flag & 16 else 1, as_, 0.0))
    out = []
    for r in rows:
        h = np.array(r, dtype=HIT_DTYPE)
        out.append(h[np.argsort(-h["score"], kind="stable")] if len(h) else h)
    return out


def run_bowtie2(queries, preset, k=500, threads=4, index=INDEX):
    with tempfile.TemporaryDirectory() as td:
        qf = Path(td) / "q.fa"
        qf.write_text("".join(f">{i}\n{decode(q)}\n" for i, q in enumerate(queries)))
        cmd = [str(BIN / "bowtie2"), "-x", str(index), "-f", str(qf), *PRESETS[preset], *MINSC, "-k", str(k),
               "--no-hd", "--no-unal", "-p", str(threads), "--reorder"]
        r = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return parse_sam(r.stdout, len(queries))
