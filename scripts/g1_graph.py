"""Item 3: graph-aligner baseline. Genome -> variation graph (4-way bubble where conf < tau), GraphAligner 1.0.20
(bioconda) with sensitive minimizer seeds; ranking score = its alignment score (AS). Same primary score."""
import subprocess, tempfile, sys
from pathlib import Path
import numpy as np
from probalign import graph
from probalign.genome import decode
from common import load, ROOT
from loop_common import evaluate_method, compare, breakdown, RES

seq, conf = load()
G = ROOT / "results" / "graph"
G.mkdir(exist_ok=True)
def runner(tau, extra):
    gfa = G / f"g{int(tau * 100)}.gfa"
    nodes = G / f"g{int(tau * 100)}_nodes.npz"
    if not gfa.exists():
        text, st, ln = graph.build_gfa(seq, conf, tau)
        gfa.write_text(text)
        np.savez(nodes, st=st, ln=ln)
    z = np.load(nodes)
    st, ln = z["st"], z["ln"]
    def run(queries, chunk=2000):
        out = []
        for a in range(0, len(queries), chunk):
            qs = queries[a:a + chunk]
            with tempfile.TemporaryDirectory() as td:
                fa = Path(td) / "q.fa"
                fa.write_text("".join(f">{i}\n{decode(q)}\n" for i, q in enumerate(qs)))
                r = subprocess.run([str(ROOT / ".graphenv/bin/GraphAligner"), "-g", str(gfa), "-f", str(fa), "-a", str(Path(td) / "o.gaf"), "-t", "10", *extra], capture_output=True)
                if r.returncode:
                    raise RuntimeError(r.stderr[-300:])
                out += graph.parse_gaf((Path(td) / "o.gaf").read_text(), len(qs), st, ln)
        return out
    return run
SEED = ["-x", "vg", "--seeds-minimizer-length", "7", "--seeds-minimizer-windowsize", "7", "--seeds-minimizer-density", "-1", "--seeds-minimizer-ignore-frequent", "0"]
R = {}
for tau in (0.8, 0.0, 0.95):
    name = f"GraphAligner tau={tau:g}" if tau > 0 else "GraphAligner linear (no bubbles)"
    R[tau] = evaluate_method(name, runner(tau, SEED), ("dev", "devval"))
    print("  ", breakdown(R[tau]["dev"]))
for s in ("dev", "devval"):
    v3 = np.load(RES / "loop" / f"v3_glocal+margin__{s}.npz")["sens"]
    bl = np.load(RES / "loop" / f"BLAST-w7__{s}.npz")["sens"]
    for tau in R:
        compare(R[tau][s], bl, f"GraphAligner tau={tau} vs BLAST [{s}]")
        compare(v3, R[tau][s], f"v3 vs GraphAligner tau={tau} [{s}]")
    compare(R[0.8][s], R[0.0][s], f"graph tau=0.8 vs linear [{s}]")
