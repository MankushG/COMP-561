"""Generate heldout4 query families and clean dev/validation sets."""
import hashlib, sys
import numpy as np
from probalign import genome, simulate, simulate2, simulate3, regions, chimera
from common import ROOT

seq, conf = genome.load_genome()
L = len(seq)
cut = int(0.8 * L)
DEV, H4 = ROOT / "devsets", ROOT / "heldout4"
if (DEV / "reserved4.npy").exists() or H4.exists():
    sys.exit("already set up; refusing to overwrite")
LENGTHS, MUS, INDELS = (30, 50, 100, 200), (0.0, 0.05, 0.10, 0.20), (0.0, 0.02)
NULL_LENGTHS = (30, 50, 70, 100, 140, 200)

# 1. reserved chunks
NCH, CH = 24, 3000
rng = np.random.default_rng(4040401)
best = None
for attempt in range(5000):
    st = np.sort(rng.integers(0, L - CH, NCH))
    if (np.diff(st) < CH + 2000).any():
        continue
    iv = np.stack([st, st + CH], 1)
    r = np.concatenate([conf[a:b] for a, b in iv])
    dv = np.concatenate([conf[a:b] for a, b in regions.complement(iv, 0, cut)])
    d = abs(r.mean() - dv.mean()) / 0.002 + abs((r < 0.8).mean() - (dv < 0.8).mean()) / 0.004 + abs((r < 0.5).mean() - (dv < 0.5).mean()) / 0.002
    if best is None or d < best[0]:
        best = (d, iv, attempt)
    if d < 1.0:
        break
d, RESV, attempt = best
r = np.concatenate([conf[a:b] for a, b in RESV])
ALLOW = regions.complement(RESV, 0, cut)
dv = np.concatenate([conf[a:b] for a, b in ALLOW])
print(f"reserved: {NCH} chunks x {CH} bp = {NCH * CH} bp ({NCH * CH / L:.1%}), {int((RESV[:, 0] >= cut).sum())} chunks in the old held-out region, attempt {attempt}")
print(f"  mean conf {r.mean():.4f} (clean dev region {dv.mean():.4f}); <0.8: {(r < 0.8).mean():.4f} ({(dv < 0.8).mean():.4f}); <0.5: {(r < 0.5).mean():.4f} ({(dv < 0.5).mean():.4f})")
np.save(DEV / "reserved4.npy", RESV)
TAB = simulate3.origin_tables(seq)

# generators
def grid(sim, iv, n, rng, lengths=LENGTHS, mus=MUS, indels=INDELS):
    P = {k: [] for k in ("queries", "start", "end", "strand", "length", "mu", "indel", "kind")}
    for Lq in lengths:
        for mu in mus:
            for ind in indels:
                if sim == 3:
                    qs = simulate3.simulate_queries3(seq, conf, n, Lq, rng, iv, tables=TAB, mu=mu, indel=ind)
                    parts = [qs]
                else:
                    parts = []
                    for _ in range(n):
                        reg = regions.sample_interval(iv, Lq, rng)
                        parts.append(simulate.simulate_queries(seq, conf, 1, Lq, rng, region=reg, mu=mu, indel=ind) if sim == 1 else
                                     simulate2.simulate_queries2(seq, conf, 1, Lq, rng, region=reg, mu=mu, kappa=4.0, cpg_factor=6.0, indel=ind))
                for qs in parts:
                    P["queries"] += qs["queries"]
                    for k in ("start", "end", "strand"):
                        P[k].append(qs[k])
                    P["kind"].append(qs["kind"] if "kind" in qs else np.zeros(len(qs["queries"]), dtype=np.int8))
                P["length"].append(np.full(n, Lq))
                P["mu"].append(np.full(n, mu))
                P["indel"].append(np.full(n, ind))
    return {k: (v if k == "queries" else np.concatenate(v)) for k, v in P.items()}

def chim(iv, n, rng):
    """Homologous part 35 or 70 bp (original simulator, no indels) at mu 0.05 / 0.1, random flank = 30% or 50% of the query."""
    P = {k: [] for k in ("queries", "start", "end", "strand", "length", "mu", "indel", "flank", "side", "hom")}
    for hom in (35, 70):
        for mu in (0.05, 0.10):
            for fr in (0.3, 0.5):
                for _ in range(n):
                    qs = simulate.simulate_queries(seq, conf, 1, hom, rng, region=regions.sample_interval(iv, hom, rng), mu=mu)
                    q, side = chimera.add_flank(qs["queries"][0], fr, rng)
                    P["queries"].append(q)
                    P["side"].append([side])
                    for k in ("start", "end", "strand"):
                        P[k].append(qs[k])
                    P["length"].append([len(q)])
                    P["mu"].append([mu])
                    P["indel"].append([0.0])
                    P["flank"].append([fr])
                    P["hom"].append([hom])
    return {k: (v if k == "queries" else np.concatenate(v)) for k, v in P.items()}

def nulls(iv, n, rng, kind):
    qs, ln = [], []
    for m in NULL_LENGTHS:
        for _ in range(n):
            a, b = regions.sample_interval(iv, m, rng)
            s = int(rng.integers(a, b - m + 1))
            x = seq[s:s + m]
            qs.append(rng.permutation(x) if kind == "shuffled" else x[::-1].copy())
            ln.append(m)
    z = np.zeros(len(qs), dtype=np.int64)
    return {"queries": qs, "start": z, "end": z, "strand": z.astype(np.int8), "length": np.array(ln)}

def save(path, qs, meta):
    simulate.save_queryset(path, qs, meta)
    print(f"  {path.relative_to(ROOT)}: {len(qs['queries'])} queries")
    return hashlib.sha256(path.read_bytes()).hexdigest()

# 2. held-out set 4
H4.mkdir()
sums = []
for name, fn, seed in (("orig", lambda r: grid(1, RESV, 200, r), 4040411), ("real", lambda r: grid(2, RESV, 200, r), 4040412),
                       ("sim3", lambda r: grid(3, RESV, 200, r), 4040413), ("chim", lambda r: chim(RESV, 400, r), 4040414)):
    sums.append((save(H4 / f"{name}.npz", fn(np.random.default_rng(seed)), {"split": "heldout4", "family": name, "seed": seed}), f"{name}.npz"))
r = np.random.default_rng(4040415)
a, b = nulls(RESV, 1000, r, "shuffled"), nulls(RESV, 1000, r, "reversed")
nq = {"queries": a["queries"] + b["queries"], **{k: np.concatenate([a[k], b[k]]) for k in ("start", "end", "strand", "length")},
      "nullkind": np.repeat([0, 1], len(a["queries"]))}
sums.append((save(H4 / "null.npz", nq, {"split": "heldout4", "family": "null", "nullkind": "0 shuffled, 1 reversed"}), "null.npz"))
(H4 / "SHA256SUMS").write_text("".join(f"{h}  {f}\n" for h, f in sums))
(H4 / "README.md").write_text("Held-out set 4. FROZEN. Do not read, inspect, load or evaluate anything in this directory before the final evaluation"
                              ". Only scripts/final_eval4.py may read it, once.\nOrigins: the chunks in devsets/reserved4.npy. "
                              "Families: orig (simulate.py), real (simulate2.py, kappa 4, CpG x6), sim3 (simulate3.py), chim (35/70 bp homologous + 30%/50% random flank), "
                              "null (shuffled and reversed segments of the same chunks).\n")
(H4 / "FROZEN").write_text("frozen at creation; see README.md\n")
for f in H4.iterdir():
    f.chmod(0o444)

# 3. clean dev-side sets
for name, fn, seed in (("train1", lambda r: grid(1, ALLOW, 60, r), 4040421),
                       ("train3", lambda r: grid(3, ALLOW, 60, r), 4040422), ("dev3", lambda r: grid(3, ALLOW, 60, r), 4040423),
                       ("devval3", lambda r: grid(3, ALLOW, 150, r), 4040424),
                       ("trainchim", lambda r: chim(ALLOW, 200, r), 4040425), ("devchim", lambda r: chim(ALLOW, 200, r), 4040426),
                       ("devvalchim", lambda r: chim(ALLOW, 400, r), 4040427),
                       ("nullc", lambda r: nulls(ALLOW, 1500, r, "shuffled"), 4040428), ("nullval", lambda r: nulls(ALLOW, 1000, r, "shuffled"), 4040429),
                       ("nullrev", lambda r: nulls(ALLOW, 1000, r, "reversed"), 4040430)):
    if (DEV / f"{name}.npz").exists():
        sys.exit(f"{name} exists")
    save(DEV / f"{name}.npz", fn(np.random.default_rng(seed)), {"split": name, "seed": seed, "clean": True})
print("done")
