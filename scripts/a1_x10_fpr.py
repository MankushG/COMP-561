"""A1: re-measure and SAVE the realised FPR of X10 (complexity-aware clipping, beta=10) and of v9 on the same
dev-region nulls (nullval = shuffled, nullrev = reversed genomic). X10 previously only printed these numbers."""
import json, os, sys
os.environ.setdefault("TEAM_NPROC", "4")
sys.argv = [sys.argv[0], "10"]
import team_common as tc
from common import RES
import importlib.util
spec = importlib.util.spec_from_file_location("x10", os.path.join(os.path.dirname(__file__), "x10_compclip.py"))
src = open(spec.origin).read().split("beta = float(sys.argv[1])")[0]  # reuse mk_compclip only, do not re-run X10
ns = {}
exec(compile(src, spec.origin, "exec"), ns)
out = {}
fams = ("orig", "real", "sim3")
for name, fn, owner in (("v9", tc.v9, "lead"), ("x10_cclip_b10", ns["mk_compclip"](beta=10.0, thr=2.4), "exp")):
    r = tc.realised_fpr(name, fn, fams=fams, owner=owner)
    out[name] = {f"{f}|{n}": v for (f, n), v in r.items()}
(RES / "team" / "diag" / "a1_x10_fpr.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
