"""Table: v9 minus Bowtie2 sensitivity at matched realised 1% FPR (nullval, nullrev), block-bootstrap 95% CI."""
import json
from common import RES

R = json.loads((RES / "team" / "eval2" / "y1_fpr_curves.json").read_text())["results"]
rows = []
for key, r in R.items():
    for m in ("blast", "bt2_vsl", "bt2_vsl_l10", "bt2_s1"):
        for ns in ("nullval", "nullrev"):
            e = r["methods"][m]["matched_realised_fpr"][ns]["0.01"]
            rows.append(dict(set=key, method=m, null=ns, sens=e["sens"], v9=r["methods"]["v9"]["matched_realised_fpr"][ns]["0.01"]["sens"],
                             diff=e.get("v9_minus_this"), ci=e.get("v9_minus_this_ci_block")))
out = RES / "bt2_v9_matched_fpr.json"
out.write_text(json.dumps(rows, indent=1))
f = lambda x: "n/a" if x is None or x != x else f"{x:.3f}"
for ns in ("nullval", "nullrev"):
    print(ns)
    for s in dict.fromkeys(x["set"] for x in rows):
        line = []
        for x in rows:
            if x["set"] == s and x["null"] == ns:
                ci = x["ci"]
                line.append(f"{x['method']}: {f(x['sens'])} d={f(x['diff'])} [{f(ci[0]) if ci else 'n/a'},{f(ci[1]) if ci else 'n/a'}]")
        print(" ", s, f"v9={f(next(x['v9'] for x in rows if x['set']==s and x['null']==ns))}", " | ".join(line))
