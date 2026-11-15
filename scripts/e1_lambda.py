"""Estimate Gumbel lambda and K parameters for ungapped and gapped scoring."""
import numpy as np
from common import get_stats, save

rows = []
for scheme in ("marginal", "ml", "expected"):
    for mu_s in (0.05,):
        for go, ge, tag in ((1000.0, 1000.0, "ungapped"), (8.0, 1.5, "gapped 8/1.5"), (5.0, 1.0, "gapped 5/1")):
            st, d = get_stats(scheme, mu_s, go, ge, n_per=300)
            means = {m: round(float(np.mean(v)), 2) for m, v in d["maxima"].items()}
            rows.append({"scheme": scheme, "mu_s": mu_s, "gaps": tag, "lambda": st.lam, "K": st.K, "beta": st.beta, "mean_max": means})
            print(f"{scheme:9s} {tag:13s} lambda={st.lam:.3f} (ln2=0.693) K={st.K:.3f} mean max by m: {means}", flush=True)
save("e1_lambda.json", rows)
