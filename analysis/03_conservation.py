# Panel B: is the within-organism percentile rank of a reaction (same BiGG id)
# conserved between organisms? Spearman per measure and organism pair.
# Writes results/conservation_pairs.csv

import itertools
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from lib import *

T = load_table()
cons = []
for m in ALL_MEASURES:
    P = T.pivot(index="reaction", columns="organism", values="pct_" + m)
    for a, b in itertools.combinations(KEYS, 2):
        s = P[[a, b]].dropna()  # shared reactions only
        r, p = stats.spearmanr(s[a], s[b])
        cons.append(dict(measure=m, org_a=a, org_b=b, n_shared=len(s), rho=r, p=p))
C = pd.DataFrame(cons)
C["p_bh"] = multipletests(C.p, method="fdr_bh")[1]
C.to_csv(RES / "conservation_pairs.csv", index=False)
print(
    C.groupby("measure")
    .rho.agg(["mean", "min", "max"])
    .round(3)
    .sort_values("mean", ascending=False)
)
low = C[C.measure.isin(MAIN)].loc[lambda d: d.groupby("measure").rho.idxmin()]
print(
    "least conserved organism pair per measure\n",
    low[["measure", "org_a", "org_b", "n_shared", "rho"]].round(3).to_string(index=False),
)
