# Panel A: Spearman correlation between the four measures in each organism
# (bootstrap CI, BH correction), compared to a degree-preserving null.
# Writes results/spearman_main_pairs.csv

import itertools
import random
import numpy as np
import pandas as pd
import igraph as ig
from scipy import stats
from statsmodels.stats.multitest import multipletests
from lib import *

rng = np.random.default_rng(SEED)
random.seed(SEED)  # igraph rewire uses python's random module
T = load_table()
PAIRS = list(itertools.combinations(MAIN, 2))
NBOOT, NNULL = 2000, 200


def spearman_boot(x, y, nboot=NBOOT):
    n = len(x)
    rho, p = stats.spearmanr(x, y)
    bs = np.empty(nboot)
    for b in range(nboot):
        i = rng.integers(0, n, n)
        bs[b] = stats.spearmanr(x[i], y[i])[0]
    return rho, p, np.nanpercentile(bs, 2.5), np.nanpercentile(bs, 97.5), np.nanstd(bs)


# observed correlations, six pairs of measures per organism
rows = []
for k in KEYS:
    d = T[T.organism == k]
    for a, b in PAIRS:
        rho, p, lo, hi, se = spearman_boot(d[a].to_numpy(), d[b].to_numpy())
        rows.append(
            dict(organism=k, a=a, b=b, n=len(d), rho=rho, p=p, ci_lo=lo, ci_hi=hi, boot_se=se)
        )
C = pd.DataFrame(rows)
C["p_bh"] = multipletests(C.p, method="fdr_bh")[1]


# null model: rewire arcs, keeping in- and out-degree of every node
def fast_measures(A):
    # same four measures as lib.centralities but from the adjacency matrix,
    # networkx is too slow to run on 200 rewired networks per organism
    n = len(A)
    g = ig.Graph.Adjacency(A.tolist(), mode="directed")
    bc = np.array(g.betweenness(directed=True))
    kin, kout = A.sum(0), A.sum(1)
    k = (kin + kout).astype(float)
    U = ((A + A.T) > 0).astype(float)
    np.fill_diagonal(U, 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        br = np.where((kin > 0) & (kout > 0), (1 / k) / (U @ (1 / k)), 0.0)
    pred = [set(np.nonzero(A[:, j])[0]) for j in range(n)]
    succ = [np.nonzero(A[i])[0] for i in range(n)]
    cas = np.zeros(n, int)
    for v in range(n):
        cut = {v}
        q = list(succ[v])
        while q:
            x = q.pop()
            if x in cut:
                continue
            if pred[x] <= cut:
                cut.add(x)
                q.extend(s for s in succ[x] if s not in cut)
        cas[v] = len(cut) - 1
    return dict(degree=k, betweenness=bc, bridging=bc * br, cascade=cas)


null_rows = []
for k, (ids, A) in load_networks().items():
    obs = fast_measures(A)
    d = T[T.organism == k].set_index("reaction").loc[ids]
    assert (
        np.allclose(obs["betweenness"], d.betweenness)
        and (obs["cascade"] == d.cascade).all()
        and np.allclose(obs["bridging"], d.bridging)
    )
    g = ig.Graph.Adjacency(A.tolist(), mode="directed")
    E = g.ecount()
    sims = {p: [] for p in PAIRS}
    for r in range(NNULL):
        h = g.copy()
        h.rewire(n=10 * E, mode="simple")
        m = fast_measures(np.array(h.get_adjacency().data, dtype=np.uint8))
        for a, b in PAIRS:
            sims[(a, b)].append(stats.spearmanr(m[a], m[b])[0])
    for a, b in PAIRS:
        s = np.array(sims[(a, b)])
        o = stats.spearmanr(obs[a], obs[b])[0]
        null_rows.append(
            dict(
                organism=k,
                a=a,
                b=b,
                null_mean=s.mean(),
                null_lo=np.percentile(s, 2.5),
                null_hi=np.percentile(s, 97.5),
                z=(o - s.mean()) / s.std(ddof=1),
                p_emp=(1 + (np.abs(s - s.mean()) >= abs(o - s.mean())).sum()) / (NNULL + 1),
            )
        )
    print(k, "null done", flush=True)
C = C.merge(pd.DataFrame(null_rows), on=["organism", "a", "b"])
C.to_csv(RES / "spearman_main_pairs.csv", index=False)
print(C.round(3).to_string())
