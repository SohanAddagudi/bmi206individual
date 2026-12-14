# Loaders, centrality measures and EC labels used by all the scripts.
#
# data/supplement_matrices.npz: adjacency matrices from Additional file 2 of
#   Kim et al. 2019, A[i, j] = 1 is an arc from reaction i to reaction j
# data/bigg: BiGG models, only used for the EC numbers

import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx

ROOT = Path(__file__).resolve().parent.parent
DATA, RES, FIG = ROOT / "data", ROOT / "results", ROOT / "figures"
RES.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
SEED = 206
ORGS = {
    "ecoli": ("iJO1366", "E. coli"),
    "bsub": ("iYO844", "B. subtilis"),
    "gmet": ("iAF987", "G. metallireducens"),
    "kpneu": ("iYL1228", "K. pneumoniae"),
    "scer": ("iMM904", "S. cerevisiae"),
}
KEYS = list(ORGS)
NAME = {k: v[1] for k, v in ORGS.items()}
MODEL = {k: v[0] for k, v in ORGS.items()}

MAIN = ["degree", "betweenness", "bridging", "cascade"]  # the four measures in the paper
# components of the above, plus clustering
EXTRA = [
    "in_degree",
    "out_degree",
    "bridging_coef",
    "clustering",
]
ALL_MEASURES = MAIN + EXTRA


def load_networks():
    z = np.load(DATA / "supplement_matrices.npz", allow_pickle=True)
    return {k: ([str(i) for i in z[k + "_ids"]], z[k].astype(np.uint8)) for k in KEYS}


def to_graph(ids, A):
    G = nx.DiGraph()
    G.add_nodes_from(ids)
    r, c = np.nonzero(A)
    G.add_edges_from((ids[i], ids[j]) for i, j in zip(r, c))
    return G


def bridging_coefficient(G):
    # (1/k_i) / sum_j (1/k_j) over the in- and out-neighbours j of i, k = in + out degree
    # 0 if the node has no incoming or no outgoing arc
    k = {n: G.in_degree(n) + G.out_degree(n) for n in G}
    out = {}
    for n in G:
        if G.in_degree(n) == 0 or G.out_degree(n) == 0:
            out[n] = 0.0
            continue
        nb = (set(G.predecessors(n)) | set(G.successors(n))) - {n}
        out[n] = (1.0 / k[n]) / sum(1.0 / k[j] for j in nb)
    return out


def cascade_sets(G):
    # cascade set of v = nodes that lose all of their inputs when v is removed,
    # followed downstream until nothing else is cut off
    pred = {n: set(G.predecessors(n)) - {n} for n in G}
    succ = {n: set(G.successors(n)) - {n} for n in G}
    out = {}
    for v in G:
        cut = {v}
        queue = list(succ[v])
        while queue:
            q = queue.pop()
            if q in cut:
                continue
            if pred[q] <= cut:  # all inputs of q already cut
                cut.add(q)
                queue.extend(succ[q] - cut)
        out[v] = cut - {v}
    return out


def clustering_directed(G):
    # arcs among the neighbours / (k (k - 1)), k = number of distinct neighbours
    out = {}
    for n in G:
        nb = (set(G.predecessors(n)) | set(G.successors(n))) - {n}
        k = len(nb)
        out[n] = G.subgraph(nb).number_of_edges() / (k * (k - 1)) if k > 1 else 0.0
    return out


def centralities(G):
    bc = nx.betweenness_centrality(
        G, normalized=False
    )  # directed shortest paths, endpoints excluded
    br = bridging_coefficient(G)
    cs = cascade_sets(G)
    cl = clustering_directed(G)
    rows = []
    for n in G:
        i, o = G.in_degree(n), G.out_degree(n)
        rows.append(
            dict(
                reaction=n,
                in_degree=i,
                out_degree=o,
                degree=i + o,
                betweenness=bc[n],
                bridging_coef=br[n],
                bridging=bc[n] * br[n],
                cascade=len(cs[n]),
                clustering=cl[n],
            )
        )
    return pd.DataFrame(rows).set_index("reaction")


EC_NAME = {
    "1": "Oxidoreductase",
    "2": "Transferase",
    "3": "Hydrolase",
    "4": "Lyase",
    "5": "Isomerase",
    "6": "Ligase",
    "7": "Translocase",
}


def ec_classes(key):
    # top-level EC class from the BiGG annotation
    # reactions with EC numbers in more than one class are left unlabelled
    js = json.load(gzip.open(DATA / "bigg" / f"{MODEL[key]}.json.gz"))
    out = {}
    for r in js["reactions"]:
        ec = {e.split(".")[0] for e in r.get("annotation", {}).get("ec-code", [])}
        if len(ec) == 1:
            out[r["id"]] = EC_NAME[ec.pop()]
    return out


def load_table():
    # table from 01_centralities.py plus within-organism percentile ranks (pct_*)
    T = pd.read_csv(RES / "centralities.csv")
    for m in ALL_MEASURES:
        T["pct_" + m] = T.groupby("organism")[m].rank(pct=True)
    return T
