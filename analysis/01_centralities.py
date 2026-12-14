# Compute the centralities for every reaction in the five networks.
# Writes results/centralities.csv and results/network_summary.csv

import pandas as pd
import networkx as nx
from lib import *

# sanity check: toy network from the paper (Fig. 1), values should match Table 2
T = nx.DiGraph(
    [
        ("A", "B"),
        ("A", "C"),
        ("A", "D"),
        ("B", "D"),
        ("C", "D"),
        ("D", "E"),
        ("E", "F"),
        ("F", "G"),
        ("G", "F"),
    ]
)
toy = centralities(T).round(4)
assert toy.betweenness.to_dict() == dict(A=0, B=0, C=0, D=9, E=8, F=5, G=0)
assert toy.cascade.to_dict() == dict(A=4, B=0, C=0, D=1, E=0, F=1, G=0)
assert abs(toy.bridging["E"] - 6.8571) < 1e-3 and abs(toy.bridging["D"] - 1.2273) < 1e-3
print("toy network matches Kim et al. Table 2")

nets = load_networks()
frames, summ = [], []
for k in KEYS:
    ids, A = nets[k]
    G = to_graph(ids, A)
    df = centralities(G)
    df["ec"] = df.index.map(ec_classes(k))  # NaN if no EC number or more than one class
    df.insert(0, "organism", k)
    frames.append(df.reset_index())
    summ.append(
        dict(
            organism=NAME[k],
            model=MODEL[k],
            nodes=len(G),
            arcs=G.number_of_edges(),
            zero_cascade=int((df.cascade == 0).sum()),
            zero_betweenness=int((df.betweenness == 0).sum()),
            max_cascade=int(df.cascade.max()),
        )
    )
all_ = pd.concat(frames, ignore_index=True)
all_.to_csv(RES / "centralities.csv", index=False)
s = pd.DataFrame(summ)
s.to_csv(RES / "network_summary.csv", index=False)
print(s.to_string())
print(pd.crosstab(all_.organism, all_.ec.fillna("(no single EC class)")).to_string())
