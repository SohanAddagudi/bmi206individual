# Draws all figures from results/*.csv
#   figure_composite.png           panels A, B, C together
#   panel_A/B/C_*.png              the panels on their own
#   supp_conservation_by_pair.png  panel B split by organism pair
#   supp_transfer.png              cross-organism transfer of the classifier

import itertools
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from lib import *

INK, SEC, MUTE, GRID, SURF = "#0b0b0b", "#52514e", "#8a8983", "#e4e3df", "#ffffff"
ORGC = dict(zip(KEYS, ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]))
ORGM = dict(zip(KEYS, ["o", "s", "^", "D", "v"]))
BLUE, ORANGE, NEUTRAL = "#2a78d6", "#eb6834", "#b9b8b2"
SEQ = LinearSegmentedColormap.from_list("seq", ["#f0efec", "#a9c9ef", "#2a78d6", "#123f7a"])
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 11,
        "text.color": INK,
        "axes.labelcolor": SEC,
        "xtick.color": SEC,
        "ytick.color": SEC,
        "axes.edgecolor": MUTE,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlecolor": INK,
        "axes.grid": False,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "legend.frameon": False,
        "legend.fontsize": 10,
        "figure.facecolor": SURF,
        "axes.facecolor": SURF,
        "savefig.facecolor": SURF,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "xtick.major.size": 3,
        "ytick.major.size": 0,
    }
)
SHORT = {
    "degree": "Degree",
    "betweenness": "Betweenness",
    "bridging": "Bridging",
    "cascade": "Cascade",
    "in_degree": "In-degree",
    "out_degree": "Out-degree",
    "bridging_coef": "Bridging coef.",
    "clustering": "Clustering",
}


def correlations_vs_null(fig):
    # panel A: observed Spearman with bootstrap CI vs the null range
    C = pd.read_csv(RES / "spearman_main_pairs.csv")
    pairs = list(itertools.combinations(MAIN, 2))
    ax = fig.subplots()
    for i, (a, b) in enumerate(pairs):
        y0 = len(pairs) - 1 - i
        for j, k in enumerate(KEYS):
            r = C[(C.organism == k) & (C.a == a) & (C.b == b)].iloc[0]
            y = y0 + 0.28 - 0.14 * j
            ax.plot(
                [r.null_lo, r.null_hi], [y, y], color=NEUTRAL, lw=5, solid_capstyle="butt", zorder=1
            )
            ax.plot([r.ci_lo, r.ci_hi], [y, y], color=ORGC[k], lw=1.6, zorder=2)
            ax.plot(r.rho, y, marker=ORGM[k], color=ORGC[k], ms=7, mec=SURF, mew=0.8, zorder=3)
        if i:
            ax.axhline(y0 + 0.5, color=GRID, lw=0.6)
    ax.axvline(0, color=MUTE, lw=0.8, zorder=0)
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels(
        [f"{SHORT[a]} vs {SHORT[b]}" for a, b in pairs][::-1], color=INK, fontsize=11.5
    )
    ax.set_xlim(-0.4, 1.0)
    ax.set_ylim(-0.55, len(pairs) - 0.45)
    ax.set_xlabel(
        "Spearman correlation between two measures (point = observed, line = 95% bootstrap CI)"
    )
    h = [
        plt.Line2D(
            [], [], marker=ORGM[k], color=ORGC[k], ms=7, mec=SURF, mew=0.8, lw=1.6, label=NAME[k]
        )
        for k in KEYS
    ]
    h.append(
        plt.Line2D(
            [],
            [],
            color=NEUTRAL,
            lw=5,
            label="Expected from degree alone\n(200 rewired networks,\n95% range)",
        )
    )
    lg = ax.legend(handles=h, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=10)
    for t in lg.get_texts()[:5]:
        t.set_style("italic")
    ax.spines["left"].set_visible(False)


def conservation(fig):
    # panel B: one dot per organism pair
    C = pd.read_csv(RES / "conservation_pairs.csv")
    order = C.groupby("measure").rho.mean().sort_values(ascending=False).index.tolist()
    ax = fig.subplots()
    rng = np.random.default_rng(2)
    for i, m in enumerate(order):
        s = C[C.measure == m]
        y = len(order) - 1 - i
        ax.scatter(
            s.rho,
            y + rng.uniform(-0.16, 0.16, len(s)),
            s=30,
            color=BLUE if m in MAIN else NEUTRAL,
            alpha=0.8,
            ec=SURF,
            lw=0.6,
            zorder=2,
        )
        ax.plot([s.rho.mean()] * 2, [y - 0.3, y + 0.3], color=INK, lw=2, zorder=3)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([SHORT[m] for m in order][::-1], color=INK)
    ax.set_xlim(0.4, 1.0)
    ax.xaxis.grid(True)
    ax.set_axisbelow(True)
    ax.set_xlabel(
        "Spearman correlation of a reaction's percentile in organism A vs organism B\n(one dot per organism pair; bar = mean)"
    )
    ax.spines["left"].set_visible(False)
    h = [
        plt.Line2D([], [], marker="o", ls="", color=BLUE, ms=6, label="Proposal's four measures"),
        plt.Line2D([], [], marker="o", ls="", color=NEUTRAL, ms=6, label="Additional measures"),
    ]
    ax.legend(handles=h, loc="upper left", fontsize=9.5)


def classification(fig):
    # panel C: macro-F1 per model, one subplot per organism
    R = pd.read_csv(RES / "classification_within.csv")
    models = [
        "majority",
        "stratified random",
        "degree",
        "betweenness",
        "bridging",
        "cascade",
        "all 4",
        "all 8",
        "neighbour vote",
    ]
    names = [
        "Majority class",
        "Random (stratified)",
        "Degree only",
        "Betweenness only",
        "Bridging only",
        "Cascade only",
        "All 4 measures",
        "8 centrality features",
        "Neighbour vote (reference)",
    ]
    col = [NEUTRAL, NEUTRAL, "#9dc0ea", "#9dc0ea", "#9dc0ea", "#9dc0ea", BLUE, "#123f7a", ORANGE]
    axes = fig.subplots(1, 5, sharey=True, sharex=True)
    for ax, k in zip(axes, KEYS):
        s = R[R.organism == k].set_index("model").loc[models]
        y = np.arange(len(models))[::-1]
        ax.barh(y, s.macro_f1, height=0.62, color=col, zorder=2)
        ax.errorbar(
            s.macro_f1, y, xerr=s.macro_f1_sd, fmt="none", ecolor=INK, elinewidth=1, zorder=3
        )
        for yy, v in zip(y, s.macro_f1):
            ax.text(v + 0.03, yy, f"{v:.2f}", va="center", fontsize=9.5, color=INK)
        ax.set_title(f"{NAME[k]}", style="italic", fontsize=11.5, pad=22)
        ax.text(
            0,
            1.0,
            f"{int(s.n.iloc[0])} reactions, {int(s.n_classes.iloc[0])} classes",
            transform=ax.transAxes,
            fontsize=8.5,
            color=SEC,
            va="bottom",
        )
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.5, 1])
        ax.set_xticklabels(["0", "0.5", "1"])
        ax.xaxis.grid(True)
        ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False)
        ax.set_yticks(y)
        ax.set_yticklabels(names, color=INK)
    fig.supxlabel(
        "Macro-F1, 5-fold cross-validation repeated 5 times (bar = mean, whisker = SD across repeats)",
        fontsize=10.5,
        color=SEC,
    )


def conservation_by_pair(fig):
    # panel B by organism pair, ordered by number of shared reactions
    C = pd.read_csv(RES / "conservation_pairs.csv")
    C["pair"] = list(zip(C.org_a, C.org_b))
    nsh = C.drop_duplicates("pair").set_index("pair").n_shared.sort_values(ascending=False)
    cols = nsh.index.tolist()
    MC = {"degree": INK, "betweenness": "#2a78d6", "bridging": "#eb6834", "cascade": "#1baf7a"}
    MM = {"degree": "o", "betweenness": "s", "bridging": "^", "cascade": "D"}
    ax = fig.subplots()
    x = np.arange(len(cols))
    for m in MAIN:
        y = C[C.measure == m].set_index("pair").rho[cols].values
        ax.plot(
            x,
            y,
            color=MC[m],
            lw=1.4,
            marker=MM[m],
            ms=6.5,
            mec=SURF,
            mew=0.8,
            label=SHORT[m],
            zorder=3 if m == "degree" else 2,
        )
    ax.set_xticks(x)
    ax.set_xticklabels(
        [f"{NAME[a]} / {NAME[b]} ({nsh[(a, b)]})" for a, b in cols],
        style="italic",
        rotation=38,
        ha="right",
        rotation_mode="anchor",
        fontsize=9.5,
    )
    ax.set_xlabel("Organism pair (number of shared reactions)")
    ax.set_ylim(0.45, 1.0)
    ax.set_xlim(-0.5, len(cols) - 0.5)
    ax.yaxis.grid(True)
    ax.set_axisbelow(True)
    ax.set_ylabel("Rank agreement between organisms (Spearman ρ)")
    ax.tick_params(axis="y", length=3)
    ax.legend(loc="lower left", fontsize=10, handlelength=1.8)


def transfer(fig):
    # train/test heatmaps for the four-measure classifier
    X = pd.read_csv(RES / "classification_transfer.csv")
    W = pd.read_csv(RES / "classification_within.csv")
    W = W[W.model == "all 4"].set_index("organism").macro_f1
    axes = fig.subplots(1, 2)
    for ax, colname, t in zip(
        axes,
        ["macro_f1", "macro_f1_novel"],
        [
            "Tested on:\nall reactions",
            "Tested on: only reactions absent\nfrom the training organism",
        ],
    ):
        M = (
            X.pivot(index="train", columns="test", values=colname)
            .reindex(index=KEYS, columns=KEYS)
            .to_numpy(float)
        )
        if colname == "macro_f1":
            for i, k in enumerate(KEYS):
                M[i, i] = W[k]  # diagonal: within-organism CV score from panel C
        im = ax.imshow(np.ma.masked_invalid(M), cmap=SEQ, vmin=0.1, vmax=0.6, aspect="auto")
        for i in range(5):
            for j in range(5):
                if np.isnan(M[i, j]):
                    ax.text(
                        j,
                        i,
                        "within-\norganism\nCV",
                        ha="center",
                        va="center",
                        fontsize=7.5,
                        color=MUTE,
                    )
                    continue
                ax.text(
                    j,
                    i,
                    f"{M[i, j]:.2f}",
                    ha="center",
                    va="center",
                    fontsize=11,
                    color="white" if M[i, j] > 0.42 else INK,
                    fontweight="bold" if i == j else "normal",
                )
        ax.set_xticks(range(5))
        ax.xaxis.tick_top()
        ax.set_xticklabels(
            [NAME[k] for k in KEYS],
            fontsize=9.5,
            color=INK,
            style="italic",
            rotation=25,
            ha="left",
            rotation_mode="anchor",
        )
        ax.set_yticks(range(5))
        ax.set_yticklabels(
            [NAME[k] for k in KEYS] if colname == "macro_f1" else [],
            color=INK,
            fontsize=10,
            style="italic",
        )
        ax.set_ylabel("Trained on" if colname == "macro_f1" else "")
        ax.set_title(t, fontsize=11.5, pad=62, loc="center")
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xticks(np.arange(-0.5, 5), minor=True)
        ax.set_yticks(np.arange(-0.5, 5), minor=True)
        ax.grid(which="minor", color=SURF, lw=2)
        ax.tick_params(which="both", length=0)
    cb = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02)
    cb.set_label("Macro-F1")
    cb.outline.set_visible(False)
    fig.supxlabel(f"Random guessing scores about {X.chance.mean():.2f}", fontsize=10, color=SEC)


def head(fig, letter, title):
    fig.suptitle(
        f"{letter}   {title}", x=0.005, ha="left", fontsize=15, fontweight="bold", color=INK
    )


def save(fig, name):
    fig.savefig(FIG / f"{name}.png")
    plt.close(fig)
    print("wrote", name)


# letter, function, title, figure size, file name
PANELS = [
    (
        "A",
        correlations_vs_null,
        "Pairwise correlations against a degree-preserving null",
        (10.5, 6.2),
        "panel_A_correlations_vs_null",
    ),
    ("B", conservation, "Conservation across species", (9.5, 4.8), "panel_B_conservation"),
    (
        "C",
        classification,
        "Predicting enzyme class within an organism",
        (14, 4.6),
        "panel_C_classification",
    ),
]
SUPP = [
    (conservation_by_pair, (8.2, 6.2), "supp_conservation_by_pair"),
    (transfer, (11.5, 5.2), "supp_transfer"),
]

if __name__ == "__main__":
    fig = plt.figure(figsize=(21, 12.2), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.25, h_pad=0.25)
    top, bottom = fig.subfigures(2, 1, height_ratios=[1.15, 1])
    for sf, (letter, fn, title, _, _) in zip(
        [*top.subfigures(1, 2, width_ratios=[10.5, 10.5]), bottom], PANELS
    ):
        fn(sf)
        head(sf, letter, title)
    save(fig, "figure_composite")
    for letter, fn, title, size, name in PANELS:
        fig = plt.figure(figsize=size, layout="constrained")
        fn(fig)
        head(fig, letter, title)
        save(fig, name)
    for fn, size, name in SUPP:
        fig = plt.figure(figsize=size, layout="constrained")
        fn(fig)
        save(fig, name)
