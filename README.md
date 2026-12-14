# BMI 206 individual project: are the centrality measures of a metabolic network distinct?

Extends Kim, Ashlock & Yoon (2019), *Identification of critical connectors in the directed reaction-centric
graphs of microbial metabolic networks*, BMC Bioinformatics 20:328 (PMID 31195955).

- `report/report.md` (and `report.pdf`): the written report.
- `report/Centrality in metabolic networks.pptx.pdf`: the slides.
- `analysis/`: the code. Every figure in the slides and the report is produced by it.

## Reproduce

```
uv venv .venv --python 3.12
uv pip install --python .venv/bin/python -r requirements.txt
./run_all.sh                      # about 10 minutes; writes results/ and figures/
```

(`python -m venv .venv && .venv/bin/pip install -r requirements.txt` works too.) Every random step is seeded
(seed 206), so a rerun gives the same numbers.

| Step | Script | Writes | Used in |
|---|---|---|---|
| 1 | `01_centralities.py` | `results/centralities.csv`, `network_summary.csv` | everything; asserts the paper's toy example (Table 2) |
| 2 | `02_correlations.py` | `results/spearman_main_pairs.csv` | panel A |
| 3 | `03_conservation.py` | `results/conservation_pairs.csv` | panel B, conservation by organism pair |
| 4 | `04_classify.py` | `results/classification_within.csv`, `_folds.csv`, `_comparisons.csv` | panel C |
| 5 | `05_transfer.py` | `results/classification_transfer.csv` | transfer heat map |
| 6 | `06_figures.py` | `figures/*.png` | |

`lib.py` holds the loaders and the centrality definitions; `clf_common.py` the shared classifier pieces.

## Figures

| File | Slide |
|---|---|
| `figures/figure_composite.png` | 4 (the proposed manuscript figure; also the figure in the report) |
| `figures/panel_A_correlations_vs_null.png` | 5 |
| `figures/panel_B_conservation.png` | 6 |
| `figures/supp_conservation_by_pair.png` | 7 |
| `figures/panel_C_classification.png` | 8 |
| `figures/supp_transfer.png` | 9 |

## Data

- `data/supplement_matrices.npz`: the five reaction-centric adjacency matrices from Additional file 2 of the
  paper, with reaction ids (`A[i, j] = 1` is an arc from reaction `i` to reaction `j`).
- `data/bigg/*.json.gz`: the five BiGG models (iJO1366, iYO844, iAF987, iYL1228, iMM904), used only for the
  Enzyme Commission annotation of each reaction.
