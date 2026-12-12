# Figures S18–S31 (Supporting Information 2). Per-domain fits of the per-residue regressions

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS18_S31_per_residue_regression_grids
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY python ms_style.py figS18_S31_regression_grids.py
```

Output: `figure/FigureS18.png … FigureS31.png`.

Drawing the 14 grids takes several minutes.

## figure/

| File | Content |
|---|---|
| `figS18_S31_regression_grids.py` | all 14 grids; `ONLY=18,19` draws a subset |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `predictions_<dataset>_<all|nosite>.csv.gz` | per mutant: domain, measured ΔΔG (`y`) and in-sample fitted value (`pred_insample`), for the seven protocols (free_mumi = unrestrained MuMi; af2_step3/step4a; mumi_min1/min2 × step3/step4a), mutated position included (`all`) or excluded (`nosite`) | `analysis/fit_linear_regression.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`extract_af2_perres.py`, `extract_mumi_cts_perres.py`, `fit_linear_regression.py`
