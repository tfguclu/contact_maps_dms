# Figure S17. Per-domain Pearson r for unrestrained and restrained MuMi

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS17_unrestrained_vs_restrained
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=GREY MS_OUTNAME=FigureS17.png python ms_style.py figS17_unrestrained_vs_restrained.py
```

Output: `figure/FigureS17.png`.

## figure/

| File | Content |
|---|---|
| `figS17_unrestrained_vs_restrained.py` | per-domain whole-protein r: unrestrained MuMi, restrained MuMi under restraint and after release, rigid network |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `net_mj_pearson_per_domain.csv` | unrestrained MuMi: per-domain r of the crystal, minimised-WT, mutated-position and whole-protein scores | `analysis/fig11_function_fold_v82.py` |
| `analysis_all64.csv.gz` | restrained MuMi whole-protein scores (did, kind, variant, stage, mj_total, y_exp) | `analysis/cts_analyze.py` |
| `step3_MIYS990106.csv.gz` | rigid-network score `s2` and ΔΔG `y` per mutant | `analysis/step3.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`cts_analyze.py`, `fig11_function_fold_v82.py`, `netlib.py`, `step3.py`
