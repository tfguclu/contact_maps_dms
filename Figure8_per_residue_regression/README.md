# Figure 8. Per-domain multivariate linear regression of ΔΔG on per-residue structural-change descriptors

## Reproduce the figure

From the repository root:

```
bash run_all.sh Figure8_per_residue_regression
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_OUTNAME=Figure8.png python ms_style.py fig8_per_residue_regression.py
```

Output: `figure/Figure8.png`.

The per-residue descriptor tables that the regressions read are on Zenodo (`per_residue_descriptors/`).

## figure/

| File | Content |
|---|---|
| `fig8_per_residue_regression.py` | domain-median in-sample r with and without the mutated position, and per-domain r |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `summary_4N_insample_r_only.csv` | domain-median in-sample r and SD for each protocol, mutated position included or excluded | `analysis/fit_linear_regression.py` |
| `per_domain_linear_regression.csv` | in-sample r of every domain, protocol and model | `analysis/fit_linear_regression.py` |
| `summary_linear_regression.csv` | summary of all models, including the position-only reference | `analysis/fit_linear_regression.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`extract_af2_perres.py`, `extract_mumi_cts_perres.py`, `fit_linear_regression.py`
