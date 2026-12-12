# Figures S8–S9. Stiffness ramp in the 72-mutant control set, under restraint (S8) and after release (S9)

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS8_S9_stiffness_ramp
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=ROSE=K,LAVENDER=GREY2 STAGE=min1 OUT=FigureS8.png python ms_style.py figS8_S9_stiffness_ramp.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=ROSE=K,LAVENDER=GREY2 STAGE=min2 OUT=FigureS9.png python ms_style.py figS8_S9_stiffness_ramp.py
```

Output: `figure/FigureS8.png`, `figure/FigureS9.png`.

## figure/

| File | Content |
|---|---|
| `figS8_S9_stiffness_ramp.py` | one script, stage chosen with `STAGE=min1|min2` |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `analysis_72mutant_ramp.csv` | restrained MuMi on the 72-mutant set: every condition (free, WT-map, real and shuffled edits), stiffness and stage | `analysis/cts_analyze.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`cts_analyze.py`
