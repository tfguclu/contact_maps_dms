# Figure 1. Modelling stages and how the two structural methods impose a fitted contact map

## Reproduce the figure

From the repository root:

```
bash run_all.sh Figure1_modelling_stages
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_NOROUND='optimisations|minimisations' MS_OUTNAME=Figure1.png python ms_style.py fig1_methods.py
```

Output: `figure/Figure1.png`.

## figure/

| File | Content |
|---|---|
| `fig1_methods.py` | schematic of the stages, the pair classes, the restraint penalties and the two optimisation routes |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## Values

The figure is a schematic. The run counts in panel D (81,588 AF2 optimisations; 206,506 restrained minimisations) are those of Supplementary Section S4.
