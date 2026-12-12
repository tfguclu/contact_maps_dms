# Figure 5. Agreement of 3D models with measured ΔΔG across 64 domains

## Reproduce the figure

From the repository root:

```
bash run_all.sh Figure5_3D_agreement_summary
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_OUTNAME=Figure5.png python ms_style.py fig5_3d_summary.py
```

Output: `figure/Figure5.png`.

## figure/

| File | Content |
|---|---|
| `fig5_3d_summary.py` | per-domain correlations, MAE, agreement within 0.1 kcal/mol, edit satisfaction, RMSD and strain |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## Values

The values are written into the script; they are those of Table S5 (`data/TableS5.csv`).

## data/

| File | Content | Produced by |
|---|---|---|
| `TableS5.csv` | Supplementary Table S5, the source of every value in the figure | copy of `Supplementary_information/Tables_S1_S15/TableS5.csv` |
