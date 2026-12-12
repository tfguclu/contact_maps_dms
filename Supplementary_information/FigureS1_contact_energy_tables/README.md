# Figure S1. The five contact-energy tables across the fitting stages

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS1_contact_energy_tables
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_OUTNAME=FigureS1.png python ms_style.py figS1_contact_tables.py
```

Output: `figure/FigureS1.png`.

## figure/

| File | Content |
|---|---|
| `figS1_contact_tables.py` | rigid-network correlations, fit correlations, reach and spring cost for MJ, BT, RRCE20, ZK and the fitted matrix |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## Values

The values are written into the script; they come from the fits summarised in Table S3B (`data/TableS3B.csv`) and Section S2.

## data/

| File | Content | Produced by |
|---|---|---|
| `TableS3B.csv` | Supplementary Table S3B (results of the contact-map fits for each table) | copy of `Tables_S1_S15/TableS3B.csv` |
