# Figure 3. Agreement with the measured ΔΔG by stage, and the composition of the whole-protein score

## Reproduce the figure

From the repository root:

```
bash run_all.sh Figure3_agreement_by_stage
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_FAMMAP=BLUE=GREY,ROSE=K,SAGE=K MS_ROUND=1 MS_NOROUND='n = 65,887' MS_OUTNAME=Figure3.png python ms_style.py fig3_stage_summary.py
```

Output: `figure/Figure3.png`.

## figure/

| File | Content |
|---|---|
| `fig3_stage_summary.py` | per-stage domain-median Pearson r (± SD across domains) and the local / remainder decomposition |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## Values

The values are written into the script (`ROWS`): Steps 1–4 from the contact-map fits (Supplementary Section S2), Steps 5a–5c from Table S5 (`data/TableS5.csv`).

## data/

| File | Content | Produced by |
|---|---|---|
| `TableS5.csv` | Supplementary Table S5 (3D realisation across the 64 domains), the source of the Step 5a–5c values | copy of `Supplementary_information/Tables_S1_S15/TableS5.csv` |
