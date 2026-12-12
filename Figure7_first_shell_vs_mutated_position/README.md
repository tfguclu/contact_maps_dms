# Figure 7. Mutated-position against first-shell edits for the ~15,700 mutants whose edits differ

## Reproduce the figure

From the repository root:

```
bash run_all.sh Figure7_first_shell_vs_mutated_position
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=K MS_ROUND=1 MS_OUTNAME=Figure7.png python ms_style.py fig7_first_shell_vs_mutated_position.py
```

Output: `figure/Figure7.png`.

## figure/

| File | Content |
|---|---|
| `fig7_first_shell_vs_mutated_position.py` | paired comparison of the two fits in both methods |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## Values

The values are written into the script; they are those of Table S7 (`data/TableS7.csv`).

## data/

| File | Content | Produced by |
|---|---|---|
| `TableS7.csv` | Supplementary Table S7, the source of the values in the figure | copy of `Supplementary_information/Tables_S1_S15/TableS7.csv` |
