# Figure 2. Fitting a contact map for L21S in the α-spectrin SH3 domain (1TUD)

## Reproduce the figure

From the repository root:

```
bash run_all.sh Figure2_worked_example_1TUD_L21S
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_FAMMAP=ROSE=K,SAGE=GREY MS_OUTNAME=Figure2.png python ms_style.py fig2_model_example.py
```

Output: `figure/Figure2.png`.

## figure/

| File | Content |
|---|---|
| `fig2_model_example.py` | the wild-type network around Leu21, the substitution and the mutated-position and first-shell fits |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## Values

The contact energies, distances and edits of this one mutant are written into the script. They are the MJ energies (RT units) of the Leu21 contacts and the output of the mutated-position and first-shell fits for 1TUD L21S (`Pipeline/Step1_4_contact_map_fits/fold/step3.py`, `step4.py`).
