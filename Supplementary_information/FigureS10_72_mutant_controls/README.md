# Figure S10. The 72-mutant control set: AF2 and restrained MuMi against a common input structure

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS10_72_mutant_controls
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_OUTNAME=FigureS10.png python ms_style.py figS10_72_mutant_controls.py
```

Output: `figure/FigureS10.png`.

## figure/

| File | Content |
|---|---|
| `figS10_72_mutant_controls.py` | RMSD, off-target changes, strain and pLDDT of the 72 mutants |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `common72_rmsd_offtarget.csv` | per mutant: Cα RMSD from the input and off-target contact changes for both methods, strain and pLDDT | `analysis/common72_from_structures.py` (reads the structure archives deposited on Zenodo) |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`__pycache__`, `common72_from_structures.py`, `cts_analyze.py`
