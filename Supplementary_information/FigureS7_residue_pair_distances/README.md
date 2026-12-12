# Figure S7. Distances between residue pairs in the 64 reference structures

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS7_residue_pair_distances
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_OUTNAME=FigureS7.png python ms_style.py figS7_pair_distances.py
```

Output: `figure/FigureS7.png`.

## figure/

| File | Content |
|---|---|
| `figS7_pair_distances.py` | pair density and cumulative neighbour count of Cβ pairs |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `rdf_cb.csv` | pair density ρ(r) per residue and cumulative count n(r) for minimum separations of 2, 3 and 5 | `analysis/rdf_cb.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`rdf_cb.py`
