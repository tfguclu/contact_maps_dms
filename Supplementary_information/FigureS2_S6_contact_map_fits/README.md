# Figures S2–S6. Rigid-network and mutated-position fit scores against ΔΔG for each contact-energy table

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS2_S6_contact_map_fits
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY MS_OUTNAME=FigureS2.png python ms_style.py figS2_mj_fits.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY TABLE=BETM990101 OUT=FigureS3.png python ms_style.py figS3_S6_other_tables.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY TABLE=RRCE20 OUT=FigureS4.png python ms_style.py figS3_S6_other_tables.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY TABLE=ZK_published OUT=FigureS5.png python ms_style.py figS3_S6_other_tables.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY TABLE=FIT64_zeroprior OUT=FigureS6.png S2LAB='Step 2, fitted matrix on rigid network' python ms_style.py figS3_S6_other_tables.py
```

Output: `figure/FigureS2.png`, `figure/FigureS3.png`, `figure/FigureS4.png`, `figure/FigureS5.png`, `figure/FigureS6.png`.

## figure/

| File | Content |
|---|---|
| `figS2_mj_fits.py` | Figure S2 (MJ) |
| `figS3_S6_other_tables.py` | Figures S3–S6 (BT, RRCE20, Zhang–Kim, fitted matrix; table chosen with `TABLE`) |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `step3_MIYS990106.csv.gz` | one row per mutant: measured ΔΔG (`y`), rigid-network score (`s2`), fitted score (`s3`), edits and spring cost, MJ table | `analysis/step3.py` (MJ) |
| `step3_BETM990101.csv.gz, step3_RRCE20.csv.gz, step3_ZK_published.csv.gz, step3_FIT64_zeroprior.csv.gz` | the same for the other four tables | `analysis/step3.py BETM990101` etc.; the fitted matrix from `analysis/fitmat.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`fitmat.py`, `invnet_prep.py`, `netlib.py`, `netmj.py`, `step3.py`
