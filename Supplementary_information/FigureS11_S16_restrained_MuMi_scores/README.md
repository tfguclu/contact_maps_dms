# Figures S11 and S16. Local (S11) and whole-protein (S16) scores of restrained MuMi against ΔΔG

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS11_S16_restrained_MuMi_scores
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=ROSE=K,SAGE=GREY,LAVENDER=GREY,BLUE=GREY MS_OUTNAME=FigureS11.png python ms_style.py figS11_local_scores.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=ROSE=K,SAGE=GREY,LAVENDER=GREY,BLUE=GREY MS_OUTNAME=FigureS16.png python ms_style.py figS16_whole_protein_scores.py
```

Output: `figure/FigureS11.png`, `figure/FigureS16.png`.

## figure/

| File | Content |
|---|---|
| `figS11_local_scores.py` | Figure S11 |
| `figS16_whole_protein_scores.py` | Figure S16 |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `analysis_all64.csv.gz` | restrained MuMi, one row per structure; columns did, kind, variant (free, cage = WT-map control, step3 = mutated-position, step4a = first-shell), stage (min1 = under restraint, min2 = after release), mj_shell (local score), mj_total (whole-protein score), y_exp | `analysis/cts_analyze.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`cts_analyze.py`
