# Figures S12–S15. Per-domain whole-protein scores against ΔΔG (AF2; restrained MuMi)

## Reproduce the figure

From the repository root:

```
bash run_all.sh FigureS12_S15_per_domain_grids
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY SRC=af2 STEP=step4a OUT=FigureS12.png python ms_style.py figS12_S15_per_domain_grids.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY SRC=mumi STAGE=min1 STEP=step3 OUT=FigureS13.png python ms_style.py figS12_S15_per_domain_grids.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY SRC=mumi STAGE=min1 STEP=step4a OUT=FigureS14.png python ms_style.py figS12_S15_per_domain_grids.py
MS_RELABEL=relabel.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY SRC=mumi STAGE=min2 STEP=step4a OUT=FigureS15.png python ms_style.py figS12_S15_per_domain_grids.py
```

Output: `figure/FigureS12.png`, `figure/FigureS13.png`, `figure/FigureS14.png`, `figure/FigureS15.png`.

## figure/

| File | Content |
|---|---|
| `figS12_S15_per_domain_grids.py` | one script; `SRC=af2|mumi`, `STEP`, `STAGE` choose the panel set |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `analysis_all64.csv.gz` | restrained MuMi, one row per structure (did, pdb, kind, variant, stage, mj_total, y_exp) | `analysis/cts_analyze.py` |
| `af2/inputs/domains.txt, af2/results/<DMS_id>.summary.csv, <DMS_id>.wt.json` | contact-guided AF2: domain list, per-mutant whole-protein score (`mj_ddg_total`) and the wild-type fold check | `analysis/run_domain_worker.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`cts_analyze.py`, `run_domain_worker.py`
