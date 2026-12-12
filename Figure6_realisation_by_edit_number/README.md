# Figure 6. Realisation across the number of edits

## Reproduce the figure

From the repository root:

```
bash run_all.sh Figure6_realisation_by_edit_number
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_NOROUND='Distinct maps|Distinct edits|ρ = ' MS_OUTNAME=Figure6.png python ms_style.py fig6_realisation_by_edits.py
```

Output: `figure/Figure6.png`.

## figure/

| File | Content |
|---|---|
| `fig6_realisation_by_edits.py` | satisfaction, off-target changes, strain and AF2 confidence against the number of edits |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `analysis_all64.csv.gz` | restrained MuMi, one row per structure (system × condition × stage): edits needed and made, off-target changes, RMSD, local and whole-protein scores, strain (`dE_vs_cage`), persistence after release (columns used by the figure) | `analysis/cts_analyze.py` |
| `step4a_all64.csv.gz` | mutated-position and first-shell fits of all 65,887 mutants (edits to break and form) | `analysis/step4.py` |
| `af2_summary_all64.csv.gz` | contact-guided AF2, one row per mutant and fit: edits needed and satisfied, off-target changes, pLDDT, scores | `analysis/run_domain_worker.py` |
| `af2_mj_shell_all64.csv.gz` | contact-guided AF2 local and whole-protein MJ scores computed from the structures | `analysis/compute_af2_mj_shell.py` |

## analysis/

The scripts that produce `data/` from the pipeline outputs (copies of the scripts in `Pipeline/`, so that this folder can be used on its own). They read the structure archives and full result tables deposited on Zenodo; see the top-level README.

`compute_af2_mj_shell.py`, `cts_analyze.py`, `netlib.py`, `run_domain_worker.py`, `step4.py`
