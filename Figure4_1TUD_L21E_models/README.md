# Figure 4. First-shell edits realised for L21E in the α-spectrin SH3 domain (1TUD)

## Reproduce the figure

From the repository root:

```
bash run_all.sh Figure4_1TUD_L21E_models
```

or from this folder's `figure/`:

```
MS_RELABEL=relabel.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_OUTNAME=Figure4.png python ms_style.py fig4_1tud_overlay.py
```

Output: `figure/Figure4.png`.

The structure panels need PyMOL (`pip install pymol-open-source` or conda `pymol-open-source`); `run_all.sh` skips this figure when PyMOL is not installed. Temporary panel images are written to `figure/_work/`.

## figure/

| File | Content |
|---|---|
| `fig4_1tud_overlay.py` | renders the structures with PyMOL (panels A–B) and draws the pair distances and scores (panels C–D) |
| `ms_style.py` | shared style and runner (see below) |
| `relabel.py` | final wording of the labels |

`ms_style.py` is the shared style and runner: it executes the plotting script, applies the palette, font sizes and number formatting, rewrites labels with `relabel.py` at save time and writes the PNG into this folder. The `MS_*` settings in the command fix the printed width and font sizes used in the article.

## data/

| File | Content | Produced by |
|---|---|---|
| `1TUD_L21E/input_1TUD.pdb` | input structure (crystal 1TUD, cleaned) | Pipeline inputs |
| `1TUD_L21E/af2_WT.pdb, af2_step4a.pdb` | contact-guided AF2: wild-type fold and L21E with first-shell edits | Step 5b (`Pipeline/Step5b_contact_guided_AF2`) |
| `1TUD_L21E/mumi_min1.pdb, mumi_min2.pdb` | restrained MuMi L21E with first-shell edits, under restraint and after release | Step 5c (`Pipeline/Step5c_restrained_MuMi`) |
| `1TUD_L21E/meta.json, step4a_edges.txt` | edits of the first-shell fit (pairs to break and form) and the fitted contact list | `step4.py` |
| `MIYS990106.csv` | Miyazawa–Jernigan contact energies | AAindex3 |
| `invnet/SPTN1_CHICK_Tsuboyama_2023_1TUD.npz` | Cβ distance matrix and sequence of the input structure | `invnet_prep.py` |
