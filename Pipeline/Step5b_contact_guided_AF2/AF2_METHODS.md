# AF2 Contact-Map-to-Structure Methods & Summary

Self-contained record of the working AlphaFold2 (ColabDesign) contact-map-to-structure methods tested in `contact_to_structure/` before transitioning to physics-based restrained minimization (NAMD / OpenMM).

---

## 1. Proteins & Contact Maps

* **Main test domains (4 X-ray single-chain domains, `opt_set/manifest.csv`):**
  * `1TUD` (SH3, all-$\beta$, $N = 60$)
  * `1ORC` (Cro DNA-binding, $\alpha+\beta$, $N = 64$)
  * `1R69` (434 repressor, all-$\alpha$, $N = 63$)
  * `1TG0` (SH3, all-$\beta$, $N = 66$)
* **Contact definition:** Binary $C_\beta$–$C_\beta$ ($C_\alpha$ for Gly) contacts with $d \le 6.7\text{ \AA}$ and sequence separation $|i - j| \ge 2$, using Miyazawa–Jernigan energies (`MIYS990106`, $RT = 0.593\text{ kcal/mol}$).
* **Pilot set:** 12 mutants (1 per protein × 3 categories: `step3_reached`, `step4a_reached`, `step4b_reached`), each with 6 contact maps: `step3`, `step4a`, `step4b` (from experimental $\Delta\Delta G$) and `step3_shuf`, `step4a_shuf`, `step4b_shuf` (from permuted $\Delta\Delta G$ within each domain).
* **Scope decision (going forward):** Skip Step 4b in AF2 runs—because Step 4b (`12 Å` shell) is effectively unconstrained and indistinguishable from shuffles already at the network level, run AF2 (`exp3_pair_bias`) on **Step 3 and Step 4a only** (`--only-steps step3 step4a step3_shuf step4a_shuf`).

---

## 2. Method A — WT Binary Contact Map → 3D Structure (`fold_contact_map.py`)

* **Model:** AlphaFold2 `model_1_ptm` via `ColabDesign 1.1.3` (`protocol="hallucination"`, `use_templates=True`, single sequence / no MSA, `dropout=False`, `num_recycles=3`, `seed=0`).
* **Input construction (`--mode graph_dist`):**
  1. Build a weighted graph from backbone adjacency ($d_{i,i+1} = 3.8\text{ \AA}$) and binary contacts ($d_{ij} = 5.8\text{ \AA}$ for $A_{ij} = 1$).
  2. Compute all-pairs shortest-path distances, project into 3D via classical MDS to obtain Euclidean-consistent non-contact distances, and bin into AF2's 39-bin template distogram (`3.25–50.75 Å`, step `1.25 Å`), assigning uniform probability over bins 1–2 (`[4.50, 7.00 Å)`) for $A_{ij} = 1$.
  3. Mask template sequence and sidechains (`rm_template_seq=True`, `rm_template_sc=True`; unit vectors zeroed).
* **WT Gate Results (pass criterion: $C_\alpha$-RMSD $\le 2.0\text{ \AA}$, pLDDT $\ge 0.80$):**

| PDB | Length | $C_\alpha$-RMSD to Crystal | pLDDT | Contact Sat ($\le 6.7\text{ \AA}$) |
| :--- | ---: | ---: | ---: | ---: |
| `1R69` | 63 | 0.56 Å | 0.913 | 0.98 |
| `1TG0` | 66 | 0.64 Å | 0.900 | 0.91 |
| `1TUD` | 60 | 0.80 Å | 0.923 | 0.95 |
| `1ORC` | 64 | 1.46 Å | 0.889 | 0.91 |

*(Baseline single-sequence `no_contact` on `1TUD` gives `8.29 Å` RMSD, confirming folding is driven by the contact map rather than sequence memorization.)*

---

## 3. Method B — Mutated Contact Map → 3D Structure via Evoformer `pair_bias` (`mn5_exp4/run_exp4.py --exp exp3_pair_bias`)

Template-track methods (hard one-hot `template_dgram`, crystal template coordinates, and gradient optimization of `template_dgram` across 5 hyperparameter settings and 10×–100× edit weights) realized only **0–11%** of newly required contact edits. The working AF2 method instead optimizes an additive bias directly on AF2's internal pair representation (following the inference-time pair-bias steering principle of Mirabello et al., *resTrain*):

* **Architecture hook (`mn5_exp4/mn5_pydeps/colabdesign/af/alphafold/model/modules.py`):**
  * Right after `TemplateEmbedding` and before the Extra MSA Stack / 48-block Evoformer:
    $$\text{pair\_activations} \leftarrow \text{pair\_activations} + \text{template\_pair\_representation} + \text{pair\_bias}$$
  * `pair_bias` is a learnable symmetric tensor of shape $(L, L, 128)$, initialized to `0`. AF2 weights (`model_1_ptm`) and mutant sequence remain frozen.
* **Control:** For every mutant, a `wt_control` structure is generated first using the same mutant sequence and the WT contact map, isolating contact-map edits from the amino acid substitution.
* **Loss function (flat-bottom $C_\beta$–$C_\beta$ restraints on `final_atom_positions`):**
  * Kept WT contacts ($A_{\text{wt}}=1, A_{\text{mut}}=1$): $w_{\text{keep}} = 4.0$, $\text{ReLU}(d - 6.7)^2$
  * Unedited near-cutoff non-contacts ($A_{\text{wt}}=0, A_{\text{mut}}=0, d_{\text{WT}} \le 9.5\text{ \AA}$): $w_{\text{absent}} = 8.0$, $\text{ReLU}(7.0 - d)^2$
  * Newly formed edits ($A_{\text{wt}}=0, A_{\text{mut}}=1$): $w_{\text{form}} = 12.0$, $\text{ReLU}(d - 6.2)^2$
  * Broken edits ($A_{\text{wt}}=1, A_{\text{mut}}=0$): $w_{\text{break}} = 12.0$, $\text{ReLU}(7.4 - d)^2$
  * Confidence & regularization: $1.0 \cdot (1 - \overline{\text{pLDDT}}) + 0.05 \cdot \overline{\text{pair\_bias}^2}$
* **Optimization:** Adam (`lr = 0.05`, `clip_by_global_norm(1.0)`), `60` steps through `num_recycles = 3` (`dropout = False`, `seed = 0`), keeping the lowest-loss `pair_bias`, followed by a final deterministic 3-recycle evaluation pass (`eval_recycles = 3`).

---

## 4. Summary of Results Across All Tested AF2 Variants (12 Pilot Mutants × 6 Maps)

| Method | Real / Shuf Newly Sat | Med. Unreq. Flips | Med. RMSD to Control | Real MJ MAE (site / total) *(Step 2 = 1.18)* |
| :--- | :---: | :---: | :---: | :---: |
| Hard 1-hot template (`exp1a` / `exp1b`) | 0.0–0.4% / 1.1% | 0 / 0 | 0.01 / 0.01 Å | `1.16–1.21 / 1.16–1.24` |
| `template_dgram` opt (`s60_lr0.25_r3`, `exp2`) | 5.9–7.1% / 9.1–11.5% | 7.0 / 7.0 | 0.24–0.37 Å | `1.21 / 1.56` |
| 32-seed dropout ensemble (`exp4_dropout`) | 10.8% / 4.2% | 2.0 / 2.0 | 0.19 / 0.14 Å | `1.20 / 1.42` |
| **Evoformer `pair_bias` (`exp3_pair_bias`)** | **94.0% / 94.6%** | **23.5 / 18.0** | **1.14 / 0.69 Å** | **`0.85 / 1.81`** |

* **`exp3_pair_bias` by step (real):** Step 3: `86.8%` (`RMSD 1.72 Å`, `38` unreq. flips); Step 4a: `97.7%` (`RMSD 1.42 Å`, `36.5` unreq. flips); Step 4b: `100.0%` (`RMSD 0.96 Å`, `15` unreq. flips).
* **Main findings:**
  1. Only direct Evoformer `pair_bias` optimization realizes the mutated contact maps in 3D (`87–100%`).
  2. Realizing sparse binary edits in a tightly packed 3D fold induces `15–38` unrequested collateral contact flips, preventing recovery of the whole-protein $C_\beta$/MJ energy (`MAE 1.81 kcal/mol`).
  3. Real maps are not realized more easily or at lower deformation than shuffled maps (`94.0%` vs `94.6%`), consistent with the energy-level shuffle control.

---

## 5. Compute Environment

* **Local (macOS arm64):** `contact_to_structure/env/bin/python` (Python 3.11, `colabdesign 1.1.3`, `jax 0.10.2` CPU).
* **MareNostrum 5 ACC (4× H100):** `contact_to_structure/mn5_exp4/exp4.slurm` — loads `bsc/1.0`, `openmpi/4.1.5-gcc`, `cuda/12.6`, `colabfold/1.6.1-conda` (explicit `colabfold161/bin/python`, bundled `nvidia/*/lib` prepended to `LD_LIBRARY_PATH`, no `cudnn` module, no `--xla_gpu_deterministic_ops=true`) + pure-Python `mn5_pydeps/` (~2 min/mutant/H100; 60 tasks finished in 23 min on `acc_debug`).

**Key files:**
* [`fold_contact_map.py`](file:///Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/fold_contact_map.py)
* [`opt_contact_map.py`](file:///Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/opt_contact_map.py)
* [`mn5_exp4/run_exp4.py`](file:///Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/mn5_exp4/run_exp4.py) & [`mn5_exp4/exp4.slurm`](file:///Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/mn5_exp4/exp4.slurm)
* [`opt_set/exp4_summary.csv`](file:///Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/opt_set/exp4_summary.csv) & [`opt_set/runs_exp4/`](file:///Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/opt_set/runs_exp4)
