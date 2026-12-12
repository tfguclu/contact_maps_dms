# `MN5_full_AF2_3_dec` — 64-Domain AF2 `pair_bias` Array on MareNostrum 5

Full-benchmark MareNostrum 5 ACC package mirroring `benchmark_64/mumi/mn5_mumi`:
* **64 Tsuboyama domains** (`inputs/domains.txt`), **WT + Step 3 + Step 4a** (`MIYS990106`, no shuffling).
* **4 × 16 Slurm array** (`#SBATCH --array=0-63%4`, `-A <account> -q acc_ehpc -N 1 -n 80 --gres=gpu:4 --time=10:00:00`): 4 ACC nodes (16× H100) running in parallel across 16 sequential waves.
* **Compile-once-per-domain:** Each of the 4 GPU workers on a node compiles AF2 (`model_1_ptm`) **once** and loops over its ~250 mutants with zero JAX recompilation (~0.9 h median domain, ~2.5 h worst domain `2D1U` at $L=104$; ~16–20 h total wall time across 16 waves).
* **Resumable & GPFS-friendly:** Workers checkpoint atomically (`.tmp` + `os.replace`) every mutant; finished domains verify every worker exit code, exact `(res, mut, step)` key equality, AND non-empty PDB existence for every row before publishing `results/<DMS_id>_pdbs.tar.gz`, `results/<DMS_id>.wt.json`, and `results/<DMS_id>.summary.csv`.
* **Analysis & interpretation notes:**
  * **Shared WT control:** `WT.pdb` is folded once per domain with the **WT sequence** (vs. the pilot's per-mutant `wt_control` with the mutant sequence), so `rmsd_to_wt`, `unreq_flips`, `n_needed`, and `n_newly_sat` include the sequence mutation's own shift.
  * **Target-comparable MJ scores:** `mj_ddg_site` / `mj_ddg_total` subtract the original crystal WT input graph (`wt_cmap`). For Step 4a (which includes `nb_changed` shell terms), compare **`mj_ddg_total`** (not `mj_ddg_site`) against `target_score`.
  * **Duplicate Step 3 / Step 4a rows:** 76% of mutants (`50,186 / 65,887`) have identical Step 3 and Step 4a maps (deduped during GPU compute, written as two rows); collapse duplicates before comparing Step 3 vs. Step 4a.
  * **Numbering & NMR:** Model numbering is 1-based (`0..L-1` in `res`) and differs from original PDB numbering in 37 domains; 44 domains are NMR structures referenced to model 1 (check `results/<DMS_id>.wt.json` for WT fold quality). `data/pdb/` is reference-only (workers read `data/invnet/*.npz`).
* **Zero-install MN5 stack:** Uses MN5's pre-installed `colabfold/1.6.1-conda` (`cuda/12.6`, `jax 0.6.1`) + bundled pure-Python `mn5_pydeps/` (with the `pair_bias` Evoformer hook) + `params/params_model_1_ptm.npz`.

---

## Step-by-Step Commands

### 1. Upload from Mac
```bash
scp /Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/MN5_full_AF2_3_dec.tar.gz \
    isu013253@transfer1.bsc.es:/gpfs/scratch/<account>/
```

### 2. Unpack on `alogin2`
```bash
cd /gpfs/scratch/<account>
tar xzf MN5_full_AF2_3_dec.tar.gz --warning=no-unknown-keyword
cd MN5_full_AF2_3_dec && mkdir -p logs
```

### 3. Run 1-Domain Pilot First (`acc_debug`, 12 mutants of `1TUD`, ~3–5 min)
```bash
sbatch slurm/af2_pilot.slurm
squeue -u $USER
```
Check pilot output:
```bash
tail -n 20 logs/pilot_*.out
head -n 10 results_pilot/SPTN1_CHICK_Tsuboyama_2023_1TUD.summary.csv
```

### 4. Submit Full 4×16 Array (All 64 Domains)
```bash
sbatch slurm/af2_array.slurm
squeue -u $USER
```
Monitor progress (never run `du` on GPFS; use `bsc_quota` and `ls`):
```bash
ls results/*.summary.csv | wc -l          # target: 64
sacct -j <ARRAY_JOBID> --format=JobID%16,State%12,Elapsed,ExitCode -X
```
*(If any domain times out before finishing, simply resubmit `--array=<id>` — it resumes from `work/<DMS_id>/worker_*.csv` automatically.)*

### 5. Copy Results Back to Mac
```bash
# Summaries only (~40–60 MB):
scp -r isu013253@transfer1.bsc.es:/gpfs/scratch/<account>/MN5_full_AF2_3_dec/results/*.summary.csv \
    /Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/MN5_full_AF2_3_dec/results/

# Or full results (summaries + per-domain PDB tarballs):
scp -r isu013253@transfer1.bsc.es:/gpfs/scratch/<account>/MN5_full_AF2_3_dec/results \
    /Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/MN5_full_AF2_3_dec/
```
