# `full_mumi_k200` — Full 64-Domain Constrained MuMi Run (`K_EDIT = 200`, No Shuffles)

Self-contained MareNostrum 5 (MN5 ACC) execution package that applies the `contact_to_structure_mumi` constrained-minimization protocol directly at `K_EDIT = 200` (no `10 -> 50 -> 200` ramp, no shuffled controls) to **all 64 Tsuboyama domains** (**65,887 measured single mutants + 64 WT = 65,951 systems**).

It **reuses the existing pre-built solvated boxes** (`<DMS_id>.build.tar.gz`) from `benchmark_64/mumi/mn5_mumi/built/`, so **no local VMD rebuild** and **no 30 GB re-upload** are needed when `mn5_mumi/built/` is already on MN5.

---

## 1. Protocol Summary

Identical force field (CHARMM36, 12 Å cutoff, 10 Å switching, PME) and restraint geometry to the 6-domain `contact_to_structure_mumi` run, simplified to direct `K_EDIT = 200` without shuffles:

| Stage | Steps | Restraints | Purpose |
|---|---:|---|---|
| `min0` | `2,000` | Protein fixed (`fixedAtoms on`) | Solvent + ion relaxation around the mutated side chain (shared across all variants of a mutant) |
| `min1` | `10,000` | Backbone harmonic `K_BB = 1.0` + Colvars $C_\beta$–$C_\beta$ walls (`K_EDIT = 200`, `K_KEEP = 2`) | Enforce target contact map |
| `min2` | `5,000` | Colvars **off**, backbone harmonic `BB_RELEASE = 0.1` | Persistence / relaxation test |
| `GBIS SP` | `0` | Protein-only implicit solvent (`GBIS on`, `0.15 M` salt) | Single-point energy after `min1` and after `min2` |

Flat-bottom Colvars wall definitions (same as 6-domain run):
- **Form** (crystal `0 -> 1`): `upperWalls 6.5`, `upperWallConstant 200`
- **Break** (crystal `1 -> 0`): `lowerWalls 7.2`, `lowerWallConstant 200`
- **Keep** (crystal `1 -> 1`): `upperWalls 6.7`, `upperWallConstant 2`
- **Absent** (crystal `0 -> 0` with crystal $d \le 9.5\text{ \AA}$): `lowerWalls 6.7`, `lowerWallConstant 2`

### Variants & Automatic Exact Deduplication

Contact maps for `step3` and `step4a` are reconstructed on the fly directly from `inputs/step4a/<DMS_id>.csv` (`broken`, `formed`, `broken4`, `formed4`, `nb_changed`) + `inputs/invnet/<DMS_id>.npz`, verified to match the stored MJ energies across all 65,887 mutants to machine precision ($< 10^{-14}$).

`cts_restraints.py` compares the exact target matrices and writes `plan.tsv` (`variant`, `action`, `source`) so duplicate NAMD minimizations are never run twice:

| System group | Systems | `free` | `cage` | `step3` | `step4a` | Actual NAMD runs |
|---|---:|---|---|---|---|---:|
| WT (`protein_wt`) | 64 | run | run | — | — | 128 |
| Zero-edit in both (`step3 == step4a == cage`) | 6,965 (10.6%) | run | run | copy `cage` | copy `cage` | 13,930 |
| Zero-edit `step3`, distinct `step4a` | 19 (0.03%) | run | run | copy `cage` | run | 57 |
| Non-zero `step3 == step4a` | 43,221 (65.6%) | run | run | run | copy `step3` | 129,663 |
| Non-zero distinct `step4a != step3` | 15,682 (23.8%) | run | run | run | run | 62,728 |
| **Total** | **65,951** | | | | | **206,506** (saves 57,170 runs vs 263,676 logical rows) |

---

## 2. Folder Layout

```text
full_mumi_k200/ (~24 MB before built/)
├── inputs/
│   ├── domains.txt          # 64 DMS IDs (array index 0..63)
│   ├── pilot_domains.txt    # SPTN1_CHICK_Tsuboyama_2023_1TUD
│   ├── MIYS990106.csv       # Miyazawa-Jernigan contact potential
│   ├── invnet/*.npz         # 64 WT contact graphs & Cbeta coordinates
│   ├── pdb/*.pdb            # 64 WT PDBs
│   └── step4a/*.csv         # 64 mutant tables (65,887 mutants)
├── toppar/                  # CHARMM36 (July 2019) + toppar_water_ions_namd.str
├── scripts/
│   ├── cts_restraints.py    # builds fixed.pdb, bb.pdb, colvars.in, restraints.summary, plan.tsv
│   ├── cts_config.py        # writes min0/min1/min2 NAMD configs
│   ├── cts_extract.py       # extracts protein-only PDB from NAMD .coor
│   ├── cts_energy.py        # writes/parses protein-only GBIS single-point energy & min summary
│   ├── cts_analyze.py       # per-domain (--only DMS_ID) or full 64-domain merged analysis CSV
│   ├── run_system.sh        # runs 1 system (min0 + planned variants), cleans large files on ok
│   └── run_domain.sh        # runs 1 domain on 1 MN5 ACC node (8 workers), archives & cleans work/
└── slurm/
    ├── cts_pilot.slurm      # acc_debug pilot (16 systems of 1TUD, ~5-10 min)
    └── cts_array.slurm      # acc_ehpc full 64-domain array (--array=0-63, 24h/domain)
```

---

## 3. Running on MareNostrum 5 (MN5 ACC)

### Step A — Pack & upload `full_mumi_k200` (~6 MB compressed)

From your Mac:

```bash
cd /Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/contact_to_structure_mumi
COPYFILE_DISABLE=1 tar czf full_mumi_k200.tar.gz full_mumi_k200
scp full_mumi_k200.tar.gz isu013253@transfer1.bsc.es:/gpfs/scratch/<account>/
```

On MN5 (`ssh isu013253@alogin2.bsc.es`):

```bash
cd /gpfs/scratch/<account>
tar xzf full_mumi_k200.tar.gz
cd /gpfs/scratch/<account>/full_mumi_k200
mkdir -p logs

# Point built/ to your existing mn5_mumi/built/ directory (zero re-upload / zero VMD rebuild):
BUILT_DIR=$(dirname "$(find /gpfs/projects/<account> /gpfs/scratch/<account> -maxdepth 4 -name 'SPTN1_CHICK_Tsuboyama_2023_1TUD.build.tar.gz' -print -quit)")
ln -s "$BUILT_DIR" built
ls built/*.build.tar.gz | wc -l   # should print 64
```

*(Alternatively, instead of symlinking, pass `BUILT=/gpfs/projects/<account>/<PATH_TO>/mn5_mumi/built` when submitting `sbatch`.)*

### Step B — Run the quick pilot on `acc_debug` (~5–10 min)

```bash
sbatch slurm/cts_pilot.slurm
```

Check pilot output (`work_pilot/` is kept for inspection):

```bash
squeue -u $USER
tail -n 30 logs/cts200_pilot_*.out
head -n 10 results_pilot/SPTN1_CHICK_Tsuboyama_2023_1TUD.analysis.csv
awk -F'\t' 'NR>1{c[$4]++} END{for(k in c) print k, c[k]}' results_pilot/SPTN1_CHICK_Tsuboyama_2023_1TUD.status.tsv
```

### Step C — Launch the full 64-domain array on `acc_ehpc`

Once the pilot shows 100% `ok` and sensible energies/contacts:

```bash
sbatch slurm/cts_array.slurm
```

Estimated wall time: ~`4–6 h` per domain on 1 ACC node (`8` workers × `10` cores, `2` per H100); `--time=24:00:00` provides a large safety margin and `--array=0-63%8` runs 8 domains concurrently (~`32–48 h` wall clock total).

### Step D — Monitoring & Resuming (GPFS-safe)

```bash
# Completed domains (out of 64):
ls results/*.analysis.csv 2>/dev/null | wc -l

# Queue & accounting:
squeue -u $USER
sacct -j <JOBID> --format=JobID,State,Elapsed,ExitCode -X

# Quota & inode check (NEVER run `du` on GPFS):
bsc_quota
```

Because `run_system.sh` writes `done.flag` per completed system and `run_domain.sh` skips any domain already having `.status.tsv`, `.structures.tar.gz`, and `.analysis.csv`, **any interrupted or timed-out array task can be resumed cleanly** by re-submitting just its index:

```bash
sbatch --array=<TASK_ID> slurm/cts_array.slurm
```

### Step E — Merge all 64 domains & download results

Each finished domain writes exactly **3 files** into `results/` (192 files total across all 64 domains; `work/<DMS_id>` is automatically removed when 100% `ok`):
1. `results/<DMS_id>.status.tsv` — NAMD convergence + GBIS single-point energy terms
2. `results/<DMS_id>.analysis.csv` — full structural + contact + `mj_site`/`mj_shell`/`mj_total` + `dE_vs_cage`/`dE_vs_free` table
3. `results/<DMS_id>.structures.tar.gz` — extracted `min1_protein.pdb`, `min2_protein.pdb`, and `restraints.summary`

Combine all 64 per-domain CSVs into one file (on MN5 or after copying `results/*.analysis.csv` to Mac):

```bash
# Fast merge of per-domain analysis CSVs:
head -n 1 results/SPTN1_CHICK_Tsuboyama_2023_1TUD.analysis.csv > results/analysis_all64.csv
for f in results/*.analysis.csv; do
  [ "$(basename "$f")" = "analysis_all64.csv" ] && continue
  tail -n +2 "$f" >> results/analysis_all64.csv
done
```
