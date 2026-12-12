# MuMi on the 64 Tsuboyama domains — MareNostrum 5 submission

Runs the MuMi scheme (github.com/midstlab/MuMi_scheme, commit 52458f4) on every measured single substitution of the
64 test domains: 65,887 mutants + 64 wild-type references = 65,951 systems.

## What runs, step by step

| Scheme step (notebook / file) | Here | Same as the scheme |
| --- | --- | --- |
| Cell 5: delete the target residue's side chain, rename it (ProDy) | `scripts/mumi_mutate.py` | yes; plain Python, no ProDy |
| `autopsf_batch.tcl`: autopsf (CHARMM36) -> solvate 10 A -> autoionize 0.15 M KCl | `scripts/mumi_build.tcl` | yes; reads a list of system folders |
| Cell 9 `config_gen`: NAMD config, 12 A cutoff, PME, 10,000-step minimization | `scripts/mumi_config.py` | yes; adds `binaryoutput no` and absolute parameter paths |
| Cell 11: job list, `namd2 +p64` | `scripts/run_system.sh` + `scripts/run_domain.sh` | parallel per node instead of one serial list |
| Cell 13 `lf_extract`: protein from the last frame | `scripts/mumi_extract.py` | yes; reads the final coordinates (`.coor`) instead of the DCD |

Changes and additions, none of which alter the minimization:

- **Wild type included.** `protein_wt` goes through the identical pipeline, so every mutant has a reference.
- **Measured substitutions only** (`inputs/mutations/*.tsv`). `mumi_mutate.py --all19` reproduces the scheme's every-residue x 19 set.
- **One folder per system**, so parallel VMD and NAMD processes never share temporary files.
- **Protein-only energy readout** (`scripts/mumi_energy.py`). After minimization, a single-point CHARMM36 + GBIS energy of the minimized protein (bond, angle, dihedral, improper, electrostatic, vdW). Explicit-solvent totals are not comparable between mutants because each system has a different number of waters.
- **No ProDy.** The cluster needs only Python 3 (standard library), VMD and NAMD.

## Inputs

- `inputs/pdb/<DMS_id>.pdb`: the structure used throughout the paper. First model, chain as used, heavy atoms only, MSE read as MET, residues renumbered 1..N (residue number = `pos` + 1).
- `inputs/mutations/<DMS_id>.tsv`: resnum, wt, mut (3-letter), pos, wt1, mut1. Every wild-type residue was checked against the structure.
- `inputs/mutations/<DMS_id>.numbering.tsv`: map back to the original PDB numbering and insertion codes.
- `inputs/domains.txt`: array order for the full run. `inputs/pilot_domains.txt`: 1E0L and 2RRU.
- `toppar/`: `top_all36_prot.rtf` and `top_all36_lipid.rtf` from the scheme repository, plus `par_all36_carb.prm`, `par_all36_cgenff.prm`, `par_all36_lipid.prm`, `par_all36_na.prm`, `par_all36_prot.prm` and `toppar_water_ions.str` from the MacKerell lab's `toppar_c36_jul19.tgz`. The scheme's two topology files are byte-identical to that release, so topology and parameters match. Later releases ship only the CHARMM36m protein parameters (`par_all36m_prot.prm`).

## Setup on MareNostrum 5 (ACC partition)

The SLURM scripts are filled for the ACC partition: `-q acc_ehpc -A <account>`, one node (80 cores, 4 H100) per job, and
`module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda`.

1. Copy this folder to your project or scratch space.
2. CHARMM36 parameters are already in `toppar/` (July 2019 release, see Inputs); nothing to add.
3. **The build runs on the Mac.** VMD does not run on MareNostrum 5, so steps 1-2 run locally with `vmd2` (see Run), and each domain is uploaded as `built/<DMS_id>.build.tar.gz`. Each array task unpacks its own domain into `work/` (`SKIP_BUILD=1`, set in both SLURM scripts).

**How NAMD runs.** The NAMD3 CUDA build runs in GPU-offload mode, not GPU-resident, because minimization is not supported in GPU-resident mode. Each node runs 8 NAMD workers at once, 2 per GPU, with 10 cores each. Every worker has its own `+pemap`/`+commap` core block and `+devices` GPU, so no two workers share cores:

| Worker | Cores | GPU |
| --- | --- | --- |
| 0, 4 | 0-9, 40-49 | 0 |
| 1, 5 | 10-19, 50-59 | 1 |
| 2, 6 | 20-29, 60-69 | 2 |
| 3, 7 | 30-39, 70-79 | 3 |

Set `NPERGPU=1` for 4 workers of 20 cores each, or `NPERGPU=4` for 16 workers of 5 cores each. The pilot shows which is fastest per system.

## Run

On the Mac, from this folder. Use the full path in `VMD_CMD` if `vmd2` is only a shell alias, since aliases don't reach scripts:

```bash
# pilot: 2 domains x (wild type + 30 mutants)
VMD_CMD=vmd2 MAX_SYSTEMS=30 DOMAINS=inputs/pilot_domains.txt OUT=built_pilot bash scripts/build_local.sh
# full: all 64 domains; NBUILD = parallel VMD processes (default: all CPUs); CLEAN=1 frees local disk per domain
VMD_CMD=vmd2 CLEAN=1 bash scripts/build_local.sh
```

Upload `built_pilot/` (or `built/`) together with the rest of this folder. Then on MareNostrum 5:

```bash
mkdir -p logs
sbatch slurm/mumi_pilot.slurm      # one ACC node per pilot domain, 2 h limit
# check results_pilot/*.status.tsv: every line 'ok'; min_seconds per system
sbatch slurm/mumi_array.slurm      # 64 domains, one node each, 3-day limit
```

Both sides are restartable. The local build skips domains whose tarball exists. On MareNostrum 5, a system with an
`ok` status is skipped, so a domain that hits the time limit continues when resubmitted (for example
`sbatch --array=12 slurm/mumi_array.slurm`).

## Outputs, per domain

- `results/<DMS_id>.tar.gz`: `<system>/<system>_min_protein.pdb`, the minimized protein for each system.
- `results/<DMS_id>.status.tsv`: system, status (`ok` / `build_failed` / `namd_failed`), protein atom count, minimization wall time, last step, last potential (full system), last gradient, then the protein-only GBIS terms.

Bring `results/` back into `benchmark_64/mumi/mn5_mumi/results/` for the analysis: structural descriptors (H-bonds, SASA, contacts, cavity), energies, the fitted-model ablation, and the direct ddG fit.

## Scale

- **Systems and atoms.** 65,951 systems of roughly 10,000–20,000 atoms each (37–104-residue domains plus 10 A of water).
- **Compute.** Not measured yet; the pilot measures it. Per node, the full run is about 1,030 systems split across 8 GPU-offload workers. The pilot's `min_seconds` x 1,030 / 8 gives the hours per domain.
- **Transfer.** Each solvated system is a few MB of text; the pilot tarballs give the real size per system, from which the full upload can be estimated before building everything.
- **Files on disk.** After clean-up each system folder keeps about 10 small files, about 0.7 million in total. Once a domain's tarball and status file are checked, `work/<DMS_id>/` can be archived or removed.

## Rerun after the full array (2026-12-02)

The full array (job 49523992) finished with 65,913 of 65,951 systems `ok`. Two groups are rerun in one job:

- **38 `namd_failed`** (2L33 4, 2LHR 5, 1K1V 8, 6ACV 6, 2BTT 8, 2L9R 4, 1WCL 3): their minimisation logs were deleted while NAMD was running; inputs intact, rerun in place.
- **56 mis-mapped**: the last DMS residue of 3DKM, 1V1C and 1W4G had been aligned past an internal gap, so these systems mutated the wrong residue (3DKM P79 -> P75, 1V1C L68 -> L66, 1W4G G45 -> G44). `inputs/mutations/*.tsv` are corrected (the mis-mapped originals were removed); `inputs_fix/` holds only the corrected rows; `scripts/build_mismapped.sh` rebuilds them on the Mac into `built_fix/mismapped_fix.build.tar.gz`. The wrong systems are moved to `work/_mismapped/` on MareNostrum 5, not deleted.

`slurm/mumi_redo.slurm` runs the systems listed in `redo_systems.txt` and rewrites the affected domains' `results/` files.
`scripts/run_system.sh` now deletes the 6 MB minimisation log of `ok` systems (only the last frame is kept).
