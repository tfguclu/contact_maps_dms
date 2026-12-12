# Pipeline

The code that produced every result in the article, grouped by stage. Large inputs and outputs are on Zenodo (`../ZENODO.md`).
The scripts keep the layout they were run in: run the Python scripts of `Step1_4_contact_map_fits` from that folder
(`python3 fold/<script>.py`), with the Zenodo inputs placed in `fold/test_data/`; for the other stages set the paths at the top of
each script or in the Slurm files.

## Step1_4_contact_map_fits — Steps 1–4 (Methods 2.1–2.4; Supporting Information S1–S3)

| Script (`fold/`) | Does | Writes (`fold/test_data/`) |
|---|---|---|
| `run_test.py` | maps each ProteinGym assay onto its structure (sequence identity ≥ 0.90, ≥ 30 positions) and records the benchmark domains; it also evaluates an earlier ensemble model that the article does not use | `results_*.jsonl` |
| `invnet_prep.py` | Cβ (Cα for Gly) distance matrix and sequence of each structure | `invnet/<DMS_id>.npz` |
| `ss_assign.py` | secondary structure (Kabsch–Sander), for the Zhang–Kim table | `ss.csv` |
| `netmj.py` | Step 1 (static score: burial, volume, hydrophobic transfer, backbone) and Step 2 (rigid MJ contact network) for every mutant | `physics_step2_mutants.csv` |
| `step2_mats.py` | rigid-network scores with the five contact-energy tables | `step2_matrices.csv` |
| `fitmat.py`, `fitmat_nested_cv.py` | contact matrix fitted to the measurements, with held-out evaluation | `data/potentials/FIT64_*.csv`, `fitmat_*cv.csv` |
| `step3.py MATRIX` | mutated-position fits (exact MILP, SciPy `milp`) | `step3/<MATRIX>/<DMS_id>.csv` |
| `step4.py MATRIX` | first-shell (6.7 Å) and extended-shell (12 Å) fits for mutants Step 3 left outside tolerance | `step4/<MATRIX>_r<R>/<DMS_id>.csv` |
| `step3_sum.py`, `step4_sum.py`, `step3_maps.py` | summaries of the fits | `step3_*_all.csv`, `step4_*_all.csv` |
| `shuffle_sum.py` | shuffled-target control (ΔΔG permuted within each domain; seeds 1–3) | `shuffle_control.csv` |
| `sens_step3.py`, `sens_step3_table.py` | cutoff and tolerance sensitivity of the mutated-position fits | `step3_sensitivity*.csv` |
| `rdf_cb.py`, `table_spread.py` | Cβ pair distribution (Figure S7) and spread of each energy table | `rdf_cb.csv` |
| `abl.py`, `frozen.py`, `coop.py`, `netlib.py`, `../pdz3/*.py` | modules imported by the scripts above (structure handling, contact-energy tables) | |

`data/potentials/` holds the contact-energy tables (MJ = MIYS990106, BT = BETM990101, RRCE20, Zhang–Kim = ZHAC000101–6, fitted).

## Step5a_unrestrained_MuMi — Step 5a (Methods 2.5)

`scripts/` builds each solvated system with VMD autopsf (`mumi_build.tcl`, `mumi_mutate.py`), writes the NAMD configurations
(`mumi_config.py`), runs the minimisation and extracts the protein and its energy (`mumi_extract.py`, `mumi_energy.py`);
`slurm/` holds the array jobs; `analysis/mumi_struct.py` and `mumi_perres.py` compute the structural changes and per-residue
descriptors. `README_protocol.md` gives the protocol.

## Step5b_contact_guided_AF2 — Step 5b (Methods 2.5)

`scripts/run_domain_worker.py` steers AlphaFold2 through its pair representation towards each fitted map and writes, per domain,
`<DMS_id>.summary.csv`, `<DMS_id>.wt.json` and `<DMS_id>_pdbs.tar.gz`; `slurm/` and `inputs/` hold the array jobs and domain lists
(`*_shuf640*` are the variants for the 640-mutant control). `analysis/` computes the local and whole-protein scores from the
structures (`compute_af2_mj_shell.py`) and the summaries. `README_protocol.md` and `AF2_METHODS.md` give the protocol.

## Step5c_restrained_MuMi — Step 5c (Methods 2.5)

`scripts/cts_restraints.py` writes the Colvars walls for each condition (free, WT-map control, mutated-position and first-shell
edits) and the plan that runs identical maps once; `cts_config.py` writes the three minimisation stages; `cts_extract.py` and
`cts_energy.py` extract the protein and its GBIS energy; `cts_analyze.py` merges everything into `analysis_all64.csv`.
`ramp_72mutant/` is the stiffness ramp (10, 50, 200 kcal/mol/Å²) with real and shuffled edits on the 72-mutant set.
`README_protocol.md` gives the protocol.

## Shuffled_640_mutant_control — Supporting Information S9

`manifest_640.csv` lists the 640 mutants; `analyze_shuf640.py` gives the paired real-versus-shuffled comparison (Tables S9–S10);
`script_diffs.patch` lists how the `*_shuf640` workers differ from the main ones.

## Per_residue_descriptors — Methods 2.6, Supporting Information S10

`extract_af2_perres.py` and `extract_mumi_cts_perres.py` (with `run_constrained_mumi_local.sh`) compute ΔRSA, ΔHB, ΔSS and ΔlDDT
for every residue of every model; `fit_linear_regression.py` fits the per-domain regressions (Figure 8, Tables S13–S14, Figures S18–S31).

## External_predictors — Table S15

`proteingym_matched.py`, `ext_zero_shot_vs_mj.py` and `ext_structure_rows.py` match the ProteinGym v1.3 zero-shot scores to the
65,887 substitutions and compute their within-domain correlations with the measured ΔΔG.
