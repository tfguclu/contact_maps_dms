# Zenodo deposit

Files too large for GitHub, deposited at **https://doi.org/10.5281/zenodo.XXXXXXX** (about 13 GB). Each top folder below is one
archive (`<folder>.tar.gz`, or one archive per domain where noted). The paths in brackets are where the `Pipeline/` scripts
expect them.

| Folder | Content | Size | Written by |
|---|---|---:|---|
| `contact_map_fits/inputs/` | `tsuboyama_singles_raw.csv` (ProteinGym single substitutions of the 64 assays), `pdb/` (64 cleaned structures), `invnet/` (Cβ distance matrices and sequences), `ss.csv` [`fold/test_data/`] | 100 MB | `run_test.py`, `invnet_prep.py`, `ss_assign.py` |
| `contact_map_fits/scores/` | `physics_step2_mutants.csv` (Steps 1–2 per mutant), `step2_matrices.csv`, `fitmat_*cv.csv` | 15 MB | `netmj.py`, `step2_mats.py`, `fitmat*.py` |
| `contact_map_fits/step3/` | mutated-position fits, one CSV per domain, for MJ, BT, RRCE20, Zhang–Kim (both versions) and the fitted matrix | 59 MB | `step3.py` |
| `contact_map_fits/step4/` | first-shell (`_r6.7`) and extended-shell (`_r12`) fits for the five tables | 146 MB | `step4.py` |
| `contact_map_fits/shuffled/` | `step3_shuf1–3`, `step4_shuf1–3` (measured ΔΔG permuted within each domain; seeds 1–3) | 120 MB | `step3.py`, `step4.py` |
| `contact_map_fits/sensitivity/` | `step3_rc6.0`, `rc7.5`, `rc8.0`, `pad0.05`, `pad0.2`, `dmax10.0`, `dmax14.0` (Table S3C) | 67 MB | `step3.py` |
| `unrestrained_MuMi/` | `<DMS_id>.tar.gz` per domain: minimised mutant and WT structures (protein only) and energies; `analysis/` (`mumi_struct_all.csv`, `net_mj_*`, `per_residue/`, `per_mutant/`) | 1.3 GB | `Pipeline/Step5a_unrestrained_MuMi` |
| `contact_guided_AF2/` | `<DMS_id>_pdbs.tar.gz` (all models), `<DMS_id>.summary.csv`, `<DMS_id>.wt.json`; `af2_mj_shell_all64.csv`; `per_residue_step3/`, `per_residue_step4a/`, `predictions_*.csv` (AF2 and unrestrained MuMi regressions); `results_shuf640/` | 1.4 GB | `Pipeline/Step5b_contact_guided_AF2` |
| `restrained_MuMi/` | `<DMS_id>.structures.tar.gz` per domain (protein-only structures of every condition and stage), `<DMS_id>.status.tsv`; `analysis_all64.csv` (all columns); `per_domain_metrics.csv`; `results_shuf640/` | 9.7 GB | `Pipeline/Step5c_restrained_MuMi` |
| `restrained_MuMi_per_residue/` | `per_residue_min{1,2}_step{3,4a}/`, `combined_results/` (predictions and summaries of the regressions) | 183 MB | `Pipeline/Per_residue_descriptors` |
| `ramp_72mutant/` | `<PDB>.structures.tar.gz` for the six domains, `analysis.csv` | 49 MB | `Pipeline/Step5c_restrained_MuMi/ramp_72mutant` |
| `shuffled_640/` | `inputs/` (shuffled first-shell fits), `tables/` (merged real-versus-shuffled tables) | 3 MB | `Pipeline/Shuffled_640_mutant_control` |

Not redeposited: the ProteinGym v1.3 zero-shot scores (`zero_shot_substitutions_scores.zip`, Zenodo record 15293562), read by
`Pipeline/External_predictors/proteingym_matched.py`, and the CHARMM36 force-field files.
