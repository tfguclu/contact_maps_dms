# Zenodo deposit

Files too large for GitHub, deposited at **https://doi.org/10.5281/zenodo.25122047** (13 files, 13.1 GB, none larger than 1.6 GB). The folder names inside
each archive are those the `Pipeline/` scripts expect.

| File | Size | Content | Written by |
|---|---:|---|---|
| `step1_4_contact_map_fits.zip` | 116 MB | `test_data/`: ProteinGym substitutions (`tsuboyama_singles_raw.csv`), 64 cleaned structures (`pdb/`), Cβ distance matrices (`invnet/`), Steps 1–2 scores (`physics_step2_mutants.csv`), all Step 3 and Step 4 fits for the five tables, shuffled-measurement fits (seeds 1–3) and the cutoff and tolerance variants (Table S3C); extract into `Pipeline/Step1_4_contact_map_fits/fold/` | `Pipeline/Step1_4_contact_map_fits` |
| `unrestrained_MuMi.zip` | 1.3 GB | minimised structures of every mutant and wild type (`mn5_mumi/results_mn5/results/<DMS_id>.tar.gz`) and the analysis tables (`analysis/`) | `Pipeline/Step5a_unrestrained_MuMi` |
| `contact_guided_AF2.zip` | 1.4 GB | `MN5_full_AF2_3_dec/`: all models, per-mutant summaries and wild-type checks (`results/`), the 640-mutant shuffled control (`results_shuf640/`), run inputs, scores from the structures and per-residue regressions (`analysis/`) | `Pipeline/Step5b_contact_guided_AF2` |
| `restrained_MuMi_structures_part1.zip` – `part7.zip` | 9.9 GB | `full_mumi_k200/results/<DMS_id>.structures.tar.gz`, 8–12 domains per part in alphabetical order (list below): structures under restraint and after release for every condition (free, WT-map control, mutated-position and first-shell edits) | `Pipeline/Step5c_restrained_MuMi` |
| `restrained_MuMi_tables.zip` | 282 MB | `full_mumi_k200/`: `results/analysis_all64.csv` (all columns), run inputs, the 640-mutant shuffled control and the per-residue descriptors and regressions | `Pipeline/Step5c_restrained_MuMi`, `Pipeline/Per_residue_descriptors` |
| `ramp_72mutant.zip` | 51 MB | `contact_to_structure_mumi/`: inputs, structures and `analysis.csv` of the 72-mutant stiffness ramp | `Pipeline/Step5c_restrained_MuMi/ramp_72mutant` |
| `shuffled_640.zip` | 0.6 MB | `shuffle_control_640/`: the 640 mutants, their shuffled fits and the merged real-versus-shuffled tables | `Pipeline/Shuffled_640_mutant_control` |

Domains in each part of the restrained MuMi structures:

| File | Size | Domains |
|---|---:|---|
| `restrained_MuMi_structures_part1.zip` | 1.4 GB | 8 domains, `AMFR_HUMAN_Tsuboyama_2023_4G3O` to `CSN4_MOUSE_Tsuboyama_2023_1UFM` |
| `restrained_MuMi_structures_part2.zip` | 1.5 GB | 8 domains, `CUE1_YEAST_Tsuboyama_2023_2MYX` to `HCP_LAMBD_Tsuboyama_2023_2L6Q` |
| `restrained_MuMi_structures_part3.zip` | 1.5 GB | 8 domains, `HECD1_HUMAN_Tsuboyama_2023_3DKM` to `NUSA_ECOLI_Tsuboyama_2023_1WCL` |
| `restrained_MuMi_structures_part4.zip` | 1.4 GB | 10 domains, `NUSG_MYCTU_Tsuboyama_2023_2MI6` to `PSAE_PICP2_Tsuboyama_2023_1PSE` |
| `restrained_MuMi_structures_part5.zip` | 1.4 GB | 10 domains, `RAD_ANTMA_Tsuboyama_2023_2CJJ` to `SAV1_MOUSE_Tsuboyama_2023_2YSB` |
| `restrained_MuMi_structures_part6.zip` | 1.5 GB | 12 domains, `SBI_STAAM_Tsuboyama_2023_2JVG` to `THO1_YEAST_Tsuboyama_2023_2WQG` |
| `restrained_MuMi_structures_part7.zip` | 1.1 GB | 8 domains, `TNKS2_HUMAN_Tsuboyama_2023_5JRT` to `YNZC_BACSU_Tsuboyama_2023_2JVD` |

Not deposited: the solvated simulation boxes (rebuilt by the scripts), the CHARMM36 force-field files, and the ProteinGym v1.3
zero-shot scores (`zero_shot_substitutions_scores.zip`, Zenodo record 15293562), read by
`Pipeline/External_predictors/proteingym_matched.py`.
