# Testing the structural basis of mutation-induced stability changes with residue contact maps

Code and data behind the figures of

> Tandac F. Guclu. *Testing the structural basis of mutation-induced stability changes with residue contact maps.* (submitted)

The measured ΔΔG values are those of Tsuboyama et al. (*Nature* 620, 434–444, 2023; doi:10.1038/s41586-023-06328-6) as distributed
in ProteinGym (https://proteingym.org), for 65,887 single substitutions in 64 domains. The 3D models (contact-guided AlphaFold2,
restrained and unrestrained MuMi), the full result tables and the per-residue descriptor tables are on Zenodo:
**https://doi.org/10.5281/zenodo.25122047** (contents in `ZENODO.md`).

## Layout

One folder per main-text figure, one folder per Supporting Information figure group and one for the Supplementary Tables, plus
`Pipeline/` with the code that produced every result. Every figure folder has the same structure:

```
FigureN_.../
  figure/     plotting script, ms_style.py (shared style and runner) and relabel.py (final label wording); the figure is written here
  data/       inputs of the figure (outputs of the pipeline, reduced to the columns the figure uses and small enough for GitHub)
  analysis/   scripts that produce data/ from the pipeline outputs (copies of the scripts in Pipeline/)
  README.md   what each data file contains and which script writes it
```

| Folder | Content |
|---|---|
| `Figure1_modelling_stages` | Figure 1: modelling stages, pair classes, restraint penalties and the two optimisation routes |
| `Figure2_worked_example_1TUD_L21S` | Figure 2: contact-map fit for L21S in the α-spectrin SH3 domain |
| `Figure3_agreement_by_stage` | Figure 3: agreement with the measured ΔΔG by stage, and the composition of the whole-protein score |
| `Figure4_1TUD_L21E_models` | Figure 4: first-shell edits realised for L21E by AF2 and restrained MuMi (needs PyMOL) |
| `Figure5_3D_agreement_summary` | Figure 5: agreement of the 3D models with measured ΔΔG across 64 domains |
| `Figure6_realisation_by_edit_number` | Figure 6: realisation, off-target changes and strain across the number of edits |
| `Figure7_first_shell_vs_mutated_position` | Figure 7: mutated-position against first-shell edits for the mutants whose edits differ |
| `Figure8_per_residue_regression` | Figure 8: per-domain regressions on per-residue structural-change descriptors |
| `Supplementary_information/FigureS1_…` – `FigureS18_S31_…` | Figures S1–S31 (S18–S31 are in Supporting Information 2) |
| `Supplementary_information/Tables_S1_S15` | Tables S1–S15 as CSV |
| `Pipeline` | Steps 1–5, the controls, the per-residue descriptors and the external predictors (see `Pipeline/README.md`) |

The analysis scripts are copied into each folder that needs them, so every folder can be used on its own; the copies are identical
to those in `Pipeline/`. Where a figure shows only a few summary values (Figures 1, 2, 3, 5, 7 and S1), they are written into
the plotting script and the folder README names their source (a Supplementary Table, copied into `data/`, or a section of the
Supporting Information).

## Reproduce the figures from the data in this repository

```bash
pip install -r requirements.txt
bash run_all.sh                  # every figure, written into its folder's figure/ (PNG files are not tracked)
bash run_all.sh Figure6 FigureS11   # only the folders whose names contain these strings
```

or run the command given in each folder's README. Figure 4 needs PyMOL (`pymol-open-source`); `run_all.sh` skips it when PyMOL
is missing. Figures S18–S31 take several minutes. Every figure produced this way is pixel-identical to the one in the article.

## Reproduce data/ from the measurements and structures

`Pipeline/README.md` lists the scripts of each stage in the order they were run. In short:

1. **Steps 1–4** (`Pipeline/Step1_4_contact_map_fits`): map the measurements onto the structures, build the Cβ contact networks,
   score every substitution on the rigid network and fit a contact map to each measured ΔΔG by mixed-integer linear programming
   (mutated-position, first-shell and extended-shell edits; five contact-energy tables; shuffled targets). Runs on a workstation.
2. **Step 5a** (`Pipeline/Step5a_unrestrained_MuMi`): unrestrained mutation-minimisation (MuMi) in explicit solvent (NAMD 3, CHARMM36).
3. **Step 5b** (`Pipeline/Step5b_contact_guided_AF2`): AlphaFold2 steered through its pair representation towards each fitted map.
4. **Step 5c** (`Pipeline/Step5c_restrained_MuMi`): restrained MuMi with flat-bottomed Colvars walls on the fitted contacts, the
   free and WT-map controls, release of the restraints, and the 72-mutant stiffness ramp.
5. **Controls and analyses**: the 640-mutant shuffled-target structural control, the per-residue descriptors and regressions,
   and the ProteinGym zero-shot predictors.

Steps 5a–5c ran as Slurm arrays on MareNostrum 5 (`#SBATCH -A <account>` and the scratch paths are placeholders). The scripts keep the
paths of the layout they were run in; set the paths at the top of each script, or in the Slurm files, for your system. The
inputs and outputs of every stage are on Zenodo, so any stage can be rerun or checked on its own.

## Requirements

Python ≥ 3.10 with numpy, scipy (≥ 1.9 for `milp`; the article used 1.15), pandas, matplotlib and Pillow for the figures and the
contact-map fits; PyMOL for Figure 4; MDTraj, scikit-learn and Biopython for the analyses; ColabDesign with JAX for the AF2 steering;
NAMD 3.0.1, VMD 2.0b1 (autopsf) and the CHARMM36 force field (July 2019) for MuMi. See `requirements.txt`.

## License

Code: MIT License (see `LICENSE`). Data in the `data/` folders and the tables: CC0 1.0 Universal
(https://creativecommons.org/publicdomain/zero/1.0/), except the measured ΔΔG values, which come from Tsuboyama et al. (2023) and
should be cited with that work. Please cite the article if you use this material.
