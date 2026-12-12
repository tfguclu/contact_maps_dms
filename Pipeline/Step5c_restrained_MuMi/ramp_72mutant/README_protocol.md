# `contact_to_structure_mumi` — physics-based realisation of the rewired contact networks

Restrained energy minimisation in explicit solvent (CHARMM36 / NAMD3) that asks the same question the AF2
`pair_bias` runs asked, but under a real force field: **can the Step 3 / Step 4a rewiring be realised in an
all-atom structure, and what does it cost in kcal/mol?**

No molecular dynamics anywhere in this pipeline — minimisation only, deterministic, single run per system.

## What is being measured

For every mutant there is a **free reference**: the same mutated sequence, the same box, the same staging, with
no contact restraints at all. Everything else is priced against it.

| Readout | Meaning |
| --- | --- |
| `edits_made / n_needed` | edits the free reference does not already satisfy, and this structure does |
| `unreq_flips` | contacts differing from the free reference outside the requested edits (collateral) |
| `dE_gbis` | same-mutant GBIS endpoint potential difference at the same rung, edited network vs WT cage (`dE_vs_cage`) |
| `dE_vs_free` | the same against the unrestrained `free` run; also carries the cost of the cage itself |
| `wall_viol` | ½·k·δ² over violated walls (Colvars convention); a geometry score, since at `min2` the walls are off |
| `rmsd_free`, `rmsd_xtal` | Cα RMSD to the free reference and to the crystal |
| `mj_site`, `mj_total` | MJ ΔΔG read back from the structure against the crystal WT graph |

`mj_total` is the quantity directly comparable to `target_score` for **both** steps. `mj_site` is comparable for
Step 3 only — the Step 4a target carries shell terms that a site-only sum cannot contain.

## Scope

The `opt_set` selection: **72 mutants over 6 proteins** (1ORC, 1R69, 1TG0, 1TUD, 1YU5, 2QFF).

Comparability with AF2 is not uniform across the six, and this matters when reading the results:

| proteins | AF2 WT gate | AF2 opt_set runs | full 64-domain AF2 scan |
| --- | --- | --- | --- |
| 1ORC, 1R69, 1TG0, 1TUD (`main`, 48 mutants) | passed, 0.56–1.46 Å | yes (exp1–exp4) | yes |
| 1YU5, 2QFF (`backup`, 24 mutants) | **never run** | **never run** | yes |

So the 48 `main` mutants can be compared against the AF2 pilot directly; the 24 `backup` mutants only against
the full scan, and without a verified WT gate for those two domains.

Per mutant, six minimisations from one solvated box: `free`, `cage`, `step3`, `step4a`, `step3_shuf`,
`step4a_shuf`. **`cage`** carries the `keep`/`absent` walls with no edits requested; subtracting it is what
isolates the price of the edits from the price of the cage, since `free` has no walls at all.

The `cage` holds the **WT** network with the same wall machinery, so `dE_vs_cage` contrasts *holding the WT
network* against *holding the edited network* in the same mutant. Note this is not the same as taking the
edited variant's own background and switching its edit walls off: that would leave the edited pairs
unrestrained in the baseline, free to go anywhere, which is a looser reference than pinning them at WT.
The two `_shuf` variants are the **null**: maps built by the same MILP from ΔΔG shuffled within the domain. If the
energy cost of realising a shuffled rewiring matches that of a real one, the network-level separation
(`cost3` 3.74 real vs 6.6 shuffled) did not survive into a physical energy — that is the headline, and it is run
deliberately rather than on request in review.

Totals: 78 boxes to build (72 mutants + 6 WT) and 444 variants × 3 rungs = 1,332 `min1`/`min2` pairs, less
what duplicate-map reuse saves within a rung. At the 16 s per 10,000-step minimisation that the MuMi campaign
averaged on MN5, that is on the order of 10 GPU-hours.

## Restraints

Flat-bottom walls on Cβ–Cβ distances (Cα for Gly, |i−j| ≥ 2), the same four groups the AF2 loss used, so both
methods are asked for the same thing:

| group | definition | wall | k (kcal/mol/Å²) |
| --- | --- | --- | --- |
| `form` | WT 0 → target 1 | upper 6.5 Å | `K_EDIT` ∈ {10, 50, 200} |
| `break` | WT 1 → target 0 | lower 7.2 Å | `K_EDIT` ∈ {10, 50, 200} |
| `keep` | WT 1, target 1 | upper 6.7 Å | `K_KEEP` = 2 |
| `absent` | WT 0, target 0, crystal d ≤ 9.5 Å | lower 6.7 Å | `K_KEEP` = 2 |

Backbone N, CA, C, O are restrained to the crystal at `K_BB` = **1** kcal/mol/Å².

The `absent` wall sits at the contact cutoff itself, not at 7.2 Å like `break`: a 7.2 Å wall strains ~30
non-contact pairs per map that the crystal already holds between 6.7 and 7.2 Å, so the cage would push on the
structure before any edit was asked for.

Typical count for a 60-residue domain: ~320 colvars (e.g. 1TUD V22T step3 = 14 form, 5 break, 101 keep, 200 absent).

The `keep` + `absent` cage is deliberate and is part of the question: it asks whether the requested edits can be
made *without* rearranging the rest of the fold. The `free` variant is the same system with the cage removed.

## Stages

| stage | restraints | steps |
| --- | --- | --- |
| `min0` | protein fixed; water and ions relax around the rebuilt side chain. Run once, shared by all variants. | 2,000 |
| `min1` | backbone restrained (×1.0) + Colvars walls at this rung of the ramp | 10,000 |
| `min2` | Colvars **off**, backbone restraint ×0.1 — does the rewiring persist once released? | 5,000 |

### The stiffness ramp

`min1`/`min2` are repeated at `K_EDIT` = 10, 50 and 200 kcal/mol/Å², each rung started from the previous one,
so a 200 kcal/mol/Å² wall is never applied cold to a crystal structure. Results live in
`runs/<variant>/k010`, `k050`, `k200`.

**`free` and `cage` walk the same ramp**, even though their walls do not depend on `K_EDIT`. For them the
rungs are simply repeated minimisation — which is the point: a `k200` edited structure has had two prior
10,000-step restrained minimisations, so its baseline must have had the same, or `dE_vs_cage` confounds
stiffness with minimisation history. For the same reason duplicate-map reuse only matches within a rung.

The ramp exists because the two restraint families are not on the same scale. NAMD positional restraints use
`U = k·Δr²` (no ½) on **four** backbone atoms per residue, while a Colvars wall is `U = ½·k·δ²` on one Cβ
pair. If both residues move symmetrically so the pair closes by Δd, the backbone term is
8·`K_BB`·(Δd/2)² = **2·`K_BB`·Δd²** against ½·`K_EDIT`·(gap − Δd)² from the wall, and minimising the sum gives

&nbsp;&nbsp;&nbsp;&nbsp;closed fraction = `K_EDIT` / (`K_EDIT` + 4·`K_BB`)

At `K_BB` = 5 and `K_EDIT` = 10 that is only **33 %** of the gap, with zero steric resistance — and across the
1,371 `form` edits in this set the median crystal Cβ distance is 9.47 Å, so the median edit needs ~3 Å of
closure and 49 % need more than 3 Å. Those settings would have reported "not realisable" for purely mechanical
reasons. At `K_BB` = 1 the frictionless closure is **71 % / 93 % / 98 %** across the three rungs, so what
decides the outcome is the force field rather than the tether, and the rung at which each edit is realised —
with its `dE_vs_cage` — is the measurement.

This estimate assumes that pattern of motion. A real Cβ pair can close through other combinations of backbone
and side-chain movement, so treat the fractions as a scale check on the constants, not as a prediction.

Persistence (`persist_frac`) follows the **same residue pairs**: of the edits satisfied at `min1`, the fraction
of those identical pairs still satisfying the target at `min2`. A count-based ratio could read 100 % while every
original edit had been replaced by a different one.

## Running it

Numbering note: all residue indices here are positions in the cleaned construct (`resid = res0 + 1`), not the
deposited entry's numbering — they differ in 37 of the 64 domains. `inputs/pdb/` holds the cleaned structures.

### 1. Build the boxes on the Mac (VMD does not run on MN5)

```bash
cd contact_to_structure/contact_to_structure_mumi
python3 scripts/make_inputs.py              # systems.csv, variants.csv, maps/  (already done; rerun is harmless)
# vmd2 is a shell alias and aliases do not reach scripts: pass the resolved path
VMD_CMD=/Applications/VMD2b1.app/Contents/MacOS/startup.command bash scripts/build_local.sh
```

### 2. Upload

```bash
# work_local/ holds the full solvated boxes and must not be uploaded; built/ already has what MN5 needs
cd .. && tar czf contact_to_structure_mumi.tar.gz \
    --exclude work_local --exclude work --exclude results --exclude '.DS_Store' \
    contact_to_structure_mumi
scp contact_to_structure_mumi.tar.gz isu013253@transfer1.bsc.es:/gpfs/scratch/<account>/
```

`inputs/pdb/` and `inputs/invnet/` carry all 64 domains though only 6 are used here; that is ~10 MB and is
left in place so the scope can be widened without regenerating anything.

### 3. Pilot, then the full array

```bash
cd /gpfs/scratch/<account> && tar xzf contact_to_structure_mumi.tar.gz
cd contact_to_structure_mumi && mkdir -p logs
sbatch slurm/cts_pilot.slurm      # 1TUD, 4 chosen systems, free/cage/step3/step4a/step3_shuf, acc_debug
sbatch slurm/cts_array.slurm      # 6 tasks, one protein each
squeue -u $USER
```

Resumable: a finished variant is skipped, so a timed-out task can simply be resubmitted. Variants whose target
map is identical to one already run in the same system reuse that run rather than repeating it — 32 of 72
mutants have identical `step3` and `step4a` maps, and 40 of 72 identical `step3_shuf` and `step4a_shuf`, so
roughly a quarter of the restrained runs are avoided. **Collapse those duplicates before averaging per step**,
exactly as in the AF2 analysis.
Check progress with `ls results/*.status.tsv` and `sacct`; never run `du` on GPFS — use `bsc_quota`.

### 4. Analysis

```bash
# on MN5, or on the Mac after downloading results/ (the structures tarballs unpack into work/)
for t in results/*.structures.tar.gz; do
  p=$(basename "$t" .structures.tar.gz); mkdir -p "work/$p"; tar xzf "$t" -C "work/$p"
done
python3 scripts/cts_analyze.py    # -> results/analysis.csv, one row per (system, variant, k_edit, stage)
```

## Layout

```
inputs/     systems.csv, variants.csv, proteins.txt, pdb/ (cleaned crystals), invnet/, wt_cmap/, maps/, MIYS990106.csv
scripts/    make_inputs.py  cts_mutate.py  cts_build.tcl  build_local.sh
            cts_restraints.py  cts_config.py  cts_extract.py  cts_energy.py
            run_system.sh  run_domain.sh  cts_analyze.py
slurm/      cts_pilot.slurm  cts_array.slurm
toppar/     CHARMM36 topologies and parameters
built/      per-protein build tarballs (written by build_local.sh)
work/       per-system boxes; runs/<variant>/k<NNN>/ holds each rung of the ramp (on MN5)
results/    <PDB>.status.tsv, <PDB>.structures.tar.gz, analysis.csv
```

## Design notes

* Force field and non-bonded settings are identical to the MuMi minimisations (12 Å cutoff, switching from 10 Å,
  PME), so what differs between this and MuMi is the restraints, not the physics.
* `rigidBonds none` — minimisation only, no SHAKE.
* The free reference is the control, matching the AF2 pilot's convention (mutant sequence, unedited map).
  The full AF2 scan uses a WT-sequence control instead; use `free` here when comparing the two.
* Energies are protein-only GBIS single points so they are comparable across mutants, exactly as in MuMi
  (explicit-solvent totals are not comparable: each box has a different number of waters). A single-point
  potential difference between two restrained minimisations is not a folding ΔΔG, and the subtraction does
  not fully isolate the edits: the cage and the edited run also differ in which walls act on the edited pairs.
* `min*_grad_target` in `status.tsv` is the value NAMD prints in `REDUCING GRADIENT FROM … TO …`, which it
  writes *before* searching along that direction. It is a line-search target, not the achieved gradient, and
  cannot be used to argue that a structure converged. Use the last step and potential for that.
* The rung at which an edit first appears is where it formed **along this ramp**; attributing it to stiffness
  alone would need a control with matched minimisation history at each rung, which is what `free`/`cage`
  walking the ramp provides for the energy but not for the edit itself.
* On the Mac, `make_inputs.py` and `cts_analyze.py` need numpy and pandas — use `../env/bin/python` if the
  default `python3` lacks them. `cts_mutate.py` and the build are stdlib-only and run under any `python3`.
* The MJ read-back is a reconstruction check, not independent validation: the real target maps were built from
  the experimental ΔΔG, so recovering their MJ score from coordinates reuses that information.
* NAMD changes to the directory holding the configuration file, so every generated config either lives beside
  its inputs or uses absolute paths.
* `cts_restraints.py` and `cts_analyze.py` need numpy and pandas. MN5's module environment has neither, so
  `run_domain.sh` resolves `$PY` to the colabfold conda interpreter already on the machine (the one the AF2
  package uses) and fails fast if it cannot import them.
* NAMD positional restraints use `U = k·Δr²` with no ½, while Colvars walls use `U = ½·k·δ²`. The two
  constants are therefore not on the same scale — see *The stiffness ramp* above.
