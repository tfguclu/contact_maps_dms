#!/usr/bin/env python3
"""Write one NAMD minimisation-stage config. Minimisation only: no dynamics, no MD, no replicates.

Stages
  min0  solvent relaxation : protein fixed, everything else free.          Shared by all variants of a mutant.
  min1  edit               : backbone restrained to the crystal, Colvars walls on (absent for 'free').
  min2  release            : Colvars off, backbone restraint scaled down.  Tests whether the edits persist.

CHARMM36 with the same non-bonded settings as the MuMi runs (12 A cutoff, switching from 10 A, PME), so the
force field is unchanged; what differs is the restraints. 'binaryoutput no' makes <name>.coor a text PDB.

Usage: cts_config.py STAGE SOLVATED_PDB TOPPAR OUT_PREFIX [--steps N] [--prev PREV.coor]
                     [--colvars colvars.in] [--bb bb.pdb] [--fixed fixed.pdb] [--bb-scaling 1.0]
"""
import argparse, os

ap = argparse.ArgumentParser()
ap.add_argument('stage', choices=['min0', 'min1', 'min2'])
ap.add_argument('solvated_pdb'); ap.add_argument('toppar'); ap.add_argument('out_prefix')
ap.add_argument('--steps', type=int, default=None)
ap.add_argument('--prev', default=None, help='previous stage .coor (text PDB) to start from')
ap.add_argument('--colvars', default=None)
ap.add_argument('--bb', default=None)
ap.add_argument('--fixed', default=None)
ap.add_argument('--bb-scaling', type=float, default=1.0)
a = ap.parse_args()

DEFAULT_STEPS = {'min0': 2000, 'min1': 10000, 'min2': 5000}
steps = a.steps if a.steps is not None else DEFAULT_STEPS[a.stage]
psf = os.path.splitext(a.solvated_pdb)[0] + '.psf'

xs, ys, zs = [], [], []
for l in open(a.solvated_pdb):
    if l.startswith(('ATOM', 'HETATM')):
        xs.append(float(l[30:38])); ys.append(float(l[38:46])); zs.append(float(l[46:54]))
f1 = lambda v: f'{v:.1f}'
cb = [f1(abs(max(v) - min(v)) + 0.1) for v in (xs, ys, zs)]
co = [f1((max(v) + min(v)) / 2) for v in (xs, ys, zs)]
P = lambda fn: os.path.join(a.toppar, fn)

blocks = [f"""structure           {psf}
coordinates         {a.prev if a.prev else a.solvated_pdb}

paraTypeCharmm      on
parameters          {P('par_all36_carb.prm')}
parameters          {P('par_all36_cgenff.prm')}
parameters          {P('par_all36_lipid.prm')}
parameters          {P('par_all36_na.prm')}
parameters          {P('par_all36_prot.prm')}
parameters          {P('toppar_water_ions_namd.str')}
temperature         0

# Force field (identical to the MuMi minimisations)
exclude             scaled1-4
1-4scaling          1.0
cutoff              12.
switching           on
switchdist          10.
pairlistdist        13.5
rigidBonds          none          ;# minimisation only, no SHAKE

# Periodic cell from the built box
cellBasisVector1    {cb[0]}  0.0  0.0
cellBasisVector2    0.0  {cb[1]}  0.0
cellBasisVector3    0.0  0.0  {cb[2]}
cellOrigin          {co[0]} {co[1]} {co[2]}
wrapAll             off           ;# output coordinates must stay unwrapped for the contact readout
PME                 yes
pmeGridSpacing      1.0

outputName          {a.out_prefix}
binaryoutput        no
outputEnergies      500
dcdfreq             0
restartfreq         0
"""]

if a.fixed:
    blocks.append(f"""
# stage min0: hold the protein, let water and ions relax around the rebuilt side chain
fixedAtoms          on
fixedAtomsFile      {a.fixed}
fixedAtomsCol       B
""")
if a.bb:
    blocks.append(f"""
# backbone held near the crystal (force constants in the B column of the reference PDB)
constraints         on
consref             {a.bb}
conskfile           {a.bb}
conskcol            B
constraintScaling   {a.bb_scaling}
""")
if a.colvars:
    blocks.append(f"""
# flat-bottom Cb-Cb walls realising the edited contact map
colvars             on
colvarsConfig       {a.colvars}
""")

blocks.append(f'\nminimize {steps}\n')
open(a.out_prefix + '.conf', 'w').write(''.join(blocks))
print(f'{a.out_prefix}.conf  ({a.stage}, {steps} steps'
      + (', colvars' if a.colvars else '')
      + (f', bb x{a.bb_scaling}' if a.bb else '')
      + (', protein fixed' if a.fixed else '') + ')')
