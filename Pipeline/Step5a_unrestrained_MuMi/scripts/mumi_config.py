#!/usr/bin/env python3
"""MuMi scheme, step 3 (minimization config), = config_gen() in cell 9 of midstlab/MuMi_scheme, same parameters:
CHARMM36, 12 A cutoff, switching from 10 A, PME, periodic cell from the system's extent, 10,000 minimization steps.
Additions: absolute path to the parameter files, and 'binaryoutput no' so the final minimized coordinates are
written as a text PDB (<name>.coor), replacing the ProDy last-frame-from-DCD step.
Usage: mumi_config.py SOLVATED_IONIZED_PDB TOPPAR_DIR [MIN_STEPS=10000] -> <name>_config.conf"""
import sys, os
pdb, toppar = sys.argv[1], sys.argv[2]; steps = sys.argv[3] if len(sys.argv) > 3 else '10000'
name = os.path.splitext(pdb)[0]
xs, ys, zs = [], [], []
for l in open(pdb):
    if l.startswith(('ATOM', 'HETATM')):
        xs.append(float(l[30:38])); ys.append(float(l[38:46])); zs.append(float(l[46:54]))
f1 = lambda v: '{0:.1f}'.format(v)
cb = [f1(abs(max(v) - min(v)) + 0.1) for v in (xs, ys, zs)]
co = [f1((max(v) + min(v)) / 2) for v in (xs, ys, zs)]
P = lambda fn: os.path.join(toppar, fn)
conf = f"""
structure\t\t\t{name}.psf
coordinates\t\t\t{name}.pdb



set temperature    310
set outputname     {name}


firsttimestep      0
#############################################################
## SIMULATION PARAMETERS                                   ##
#############################################################
# Input
paraTypeCharmm      on
parameters          {P('par_all36_carb.prm')}
parameters          {P('par_all36_cgenff.prm')}
parameters          {P('par_all36_lipid.prm')}
parameters          {P('par_all36_na.prm')}
parameters          {P('par_all36_prot.prm')}
parameters          {P('toppar_water_ions_namd.str')}
temperature         $temperature


# Force-Field Parameters

exclude             scaled1-4
1-4scaling          1.0
cutoff              12.
switching           on
switchdist          10.
pairlistdist        13.5



# Integrator Parameters
numsteps            1
timestep            2.0  ;# 2fs/step
rigidBonds          all  ;# needed for 2fs steps
nonbondedFreq       1
fullElectFrequency  2
stepspercycle       10



# Constant Temperature Control
langevin            on  ;# do langevin dynamics
langevinDamping     5     ;# damping coefficient (gamma) of 5/ps
langevinTemp        $temperature
langevinHydrogen    off    ;# don't couple langevin bath to hydrogens


# Periodic Boundary Conditions
cellBasisVector1     {cb[0]}      0.0    0.0
cellBasisVector2     0.0       {cb[1]}   0.0
cellBasisVector3     0.0       0.0    {cb[2]}
cellOrigin           {co[0]}     {co[1]}     {co[2]}


wrapall              on



# PME (for full-system periodic electrostatics)
PME                 yes
pmeGridSpacing      1.0


# Constant Pressure Control (variable volume)
useGroupPressure      yes ;# needed for rigidBonds
useFlexibleCell       no
useConstantArea       no

langevinPiston        yes
langevinPistonTarget  1.01325 ;#  in bar -> 1 atm
langevinPistonPeriod  100.
langevinPistonDecay   50.
langevinPistonTemp    $temperature


# Output
outputName          $outputname
binaryoutput        no
dcdfreq             1000
DCDfile             $outputname.dcd
outputEnergies      1000
outputPressure      1000


minimize {steps}
"""
open(name + '_config.conf', 'w').write(conf)
