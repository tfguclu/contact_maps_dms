#!/usr/bin/env python3
"""Readout added to the MuMi scheme: a single-point protein-only energy of the minimized structure, in CHARMM36 with
GBIS implicit solvent, so that energies are comparable between mutants (the explicit-solvent totals are not: each
system has a different number of waters). Does not change the minimization.
  write: mumi_energy.py write PROTEIN_PSF MIN_PROTEIN_PDB TOPPAR_DIR OUTNAME   -> OUTNAME.conf
  parse: mumi_energy.py parse LOGFILE                                          -> one tab-separated line
  minsummary: mumi_energy.py minsummary MIN_LOGFILE   -> last step, last potential, last gradient (convergence record)"""
import sys, os
if sys.argv[1] == 'write':
    psf, pdb, toppar, out = sys.argv[2:6]; P = lambda fn: os.path.join(toppar, fn)
    open(out + '.conf', 'w').write(f"""structure          {psf}
coordinates        {pdb}
paraTypeCharmm     on
parameters         {P('par_all36_carb.prm')}
parameters         {P('par_all36_cgenff.prm')}
parameters         {P('par_all36_lipid.prm')}
parameters         {P('par_all36_na.prm')}
parameters         {P('par_all36_prot.prm')}
parameters         {P('toppar_water_ions_namd.str')}
exclude            scaled1-4
1-4scaling         1.0
cutoff             16.0
switching          on
switchdist         15.0
pairlistdist       18.0
GBIS               on
solventDielectric  78.5
ionConcentration   0.15
alphaCutoff        15.0
temperature        310
outputName         {out}
binaryoutput       no
run 0
""")
elif sys.argv[1] == 'minsummary':
    step = pot = grad = 'NA'; title = None
    for l in open(sys.argv[2]):
        if l.startswith('ETITLE:'): title = l.split()[1:]
        elif l.startswith('ENERGY:') and title:
            d = dict(zip(title, l.split()[1:])); step, pot = d.get('TS', 'NA'), d.get('POTENTIAL', 'NA')
        elif 'GRADIENT FROM' in l and ' TO ' in l:
            grad = l.split(' TO ')[-1].split()[0]
    print(f'{step}\t{pot}\t{grad}')
else:
    title = vals = None
    for l in open(sys.argv[2]):
        if l.startswith('ETITLE:'): title = l.split()[1:]
        elif l.startswith('ENERGY:') and vals is None: vals = l.split()[1:]
    if not title or not vals: print('NA'); sys.exit(1)
    d = dict(zip(title, vals))
    print('\t'.join(d.get(k, 'NA') for k in ('BOND', 'ANGLE', 'DIHED', 'IMPRP', 'ELECT', 'VDW', 'POTENTIAL')))
