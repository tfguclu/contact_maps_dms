#!/usr/bin/env python3
"""Protein extraction (from the MuMi scheme, step 4 = lf_extract()) in cell 13 of midstlab/MuMi_scheme: the protein from the final
minimized structure. Reads NAMD's text output <name>.coor and keeps every atom outside the water (WT*) and ion (ION)
segments, in file order, so the atom order matches the protein-only <base>_autopsf.psf.
Usage: cts_extract.py NAME.coor OUT.pdb"""
import sys
n = 0
with open(sys.argv[2], 'w') as out:
    for l in open(sys.argv[1]):
        if l.startswith(('ATOM', 'HETATM')):
            seg = l[72:76].strip()
            if seg.startswith('WT') or seg == 'ION': continue
            out.write(l); n += 1
    out.write('END\n')
print(n)
