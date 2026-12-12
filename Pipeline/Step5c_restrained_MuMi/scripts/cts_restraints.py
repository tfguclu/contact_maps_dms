#!/usr/bin/env python3
"""Prepare restraint PDBs, Colvars walls, and dedup plan for one system of a 64-domain run.

Builds exact Step 3 / Step 4a target contact maps on the fly from inputs/step4a/<DMS_id>.csv
and inputs/invnet/<DMS_id>.npz (zero pre-generated .npy map files on GPFS). Uses stdlib + numpy
only (no pandas import overhead).

Restraints (identical to the 6-domain opt_set protocol, direct at k_edit = 200):
    form   (WT 0 -> target 1)                      upper wall at 6.5 A   (k = k_edit)
    break  (WT 1 -> target 0)                      lower wall at 7.2 A   (k = k_edit)
    keep   (WT 1, target 1)                        upper wall at 6.7 A   (k = k_keep)
    absent (WT 0, target 0, crystal d <= 9.5 A)    lower wall at 6.7 A   (k = k_keep)
    bb.pdb (protein N, CA, C, O)                   harmonic k = k_bb to crystal

Writes under SYSDIR:
    fixed.pdb                                      B = 1 on protein atoms (min0)
    bb.pdb                                         B = k_bb on protein N, CA, C, O (min1/min2)
    plan.tsv                                       variant  action(run|copy)  source_variant
    runs/<variant>/k<NNN>/colvars.in               (for cage, step3, step4a)
    runs/<variant>/k<NNN>/restraints.summary       (for every variant)

Usage:
    cts_restraints.py DMS_ID SYSTEM SYSDIR [--variants "free cage step3 step4a"]
                      [--k-edit 200] [--k-keep 2] [--k-bb 1]
"""
import argparse
import csv
import os
import re
import sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AA = "ARNDCQEGHILKMFPSTWYV"
AA3 = {
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'HSD', 'HSE', 'HSP',
    'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL',
}
AA3to1 = dict(
    ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H',
    HSD='H', HSE='H', HSP='H', ILE='I', LEU='L', LYS='K', MET='M', PHE='F', PRO='P',
    SER='S', THR='T', TRP='W', TYR='Y', VAL='V',
)
BB = {'N', 'CA', 'C', 'O'}
RC, FORM_WALL, BREAK_WALL, KEEP_WALL, ABSENT_WALL, ABSENT_MAX = 6.7, 6.5, 7.2, 6.7, 6.7, 9.5
SYS_RE = re.compile(r'^protein_res(\d+)_([A-Z]{3})_mutated$')


def parse_site_list(val):
    if not val or not val.strip():
        return []
    return [int(tok.split(':')[0]) for tok in val.strip().split()]


def parse_nb_list(val):
    if not val or not val.strip():
        return []
    out = []
    for tok in val.strip().split():
        pair, kind, _ = tok.split(':')
        u, v = pair.split('-')
        out.append((int(u), int(v), kind))
    return out


def build_target_map(wt_cmap, res_i, row, variant):
    t = wt_cmap.copy()
    if variant == 'cage':
        return t
    if variant == 'step3':
        for j in parse_site_list(row.get('broken', '')):
            t[res_i, j] = t[j, res_i] = 0
        for j in parse_site_list(row.get('formed', '')):
            t[res_i, j] = t[j, res_i] = 1
        return t
    if variant == 'step4a':
        for j in parse_site_list(row.get('broken4', '')):
            t[res_i, j] = t[j, res_i] = 0
        for j in parse_site_list(row.get('formed4', '')):
            t[res_i, j] = t[j, res_i] = 1
        for u, v, kind in parse_nb_list(row.get('nb_changed', '')):
            val = 0 if kind == 'b' else 1
            t[u, v] = t[v, u] = val
        return t
    raise ValueError(f'Unknown variant: {variant}')


def bb_k_of(path):
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')):
            try:
                b = float(l[60:66])
            except ValueError:
                continue
            if b > 0:
                return b
    return float('nan')


def write_marked(path, lines, idx_set, value):
    keep = set(idx_set)
    with open(path, 'w') as f:
        for i, l in enumerate(lines, start=1):
            b = f'{value:6.2f}' if i in keep else '  0.00'
            f.write(l[:60] + b + l[66:])
        f.write('END\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('did', help='DMS_id (e.g. SPTN1_CHICK_Tsuboyama_2023_1TUD)')
    ap.add_argument('system', help='protein_wt or protein_res<resid>_<MUT3>_mutated')
    ap.add_argument('sysdir', help='system working directory containing <system>_autopsf_wb_ionized.pdb')
    ap.add_argument('--variants', default='free cage step3 step4a')
    ap.add_argument('--k-edit', type=float, default=200.0)
    ap.add_argument('--k-keep', type=float, default=2.0)
    ap.add_argument('--k-bb', type=float, default=1.0)
    a = ap.parse_args()

    want = [v for v in a.variants.split() if v]
    k_tag = f'k{int(round(a.k_edit)):03d}'

    # Load crystal distance matrix and WT sequence
    Z = np.load(os.path.join(ROOT, 'inputs', 'invnet', a.did + '.npz'))
    D, seq = Z['D'], Z['seq']
    N = len(seq)
    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2
    wt_cmap = ((D <= RC) & sep).astype(np.uint8)
    iu = np.triu_indices(N, k=2)
    w_u, d_u = wt_cmap[iu].astype(bool), D[iu]

    # Identify WT vs mutant and find its step4a row
    is_wt = (a.system == 'protein_wt')
    mut_row = None
    res_i = -1
    if is_wt:
        sys_vars = [v for v in want if v in ('free', 'cage')]
    else:
        m = SYS_RE.match(a.system)
        if not m:
            sys.exit(f'{a.did}/{a.system}: unrecognised system directory name')
        res_i = int(m.group(1)) - 1
        mut1 = AA3to1[m.group(2)]
        wt1_expected = AA[int(seq[res_i])]
        csv_path = os.path.join(ROOT, 'inputs', 'step4a', a.did + '.csv')
        with open(csv_path, newline='') as f:
            for r in csv.DictReader(f):
                if int(r['res']) == res_i and r['mut'] == mut1:
                    if r['wt'] != wt1_expected:
                        sys.exit(f'{a.did}/{a.system}: wt mismatch csv={r["wt"]} invnet={wt1_expected}')
                    mut_row = r
                    break
        if mut_row is None:
            sys.exit(f'{a.did}/{a.system}: (res={res_i}, mut={mut1}) not found in {csv_path}')
        sys_vars = [v for v in want if v in ('free', 'cage', 'step3', 'step4a')]

    # Parse solvated PDB for 1-based atom indices
    solv = os.path.join(a.sysdir, f'{a.system}_autopsf_wb_ionized.pdb')
    lines = [l for l in open(solv) if l.startswith(('ATOM', 'HETATM'))]
    cb_index, prot_idx, bb_idx = {}, [], []
    for i, l in enumerate(lines, start=1):
        resn, name = l[17:20].strip(), l[12:16].strip()
        if resn not in AA3:
            continue
        resid = int(l[22:26])
        prot_idx.append(i)
        if name in BB:
            bb_idx.append(i)
        if 1 <= resid <= N and (name == 'CB' or (name == 'CA' and resn == 'GLY')):
            cb_index.setdefault(resid, i)
    if len(cb_index) != N:
        sys.exit(f'{a.did}/{a.system}: found {len(cb_index)} Cb/Ca sites, expected {N}')

    # Write shared restraint PDBs
    fixed_path = os.path.join(a.sysdir, 'fixed.pdb')
    if not os.path.exists(fixed_path):
        write_marked(fixed_path, lines, prot_idx, 1.0)
    bb_path = os.path.join(a.sysdir, 'bb.pdb')
    if not os.path.exists(bb_path) or abs(bb_k_of(bb_path) - a.k_bb) > 1e-9:
        write_marked(bb_path, lines, bb_idx, a.k_bb)

    # Generate Colvars & exact dedup plan
    seen_targets = []  # list of (variant_name, target_uint8_array) for runnable Colvars variants
    plan_lines = []

    for v in sys_vars:
        vdir = os.path.join(a.sysdir, 'runs', v, k_tag)
        os.makedirs(vdir, exist_ok=True)
        if v == 'free':
            with open(os.path.join(vdir, 'restraints.summary'), 'w') as f:
                f.write('variant\tfree\nn_colvars\t0\n')
            plan_lines.append('free\trun\t-')
            continue

        target = build_target_map(wt_cmap, res_i, mut_row, v)
        t_u = target[iu].astype(bool)
        groups = {
            'form':   (np.where(~w_u & t_u)[0],                      'upper', FORM_WALL,   a.k_edit),
            'break':  (np.where(w_u & ~t_u)[0],                      'lower', BREAK_WALL,  a.k_edit),
            'keep':   (np.where(w_u & t_u)[0],                       'upper', KEEP_WALL,   a.k_keep),
            'absent': (np.where(~w_u & ~t_u & (d_u <= ABSENT_MAX))[0], 'lower', ABSENT_WALL, a.k_keep),
        }

        # Check exact duplicate against earlier runnable variants of this system
        twin = None
        for prev_v, prev_t in seen_targets:
            if np.array_equal(target, prev_t):
                twin = prev_v
                break

        summary = []
        out = [
            f'# Colvars: flat-bottom Cb-Cb walls for {a.did}/{a.system} / {v}\n'
            'colvarsTrajFrequency 0\ncolvarsRestartFrequency 0\n'
        ]
        names = {}
        for g, (sel, side, wall, k) in groups.items():
            names[g] = []
            if twin is None:
                for p in sel:
                    ii, jj = int(iu[0][p]), int(iu[1][p])
                    cv = f'{g}_{ii+1}_{jj+1}'
                    names[g].append(cv)
                    out.append(
                        f'colvar {{\n  name {cv}\n  width 1.0\n'
                        f'  distance {{\n    group1 {{ atomNumbers {cb_index[ii+1]} }}\n'
                        f'    group2 {{ atomNumbers {cb_index[jj+1]} }}\n  }}\n}}\n'
                    )
            summary.append((g, len(sel), side, wall, k))

        with open(os.path.join(vdir, 'restraints.summary'), 'w') as f:
            f.write(f'variant\t{v}\nn_colvars\t{sum(n_ for _, n_, _, _, _ in summary)}\n')
            for g, n_, side, wall, k in summary:
                f.write(f'{g}\t{n_}\t{side}\t{wall}\t{k}\n')

        if twin is not None:
            plan_lines.append(f'{v}\tcopy\t{twin}')
            continue

        for g, (sel, side, wall, k) in groups.items():
            if not names[g]:
                continue
            key = 'upperWalls' if side == 'upper' else 'lowerWalls'
            const = 'upperWallConstant' if side == 'upper' else 'lowerWallConstant'
            out.append(
                f'harmonicWalls {{\n  name w_{g}\n  colvars {" ".join(names[g])}\n'
                f'  {key} {" ".join([f"{wall}"] * len(names[g]))}\n  {const} {k}\n}}\n'
            )
        with open(os.path.join(vdir, 'colvars.in'), 'w') as f:
            f.write('\n'.join(out))
        seen_targets.append((v, target))
        plan_lines.append(f'{v}\trun\t-')

    with open(os.path.join(a.sysdir, 'plan.tsv'), 'w') as f:
        f.write('\n'.join(plan_lines) + '\n')


if __name__ == '__main__':
    main()
