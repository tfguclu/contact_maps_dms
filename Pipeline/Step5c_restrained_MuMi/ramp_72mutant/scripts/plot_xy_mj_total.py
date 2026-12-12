#!/usr/bin/env python3
"""Simple static XY scatter grids of mj_total vs experimental ddG for every (stage, arm, k).

Writes:
  results/fig_xy_mj_total_min1.png   (3 rows [k=10,50,200] x 6 cols [arms], min1)
  results/fig_xy_mj_total_min2.png   (3 rows [k=10,50,200] x 6 cols [arms], min2)

Usage: ../env/bin/python scripts/plot_xy_mj_total.py
"""
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
A = pd.read_csv(os.path.join(ROOT, 'results', 'analysis.csv'))
mut = A[A.kind == 'mut'].copy()

ARMS = [
    ('free',        'Free'),
    ('cage',        'Cage'),
    ('step3',       'Step 3'),
    ('step4a',      'Step 4a'),
    ('step3_shuf',  'Step 3 (shuf)'),
    ('step4a_shuf', 'Step 4a (shuf)'),
]
RUNGS = [10, 50, 200]

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'],
    'font.size': 9.5,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.linewidth': 0.85,
})

xmin, xmax = -3.2, 5.6
ymin = min(-4.8, float(np.floor(mut.mj_total.min() - 0.3)))
ymax = max(6.2, float(np.ceil(mut.mj_total.max() + 0.3)))

for stg, stg_title in [
    ('min1', 'mj_total vs. Experimental ΔΔG — min1 (walls ON)'),
    ('min2', 'mj_total vs. Experimental ΔΔG — min2 (walls released)'),
]:
    fig, axes = plt.subplots(
        len(RUNGS), len(ARMS),
        figsize=(18.0, 9.4), dpi=220,
        sharex=True, sharey=True,
        gridspec_kw=dict(left=0.052, right=0.988, top=0.90, bottom=0.075, wspace=0.14, hspace=0.16),
    )

    for r_idx, k in enumerate(RUNGS):
        for c_idx, (var, arm_title) in enumerate(ARMS):
            ax = axes[r_idx, c_idx]
            sub = mut[(mut.variant == var) & (mut.k_edit == k) & (mut.stage == stg)]

            ax.plot([xmin, xmax], [xmin, xmax], color='#aaaaaa', linestyle='--', linewidth=0.9, zorder=1)
            ax.scatter(
                sub.y_exp, sub.mj_total,
                color='#2b6cb0', s=24, alpha=0.78,
                edgecolor='white', linewidth=0.35, zorder=3,
            )

            slope, intercept = np.polyfit(sub.y_exp, sub.mj_total, 1)
            xline = np.linspace(sub.y_exp.min(), sub.y_exp.max(), 40)
            ax.plot(xline, slope * xline + intercept, color='#111111', linewidth=1.25, zorder=4)

            r_val = stats.pearsonr(sub.mj_total, sub.y_exp)[0]
            mae_val = float(np.abs(sub.mj_total - sub.y_exp).mean())
            ax.text(
                0.05, 0.95,
                f'r = {r_val:.2f}\nMAE = {mae_val:.2f}',
                transform=ax.transAxes, va='top', ha='left', fontsize=8.8,
                bbox=dict(boxstyle='round,pad=0.25', facecolor='white', edgecolor='#dddddd', alpha=0.92),
                zorder=5,
            )

            ax.set_xlim(xmin, xmax)
            ax.set_ylim(ymin, ymax)
            ax.grid(alpha=0.18)

            if r_idx == 0:
                ax.set_title(arm_title, fontsize=10.8, fontweight='bold', pad=8)
            if c_idx == 0:
                ax.set_ylabel(f'k = {k}\n\nmj_total (kcal/mol)', fontsize=9.5, fontweight='bold')
            if r_idx == len(RUNGS) - 1:
                ax.set_xlabel('Experimental ΔΔG (kcal/mol)', fontsize=9.2)

    fig.suptitle(stg_title, fontsize=13.5, fontweight='bold', y=0.965)
    out_path = os.path.join(ROOT, 'results', f'fig_xy_mj_total_{stg}.png')
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    print(f'Saved {out_path}')
