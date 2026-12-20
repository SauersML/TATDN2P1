#!/usr/bin/env python3
"""Reproduce Figure 3 (figures/tatdn2p1_people.png) from data/gnomad_chrx_controls.tsv.

Plots observed vs expected loss-of-function (stop-gained + frameshift) variants in
gnomAD v4.1 genomes across chrX pseudogenes (dead + few, n=487), working chrX genes
(living + known, n=185), and TATDN2P1 (0 observed vs 24.2 expected after applying the
+-50 kb noncoding local mutation factor of 0.782; 95% Poisson upper bound = 3.69).
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'data' / 'gnomad_chrx_controls.tsv'
OUT_PNG = ROOT / 'figures' / 'tatdn2p1_people.png'

pseudo_x, pseudo_y = [], []
living_x, living_y = [], []
tat_x, tat_y = None, None

with DATA.open() as f:
    for row in csv.DictReader(f, delimiter='\t'):
        kind = row['kind']
        obs = float(row['lof_obs'])
        exp = float(row['lof_exp_unscaled'])
        if kind == 'cand':
            tat_x = float(row['lof_exp_local_scaled'])
            tat_y = obs
        elif kind in ('dead', 'few'):
            pseudo_x.append(exp)
            pseudo_y.append(obs)
        elif kind in ('living', 'known'):
            living_x.append(exp)
            living_y.append(obs)

assert tat_x is not None and abs(tat_x - 24.166) < 0.05

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

fig = plt.figure(figsize=(16, 11), dpi=100, facecolor='white')
ax = fig.add_axes([0.13, 0.15, 0.82, 0.80], facecolor='white')

# Diagonal seen = expected
ax.plot([0, 60], [0, 60], color='#1d1d1f', lw=2.5, linestyle=(0, (6, 5)), zorder=1)

# Controls
ax.scatter(pseudo_x, pseudo_y, s=62, color='#b23a3a', alpha=0.50, edgecolors='none', zorder=2)
ax.scatter(living_x, living_y, s=62, color='#1d1d1f', alpha=0.55, edgecolors='none', zorder=3)

# TATDN2P1 with 95% Poisson CI [0, 3.6889]
pois_hi_0 = 3.6889
ax.plot([tat_x, tat_x], [0, pois_hi_0], color='#2b5fa8', lw=4.5, zorder=4)
ax.plot([tat_x - 1.3, tat_x + 1.3], [pois_hi_0, pois_hi_0], color='#2b5fa8', lw=4.5, zorder=4)
ax.scatter([tat_x], [tat_y], s=420, color='#2b5fa8', edgecolors='white', linewidths=3.0, zorder=5)

# Clean direct annotations
ax.annotate(
    'TATDN2P1\n(0 of 24.2)',
    xy=(tat_x + 1.1, 4.5),
    xytext=(48.0, 17.5),
    fontsize=28,
    fontweight='bold',
    color='#2b5fa8',
    ha='center',
    va='center',
    arrowprops=dict(arrowstyle='->', color='#2b5fa8', lw=3.0, connectionstyle='arc3,rad=0.06'),
    zorder=6,
)

ax.text(44.0, 44.5, 'seen = expected', fontsize=24, color='#1d1d1f', rotation=35.5, ha='center', va='bottom')
ax.text(71.0, 46.5, 'other chrX\npseudogenes', fontsize=26, color='#b23a3a', fontweight='bold', ha='left', va='center')
ax.text(71.0, 23.0, 'working\nchrX genes', fontsize=26, color='#1d1d1f', fontweight='bold', ha='left', va='center')

ax.set_xlim(0, 95)
ax.set_ylim(-1, 60)
ax.set_xticks([0, 20, 40, 60, 80])
ax.set_yticks([0, 20, 40, 60])
ax.tick_params(axis='both', which='major', labelsize=25, length=8, width=2.2, colors='#1d1d1f', pad=8)
ax.set_xlabel('stop or frameshift variants expected if the gene were useless', fontsize=26, color='#1d1d1f', labelpad=14)
ax.set_ylabel('seen in people (gnomAD)', fontsize=26, color='#1d1d1f', labelpad=14)

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_linewidth(2.2)
ax.spines['bottom'].set_linewidth(2.2)
ax.spines['left'].set_color('#1d1d1f')
ax.spines['bottom'].set_color('#1d1d1f')

fig.savefig(OUT_PNG, dpi=100, facecolor='white')
print(f'Wrote {OUT_PNG} (pseudo={len(pseudo_x)}, living={len(living_x)}, TATDN2P1=({tat_x:.2f}, {tat_y:.0f}))')
