#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
plot_exc_kweights.py -- radial k-space profiles of BSE excitons, from the .dat of exc_kweights.py
(jobs/bse_wf.sh). x: energy of the transition shell above the gap (rings of k points around K);
y: mean weight |A_t|^2 per transition of the shell, normalized per state. A 1s state decreases from
K; a 2s state drops to ~0 at its node and rises again.
Everything you may want to change is in the SETTINGS block below.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ======================= SETTINGS: edit here =======================

TITLE = r'WS$_2$, bands 13-14, 24$\times$24 k: exciton weight per transition vs transition energy'
DAT   = 'kweights.dat'      # from jobs/bse_wf.sh, in the folder with SAVE
XMAX  = 0.8           # eV above the gap
LOGY  = False         # True: logarithmic weight axis
OUT   = 'exc_kweights.png'

# One line per curve:  (column, label, colour, line style, width)
#   column 2 = the first state in the .dat (see its header), 3 = the second, ... A # in front leaves it out.
CURVES = [
    (2, 'state 1 (A, 1.337 eV)',        'k',        '-o', 1.6),
    (3, 'state 3 (2nd bright, 1.544 eV)', 'tab:red',  '-o', 1.6),
#   (4, 'state 5',                      'tab:blue', '--o', 1.2),
#   (5, 'state 6',                      'tab:green','--o', 1.2),
]

# ===================================================================

d = np.loadtxt(DAT)
fig, ax = plt.subplots(figsize=(7.5, 4.4))
for col, label, colour, style, width in CURVES:
    keep = d[:, 0] <= XMAX
    ax.plot(d[keep, 0], d[keep, col], style, label=label, color=colour, lw=width, ms=4)
ax.set_xlim(-0.02, XMAX)
if LOGY:
    ax.set_yscale('log')
ax.set_xlabel('transition energy above the gap (eV)  [rings of k around K]')
ax.set_ylabel(r'mean $|A_t|^2$ per transition (normalized)')
ax.set_title(TITLE, fontsize=10)
ax.legend(fontsize=9, frameon=False)
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print('wrote', OUT)
