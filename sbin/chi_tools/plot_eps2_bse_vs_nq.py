#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
plot_eps2_bse_vs_nq.py -- Im eps of the BSE and of the static Casida with a Nanoquanta kernel,
from Yambo's o-*.alpha_q1_* files (nqs_exact.sh runs in prod/).

With the slab cutoff (2D) Yambo writes the polarizability per unit area, alpha = L (eps - 1) / (4 pi),
L the cell height (src/setup/check_periodic_directions.F:78-80, src/output/K_OUTPUT.F:102), so the
dielectric function of the slab of height L is
    Im eps = 4 pi Im alpha / L        (columns: 1 Im alpha, 3 Im alpha without e-h interaction)
It depends on L (the layer is averaged over the cell); Im alpha does not.
Everything you may want to change is in the SETTINGS block below.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ======================= SETTINGS: edit here =======================

TITLE = r'Monolayer WS$_2$, 24$\times$24 k, bands 13-14, DFT energies, TDA: BSE vs Nanoquanta kernel'
L     = 37.79452      # cell height (bohr): "Alat factors" (3rd) of the r- file
XMIN  = 1.0           # eV
XMAX  = 2.9           # eV
OUT   = 'eps2_bse_vs_nq.png'

# Vertical dotted lines (energy, label)
LINES = [
    (1.861443, 'gap (K)'),
]

# One line per curve:  (file, column, label, colour, line style, line width)
#   column 1 = Im alpha (with e-h), 3 = Im alpha_o (independent particles). Put a # in front to leave it out.
CURVES = [
    ('prod/o-nqr1200_b13_14_ks_ref.alpha_q1_diago_bse', 1, 'BSE',                                  'k',        '-',  1.6),
    ('prod/o-nqr1200_b13_14_ks_cas.alpha_q1_diago_bse', 1, 'Casida, Nanoquanta kernel (nqs-res)',  'tab:red',  '-',  1.6),
#   ('prod/o-nqra1200_b13_14_ks_cas.alpha_q1_diago_bse', 1, 'Casida, Nanoquanta 1/Phi (nqsa-res)', 'tab:green', '-', 1.2),
    ('prod/o-nqr1200_b13_14_ks_ref.alpha_q1_diago_bse', 3, 'independent particles',                'tab:gray', '--', 1.2),
]

# ===================================================================

fig, ax = plt.subplots(figsize=(9.5, 4.4))
for file, col, label, colour, style, width in CURVES:
    try:
        d = np.loadtxt(file, comments='#')
    except OSError:
        print(f'  not found, skipped: {file}')
        continue
    keep = (d[:, 0] >= XMIN) & (d[:, 0] <= XMAX)
    ax.plot(d[keep, 0], 4 * np.pi * d[keep, col] / L, label=label, color=colour, ls=style, lw=width)

for x, name in LINES:
    ax.axvline(x, color='k', lw=0.7, ls=':')
    ax.text(x + 0.01, ax.get_ylim()[1] * 0.55, f'{name}\n{x:.3f} eV', fontsize=8, va='top')

ax.set_xlim(XMIN, XMAX)
ax.set_xlabel('Energy (eV)')
ax.set_ylabel(r'Im $\varepsilon$')
ax.set_title(TITLE, fontsize=10)
ax.legend(fontsize=9, frameon=False, loc='upper left')
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print('wrote', OUT)
