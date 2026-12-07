#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
plot_proto_spectra.py -- spectra of the kernel models from proto_spectra.dat (jobs/proto_k.sh).
Columns of the .dat (fixed): 1 w, 2 BSE, 3 static Nanoquanta, 4-6 window 0.5/0.75/1.0 eV,
7 swin on all transitions, 8 swin on its window only, 9 bare window model (what swin reproduces),
10 BSE with the exchange on the NGP G of the pole form (--ngp), 11-12 pole form (--npoles, default 4 and 8),
13 BSE with the exchange on all in-plane G of the dump.
All columns are in the same (arbitrary) units, so heights compare directly. The pole form must be
compared with column 10 (its own reference), the other models with column 2.
Everything you may want to change is in the SETTINGS block below.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ======================= SETTINGS: edit here =======================

TITLE = r'WS$_2$, 48$\times$48 k, bands 13-14, DFT energies, TDA: BSE vs kernel models'
DAT   = 'proto_spectra.dat'
XMIN  = 1.2           # eV
XMAX  = 2.0           # eV
OUT   = 'proto_spectra.png'

# Vertical dotted lines (energy, label)
LINES = [
    (1.830521, 'gap (K)'),
]

# One line per curve:  (column, label, colour, line style, width). A # in front leaves it out.
CURVES = [
    (2,  'BSE',                                 'k',          '-',  1.8),
    (3,  'static Nanoquanta',                   'tab:red',    '-',  1.4),
    (12, 'pole form, 8 poles',                  'tab:blue',   '-',  1.4),
    (10, 'BSE, exchange on the 7 G of the poles', 'tab:blue', ':',  1.2),
#   (5,  'window model 0.75 eV',                'tab:green',  '--', 1.2),
#   (8,  'swin, Casida on its window',          'tab:purple', '-',  1.2),
#   (9,  'bare window model (swin reproduces)', 'tab:purple', ':',  1.2),
#   (7,  'swin on all transitions',             'tab:orange', '-',  1.0),
]

# ===================================================================

d = np.loadtxt(DAT)
fig, ax = plt.subplots(figsize=(9.0, 4.4))
keep = (d[:, 0] >= XMIN) & (d[:, 0] <= XMAX)
for col, label, colour, style, width in CURVES:
    ax.plot(d[keep, 0], d[keep, col - 1], label=label, color=colour, ls=style, lw=width)
for x, name in LINES:
    ax.axvline(x, color='k', lw=0.7, ls=':')
    ax.text(x + 0.005, ax.get_ylim()[1] * 0.9, f'{name}\n{x:.3f} eV', fontsize=8, va='top')
ax.set_xlim(XMIN, XMAX)
ax.set_xlabel('Energy (eV)')
ax.set_ylabel('absorption (arb. units, same for all curves)')
ax.set_title(TITLE, fontsize=10)
ax.legend(fontsize=9, frameon=False, loc='upper left')
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print('wrote', OUT)
