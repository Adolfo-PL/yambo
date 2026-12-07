#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
plot_wwind.py -- absorption of the full BSE and of the BSEWWind window models (jobs/wwind.sh),
top panel the spectra, bottom panel each window minus the full BSE.

Run it in prod/:   python plot_wwind.py
Everything you may want to change is in the SETTINGS block below.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ======================= SETTINGS: edit here =======================

TITLE   = 'WS2: full BSE vs window model of W (BSEWWind)'
EMIN    = 2.2            # x axis from (eV)
EMAX    = 3.3            # x axis to (eV)
GAP     = 2.9238         # dotted line "QP gap" (set to None to hide it)
REF     = 'o-bse_ref.alpha_q1_diago_bse'   # the full BSE: the bottom panel is each curve minus this one
OUT     = 'wwind.png'

# One line per curve:  (file, column, label, colour, line style, line width)
#   column: in Yambo o-* files, 1 = Im alpha (the absorption)
#   colour: any matplotlib name ('black', 'tab:blue', ...) or a hex code ('#2a78d6')
#   line style: '-' solid, '--' dashed, '-.' dash-dot, ':' dotted
# Put a # in front of a line to leave that curve out; remove the # to put it back.

CURVES = [
    ('o-bse_ref.alpha_q1_diago_bse',  1, 'full BSE',          'black',      '-',  3.0),
    ('o-ww0p5.alpha_q1_diago_bse',    1, 'window 0.5 eV',     'tab:orange', ':',  1.8),
    ('o-ww0p75.alpha_q1_diago_bse',   1, 'window 0.75 eV',    'tab:green',  '--', 1.8),
    ('o-ww1p0.alpha_q1_diago_bse',    1, 'window 1.0 eV',     'tab:blue',   '-',  1.4),
]

# ===================================================================

ref = np.loadtxt(REF, comments='#')
fig, (ax, axd) = plt.subplots(2, 1, figsize=(10.5, 6.4), sharex=True, gridspec_kw={'height_ratios': [2, 1]})
top = 0.0
for file, col, label, colour, style, width in CURVES:
    try:
        data = np.loadtxt(file, comments='#')
    except OSError:
        print(f'  not found, skipped: {file}')
        continue
    w, y = data[:, 0], data[:, col]
    keep = (w >= EMIN) & (w <= EMAX)
    ax.plot(w[keep], y[keep], label=label, color=colour, ls=style, lw=width)
    axd.plot(w[keep], y[keep] - ref[keep, col], color=colour, ls=style, lw=width)
    top = max(top, y[keep].max())

if GAP is not None:
    for a in (ax, axd):
        a.axvline(GAP, color='k', lw=0.7, ls=':')
    ax.text(GAP + 0.008, top * 1.04, f'QP gap\n{GAP:.3f} eV', fontsize=8, va='top')

axd.axhline(0, color='k', lw=0.5)
ax.set_xlim(EMIN, EMAX)
ax.set_ylim(0, top * 1.1)
ax.set_ylabel(r'Im $\alpha$ (bohr)')
axd.set_ylabel(r'window $-$ full')
axd.set_xlabel(r'$\omega$ (eV)')
ax.set_title(TITLE, fontsize=11)
ax.legend(fontsize=8, loc='upper left', bbox_to_anchor=(1.01, 1.0), frameon=False)
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print('wrote', OUT)
