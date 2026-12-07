#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
plot_exc_kweights.py -- the k-space shape of BSE excitons, from kweights.dat (jobs/bse_wf.sh).

An exciton is a sum of electron-hole transitions at k points near K, each with a weight |A_t|^2
(they add up to 1): its wavefunction in momentum space. kweights.dat groups the transitions into
rings of k points around K (all transitions of a ring have the same energy above the gap).

x axis: distance from K. For parabolic bands E - E_gap is proportional to |k - K|^2, so
sqrt(E - E_gap) is proportional to |k - K| (x = 0 is K itself; each dot is one ring).
Top panel: the weight of one transition of the ring (normalized to the largest), like |psi(k)|^2.
Bottom panel: the weight of the whole ring (one transition x number of transitions), like the
radial probability: where the exciton actually is. Each curve sums to 1.
Reading: 1s = one hump starting at K; 2s = largest at K, a zero (the radial node), a second hump;
p-like = zero at K (angular node), one hump away from K (dark at q = 0).
Everything you may want to change is in the SETTINGS block below.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ======================= SETTINGS: edit here =======================

TITLE = r'WS$_2$, bands 13-14, 48$\times$48 k: excitons in momentum space'
DAT   = 'kweights.dat'
XMAX  = 0.8           # sqrt(eV): rings up to E - E_gap = XMAX^2
OUT   = 'exc_kweights.png'

# One line per curve:  (column, label, colour, line style, width)
#   column 2 = state 1 of the .dat, 3 = state 2, ... (state n is column n+1). A # in front leaves it out.
CURVES = [
    (2,  '1s, 1.337 eV (bright)',      'k',          '-o',  1.8),
    (8,  '2s, 1.595 eV (bright)',      'tab:red',    '-o',  1.8),
    (4,  '2p-like, 1.532 eV (dark)',   'tab:blue',   '--o', 1.3),
#   (14, 's, 1.663 eV (bright)',       'tab:green',  '-o',  1.3),
]

# ===================================================================

d = np.loadtxt(DAT)
x = np.sqrt(np.maximum(d[:, 0], 0.0))
ntr = d[:, 1]
keep = x <= XMAX
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 7.0), sharex=True)
for col, label, colour, style, width in CURVES:
    per = d[:, col]
    ring = per * ntr
    ring = ring / ring.sum()
    ax1.plot(x[keep], per[keep], style, label=label, color=colour, lw=width, ms=4)
    ax2.plot(x[keep], ring[keep], style, label=label, color=colour, lw=width, ms=4)
ax1.set_ylabel(r'one transition: $|A_t|^2$ (normalized)')
ax2.set_ylabel(r'whole ring: $\sum_{t\,\in\,\mathrm{ring}} |A_t|^2$')
ax2.set_xlabel(r'distance from K:  $\sqrt{E_t - E_{gap}}$  ($\sqrt{\mathrm{eV}}$, $\propto |k-K|$)')
ax1.set_title(TITLE, fontsize=10)
ax1.legend(fontsize=9, frameon=False)
for ax in (ax1, ax2):
    ax.set_xlim(-0.02, XMAX)
    ax.set_ylim(bottom=0)
fig.tight_layout()
fig.savefig(OUT, dpi=200)
print('wrote', OUT)
