#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
swin_spectra.py DUMP OUT.dat [ETA]

The window-fitted static kernel (swin of proto_kernels.py) on several windows, whether or not its
fit is exact, against the window model of W with the same window, for a table and a figure.
swin: f = (v_S^+)^H W_SS v_S^+ (static two-point kernel fitted on the W of the window S only).
  "all"    : Casida with that kernel on every transition (what a TDDFT kernel would do);
  "S only" : the same kernel with every transition outside S left out (not a TDDFT kernel).
Prints per window: transitions in S, rank of their pair functions, residual of the fit inside S,
|Kf|/|W| outside S, and the lowest bright states of each model (proto_kernels.report format).

Writes OUT.dat, Lorentzian-broadened (ETA, default 0.05 eV), same units for all columns:
  1 w  2 BSE  3 static Nanoquanta, then three columns per window D of WINDOWS (0.5, 0.75, 0.85, 1.0):
  swin all, swin S only, window model of W (as BSEWWind): 4-6 for 0.5 eV, 7-9 for 0.75, 10-12 for 0.85,
  13-15 for 1.0
The header names every column. proto_io.py and proto_kernels.py (same folder) are imported unchanged.
"""
import sys, time
import numpy as np
from proto_io import Dump, states, spectrum
from proto_kernels import report, window_W, SV_TOL

WINDOWS = (0.5, 0.75, 0.85, 1.0)   # eV above the lowest transition


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    dump, out = sys.argv[1], sys.argv[2]
    eta = float(sys.argv[3]) if len(sys.argv) == 4 else 0.05
    t0 = time.time()
    D = Dump(dump)
    H = np.diag(D.E) + D.X
    B = D.v * D.s[None, :]
    cols, names = [], []

    def add(name, E, f):
        cols.append((E, f)); names.append(name.replace(' ', '_'))

    print(f'{dump}: transitions {D.n}, G {D.ng}, gap {D.gap:.4f} eV')
    print('lowest bright states: E [eV] (binding gap - E, strength / BSE lowest bright)')
    Eb, Ab, fb = states(D.H0, D.dip, D.s)
    f_ref = fb[np.flatnonzero(fb > 0.01 * fb.max())[0]]
    report('BSE', Eb, fb, D.gap, f_ref); add('BSE', Eb, fb)
    U, sv, Vh = np.linalg.svd(B, full_matrices=False)
    r = int((sv > SV_TOL * sv[0]).sum())
    P = Vh[:r].conj().T @ Vh[:r]
    E, A, f = states(H + P @ D.W @ P, D.dip, D.s)
    report(f'static Nanoquanta (rank {r})', E, f, D.gap, f_ref); add('static Nanoquanta', E, f)
    del P

    print('\n  window  N_S  rank  residual_in_S  |Kf|/|W|_outside')
    for dw in WINDOWS:
        S = D.E < D.gap + dw
        Us, ss, Vs = np.linalg.svd(B[:, S], full_matrices=False)
        rs = int((ss > SV_TOL * ss[0]).sum())
        Bp = (Vs[:rs].conj().T / ss[:rs][None, :]) @ Us[:, :rs].conj().T
        Kf = B.conj().T @ (Bp.conj().T @ D.W[np.ix_(S, S)] @ Bp) @ B
        res = np.linalg.norm(Kf[np.ix_(S, S)] - D.W[np.ix_(S, S)]) / np.linalg.norm(D.W[np.ix_(S, S)])
        outr = np.linalg.norm(Kf[np.ix_(~S, ~S)]) / max(np.linalg.norm(D.W[np.ix_(~S, ~S)]), 1e-300)
        print(f'  {dw:5.2f}  {S.sum():5d}  {rs:4d}  {res:13.2f}  {outr:.2e}')
        E, A, f = states(H + Kf, D.dip, D.s)
        report(f'    swin {dw} eV, all transitions', E, f, D.gap, f_ref); add(f'swin {dw} all', E, f)
        Sx = np.ix_(S, S)
        E, A, f = states((H + Kf)[Sx], D.dip[S], D.s[S])
        report(f'    swin {dw} eV, S only', E, f, D.gap, f_ref); add(f'swin {dw} S only', E, f)
        S2, Wm, kept = window_W(D, dw, 'cross')
        E, A, f = states(H + Wm, D.dip, D.s)
        report(f'    window model {dw} eV', E, f, D.gap, f_ref); add(f'window {dw}', E, f)
        del Kf, Wm

    w = np.arange(max(0.0, D.gap - 1.2), D.gap + 1.2, 0.002)
    data = np.column_stack([w] + [spectrum(E, f, w, eta) for E, f in cols])
    hdr = (f'{dump}: transitions {D.n}, G {D.ng}, gap {D.gap:.6f} eV, broadening {eta} eV\n'
           + 'columns: 1 w_eV  ' + '  '.join(f'{i + 2} {nm}' for i, nm in enumerate(names)))
    np.savetxt(out, data, fmt='%.6e', header=hdr)
    print(f'wrote {out} ({len(names)} columns after w), {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
