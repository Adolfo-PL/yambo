#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
proto_spectra.py DUMP OUT.dat [ETA] [--ngp=N] [--npoles=4,8] [--g3d=N1,N2,...] [--xfull] [--w0sc]

Spectra of the kernel models of proto_kernels.py on one prototype dump (BSEChiOut= "nqs-res" export
with YAMBO_CHI_PROTO_DUMP, see proto_io.py), for figures: the TDA BSE of the dump, the static
Nanoquanta kernel, the window model of W (as BSEWWind), the window-fitted static kernel (swin) and the
pole form of the exact kernel. The model matrices are those of proto_kernels.py (same formulas, its
functions only print, so the few lines that build each matrix are repeated here); proto_io.py and
proto_kernels.py are imported unchanged (they live in the same folder).

Writes OUT.dat: w [eV], then one column per model, Lorentzian-broadened (ETA, default 0.05 eV) with
the same units for all (proto_io.spectrum); the header names the columns. The layout is fixed:
  1 w  2 BSE  3 static Nanoquanta  4-6 window 0.5/0.75/1.0 eV  7 swin on all transitions
  8 swin, Casida on its window only  9 bare window model (what swin reproduces)
  10 BSE with the exchange on the NGP G of the pole form  11-12 pole form, NPOLES poles (default 4, 8)
  13 BSE with the exchange on all in-plane G of the dump
  14, 15, ... with --g3d: BSE with the exchange on the first N1, N2, ... 3D G of the dump (in-plane and
  out-of-plane), each N raised to the next closed shell of |G|; the last of them uses all the dump's G
  if N >= its size (that one is the BSE of column 2)
(a model that cannot be built, e.g. swin without a full-rank window, gets a zero column). Prints the lowest bright
states of each model, as proto_kernels.py does: E (gap - E, strength / reference lowest bright).
The pole form is compared with its own reference: the BSE with the exchange on the same NGP in-plane G.
--ngp=N: in-plane G of the pole form (default 7, as proto_kernels.py); it must close a star of G
(hexagonal: 7, 13, 19, 31, 37, ...): the run stops otherwise, and lists the closed sizes available.
--xfull: the pole-form Casida takes the exchange v on all the dump's G (as the BSE of column 2) instead of
the NGP G of the kernel; columns 11-12 are then compared with the full BSE (f_xc itself holds no v: it is
chi0^-1 - P^-1 with P the exchange-free response). Column 10 stays the NGP-G reference.
--w0sc: the frequency w0 of the pole form's static background is found self-consistently for each pole
count (the lowest bright state of its Casida equals w0, solved by secant steps; printed), instead of the
lowest bright state of the NGP-G reference BSE. No BSE energy is used.
--npoles=a,b: the two pole counts of columns 11-12. The exchange of the BSE written from the dump's
vertices on all its G is compared with the dump's own exchange (a check of the formula used here).
"""
import sys, time
import numpy as np
from proto_io import Dump, states, spectrum
from proto_kernels import report, window_W, NGP, SV_TOL

WINDOWS = (0.5, 0.75, 1.0)      # eV: window model of W (BSEWWind, 'cross')
SWIN = (0.2, 0.3, 0.5, 0.75)    # eV: candidate windows of swin; the largest with full rank is used
NPOLES = (4, 8)


def main():
    opts = dict(a[2:].split('=', 1) for a in sys.argv[1:] if a.startswith('--') and '=' in a)
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    if len(args) not in (2, 3) or set(opts) - {'ngp', 'npoles', 'g3d'}:
        sys.exit(__doc__)
    dump, out = args[0], args[1]
    eta = float(args[2]) if len(args) == 3 else 0.05
    ngp = int(opts.get('ngp', NGP))
    npoles = tuple(int(x) for x in opts.get('npoles', ','.join(map(str, NPOLES))).split(','))
    g3d = [int(x) for x in opts['g3d'].split(',')] if 'g3d' in opts else []
    xfull = '--xfull' in sys.argv[1:]
    w0sc = '--w0sc' in sys.argv[1:]
    if any(a.startswith('--') and '=' not in a and a not in ('--xfull', '--w0sc') for a in sys.argv[1:]):
        sys.exit(__doc__)
    if len(npoles) != 2:
        sys.exit('--npoles takes two counts, e.g. --npoles=8,16')
    t0 = time.time()
    D = Dump(dump)
    print(f'{dump}: transitions {D.n}, G {D.ng}, gap {D.gap:.4f} eV  ({time.time() - t0:.0f} s)')
    H = np.diag(D.E) + D.X
    cols, names = [], []

    def add(name, E, f, ref_f, gap=None):
        report(name, E, f, D.gap if gap is None else gap, ref_f)
        cols.append((E, f)); names.append(name.replace(' ', '_'))

    # 1. the TDA BSE of the dump (exchange on the dump's G)
    Eb, Ab, fb = states(D.H0, D.dip, D.s)
    f_ref = fb[np.flatnonzero(fb > 0.01 * fb.max())[0]]
    print('lowest bright states: E [eV] (binding gap - E, strength / reference lowest bright)')
    add('BSE', Eb, fb, f_ref)

    # 2. static Nanoquanta (nqs-res): Kf = P W P, P the projector on the row space of v S
    B = D.v * D.s[None, :]
    U, sv, Vh = np.linalg.svd(B, full_matrices=False)
    r = int((sv > SV_TOL * sv[0]).sum())
    P = Vh[:r].conj().T @ Vh[:r]
    E, A, f = states(H + P @ D.W @ P, D.dip, D.s)
    print(f'  (static Nanoquanta: rank {r} of {D.n})')
    add('static Nanoquanta', E, f, f_ref)
    del P

    # 3. window model of W, 'cross' (= BSEWWind): W dropped only between two transitions outside S
    for dw in WINDOWS:
        S, Wm, kept = window_W(D, dw, 'cross')
        E, A, f = states(H + Wm, D.dip, D.s)
        print(f'  (window {dw} eV: N_S {S.sum()}, W elements kept {kept:.1%})')
        add(f'window {dw} eV', E, f, f_ref)

    # 4. swin: static kernel fitted on S only, f = (v_S^+)^H W_SS v_S^+; the largest window with full rank
    best = None
    for dw in SWIN:
        S = D.E < D.gap + dw
        Us, ss, Vs = np.linalg.svd(B[:, S], full_matrices=False)
        rs = int((ss > SV_TOL * ss[0]).sum())
        print(f'  (swin candidate {dw} eV: N_S {S.sum()}, rank {rs})')
        if rs == S.sum():
            best = (dw, S, Us, ss, Vs, rs)
    if best is None:                       # keep the column layout fixed: three empty swin columns
        print('  (swin: no candidate window has full rank: its three columns are zero)')
        for nm in ('swin_none_all', 'swin_none_S_only', 'bare_window_none'):
            cols.append((np.array([0.0]), np.array([0.0]))); names.append(nm)
    else:
        dw, S, Us, ss, Vs, rs = best
        Bp = (Vs[:rs].conj().T / ss[:rs][None, :]) @ Us[:, :rs].conj().T
        Kf = B.conj().T @ (Bp.conj().T @ D.W[np.ix_(S, S)] @ Bp) @ B
        res = np.linalg.norm(Kf[np.ix_(S, S)] - D.W[np.ix_(S, S)]) / np.linalg.norm(D.W[np.ix_(S, S)])
        outr = np.linalg.norm(Kf[np.ix_(~S, ~S)]) / np.linalg.norm(D.W[np.ix_(~S, ~S)])
        print(f'  (swin window {dw} eV: N_S {S.sum()}, residual in S {res:.2e}, |Kf|/|W| outside S {outr:.2e})')
        E, A, f = states(H + Kf, D.dip, D.s)
        add(f'swin {dw} eV, all transitions', E, f, f_ref)
        Sx = np.ix_(S, S)
        E, A, f = states((H + Kf)[Sx], D.dip[S], D.s[S])
        add(f'swin {dw} eV, Casida on S only', E, f, f_ref)
        # the model swin reproduces: W only inside S, the rest independent ('bare')
        S2, Wm, kept = window_W(D, dw, 'bare')
        E, A, f = states(H + Wm, D.dip, D.s)
        add(f'bare window {dw} eV', E, f, f_ref)
        del Kf

    # 5. pole form of the exact kernel on NGP in-plane G (proto_kernels.poles, background at w0 = E_1s)
    t1 = time.time()
    Gin = np.flatnonzero(abs(D.g[:, 2]) < 1e-5)                  # in-plane G of the dump, by |G|
    gn = np.linalg.norm(D.g[Gin], axis=1)
    closed = [k for k in range(1, len(Gin) + 1) if k == len(Gin) or gn[k] - gn[k - 1] > 1e-4 * max(gn[k], 1e-12)]
    print(f'  (in-plane G in the dump: {len(Gin)}; closed stars at {closed[:12]}{" ..." if len(closed) > 12 else ""})')
    if ngp not in closed:
        sys.exit(f'!!! --ngp={ngp} does not close a star of in-plane G (or exceeds the {len(Gin)} in the dump): use one of {closed}')
    G = Gin[:ngp]
    if G[0] != 0:
        raise ValueError('G=0 is not the first G of the dump')
    # check of the exchange formula: c sum_{G != 0} conj(d v s) (d v s) on all G = the dump's exchange
    Ball = D.d[:, None] * (D.v * D.s[None, :])
    Xall = D.c * (Ball[1:].conj().T @ Ball[1:]) * 27.211386
    print(f'  (exchange from the vertices on all {D.ng} G vs the dump exchange: |dX|/|X| = '
          f'{np.linalg.norm(Xall - D.X) / np.linalg.norm(D.X):.2e})')
    del Ball, Xall
    Bd = D.d[G][:, None] * (D.v[G] * D.s[None, :])
    c = D.c * 27.211386
    X7 = D.c * (Bd[1:].conj().T @ Bd[1:]) * 27.211386
    Er, Ar, fr = states(np.diag(D.E) + X7 + D.W, D.dip, D.s)
    i0 = np.flatnonzero(fr > 0.01 * fr.max())[0]
    f7 = fr[i0]
    add(f'BSE, exchange on {ngp} G', Er, fr, f7)
    ew, Aw = np.linalg.eigh(np.diag(D.E) + D.W)
    a = Bd @ Aw

    def Pt(w):
        return c * (a / (w - ew)[None, :]) @ a.conj().T

    def chi0(w):
        return c * (Bd / (w - D.E)[None, :]) @ Bd.conj().T

    def npos(w):
        return int((np.linalg.eigvalsh(Pt(w)) > 0).sum())

    def zeros(lo, hi, out):
        if npos(lo) == npos(hi):
            return
        if hi - lo < 1e-10:
            out.append(0.5 * (lo + hi))
            return
        mid = 0.5 * (lo + hi)
        zeros(lo, mid, out)
        zeros(mid, hi, out)

    wz = []
    edges = ew[ew < D.gap + 0.3]
    for l in range(len(edges) - 1):
        g = edges[l + 1] - edges[l]
        if g > 1e-7:
            zeros(edges[l] + 1e-9 * max(1, g), edges[l + 1] - 1e-9 * max(1, g), wz)
    C, wb = [], []
    for w in wz:
        mu, x = np.linalg.eigh(Pt(w))
        x = x[:, np.argmin(abs(mu))]
        dmu = -c * (abs(x.conj() @ a) ** 2 / (w - ew) ** 2).sum()
        C.append(np.sqrt(c / abs(dmu)) * (Bd.conj().T @ x))
        wb.append(w)
    C, wb = np.array(C).T.reshape(D.n, -1), np.array(wb)
    wt = np.linalg.norm(C, axis=0) ** 2
    below = wb < D.gap
    print(f'  (poles: {len(wb)} zeros of P below gap+0.3, {below.sum()} below the gap; {time.time() - t1:.0f} s)')
    w0 = Er[i0]
    f0 = np.linalg.inv(chi0(w0)) - np.linalg.inv(Pt(w0))
    K0 = c * Bd.conj().T @ f0 @ Bd
    order = np.argsort(-wt * below)
    for npole in npoles:
        if npole > below.sum():
            print(f'  (poles: only {below.sum()} below the gap: the {npole}-pole column is zero)')
            cols.append((np.array([0.0]), np.array([0.0]))); names.append(f'pole_form_{npole}_none')
            continue
        keep = np.sort(order[:npole])
        Ck, wk = C[:, keep], wb[keep]
        n = D.n
        dipp, sp = np.concatenate([D.dip, np.zeros(npole)]), np.concatenate([D.s, np.ones(npole)])

        def casida(wb0):
            Kb0 = K0 if wb0 == w0 else c * Bd.conj().T @ (np.linalg.inv(chi0(wb0)) - np.linalg.inv(Pt(wb0))) @ Bd
            Kbg = Kb0 - (Ck / (wb0 - wk)[None, :]) @ Ck.conj().T
            Hp = np.zeros((n + npole, n + npole), complex)
            Hp[:n, :n] = np.diag(D.E) + (D.X if xfull else X7) + 0.5 * (Kbg + Kbg.conj().T)
            Hp[:n, n:] = Ck
            Hp[n:, :n] = Ck.conj().T
            Hp[n:, n:] = np.diag(wk)
            E, A, f = states(Hp, dipp, sp)
            return E, f, E[np.flatnonzero(f > 0.01 * f.max())[0]]

        E, f, e1 = casida(w0)
        tag = ''
        if w0sc:                                   # secant on g(w0) = e1(w0) - w0 (a fixed-point loop can diverge)
            xa, ga = w0, e1 - w0
            xb = e1
            E, f, e1 = casida(xb); gb = e1 - xb
            it = 1
            while abs(gb) > 1e-6 and it < 30 and gb != ga:
                xa, ga, xb = xb, gb, xb - gb * (xb - xa) / (gb - ga)
                E, f, e1 = casida(xb); gb = e1 - xb
                it += 1
            print(f'  ({npole} poles: self-consistent w0 = {xb:.6f} eV after {it} steps, |1s - w0| = {abs(gb):.1e} eV; start {w0:.4f})')
            tag = ', w0 self-consistent'
        if xfull:
            add(f'pole form, {npole} poles, v on all G{tag}', E, f, f_ref)
        else:
            add(f'pole form, {npole} poles{tag}', E, f, f7)

    # 6. the BSE with the exchange on all in-plane G of the dump (the limit of the pole form's reference)
    Bi = D.d[Gin][:, None] * (D.v[Gin] * D.s[None, :])
    Xi = D.c * (Bi[1:].conj().T @ Bi[1:]) * 27.211386
    E, A, f = states(np.diag(D.E) + Xi + D.W, D.dip, D.s)
    add(f'BSE, exchange on all {len(Gin)} in-plane G', E, f, f_ref)
    del Bi, Xi

    # 7. --g3d: the BSE with the exchange on the first N 3D G (how fast the out-of-plane exchange converges)
    if g3d:
        gn3 = np.linalg.norm(D.g, axis=1)
        closed3 = [k for k in range(1, D.ng + 1) if k == D.ng or gn3[k] - gn3[k - 1] > 1e-4 * max(gn3[k], 1e-12)]
        for n in g3d:
            m = next((k for k in closed3 if k >= n), D.ng)
            B3 = D.d[:m, None] * (D.v[:m] * D.s[None, :])
            X3 = D.c * (B3[1:].conj().T @ B3[1:]) * 27.211386
            nin = int((abs(D.g[:m, 2]) < 1e-5).sum())
            E, A, f = states(np.diag(D.E) + X3 + D.W, D.dip, D.s)
            print(f'  (--g3d {n}: first {m} G (closed shell), {nin} in-plane, {m - nin} out-of-plane)')
            add(f'BSE, exchange on first {m} 3D G', E, f, f_ref)
            del B3, X3

    w = np.arange(max(0.0, D.gap - 1.2), D.gap + 1.2, 0.002)
    data = np.column_stack([w] + [spectrum(E, f, w, eta) for E, f in cols])
    hdr = (f'{dump}: transitions {D.n}, G {D.ng}, gap {D.gap:.6f} eV, broadening {eta} eV\n'
           + 'columns: 1 w_eV  ' + '  '.join(f'{i + 2} {nm}' for i, nm in enumerate(names)))
    np.savetxt(out, data, fmt='%.6e', header=hdr)
    print(f'wrote {out} ({len(names)} spectra), {time.time() - t0:.0f} s in total')


if __name__ == '__main__':
    main()
