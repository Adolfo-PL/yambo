#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
proto_kernels.py DUMP [window|static|poles ...]

Prototypes of three kernel approximations on a dump of K_Chi_export.F (see proto_io.py), each
compared with the TDA BSE of the same dump (lowest bright states: energy, binding, strength
relative to the BSE's lowest bright state).

  window : W kept only between transitions with E_t < gap + D (the rest independent, optionally
           with their own W_tt in the energy, as MDR does): the "window-exact" kernel's spectrum.
  static : energy-weighted static two-point kernel. With weights O_t = ((E_t - w)/(gap - w))^-p,
           f = argmin |O^1/2 (c v^H f v - W) O^1/2|, so Kf = O^-1/2 P O^1/2 W O^1/2 P O^-1/2 with P
           the projector on the row space of v O^1/2. p = 0 is BSEChiOut= "nqs-res" (METHOD=c).
           Also the weight of each BSE state inside the row space of v (the part a static
           two-point kernel can act on).
  poles  : exact kernel f(w) = chi0^-1 - P^-1 on the lowest NGP in-plane G, written as a static
           background f(w0) plus rank-1 poles at the zeros of P below the gap. Casida with it is
           the linear eigenproblem [[E + X + Kbg, C], [C^H, wbar]] (one extra row per pole).
"""
import sys
import numpy as np
from proto_io import Dump, states, bright

NGP = 7            # in-plane G of the pole-form kernel
SV_TOL = 1e-6      # relative singular-value cut (as nqs_tol in K_Chi_export.F)


def report(tag, E, f, gap, f_ref, nb=4):
    fm = f.max()
    idx = np.flatnonzero(f > 0.01 * fm)[:nb]
    print(f'  {tag:<34s}' + '  '.join(f'{E[i]:.4f} ({gap - E[i]:+.3f}, {f[i] / f_ref:5.2f})' for i in idx))


def reference(D):
    E, A, f = states(D.H0, D.dip, D.s)
    i0 = np.flatnonzero(f > 0.01 * f.max())[0]
    print(f'transitions {D.n}, G {D.ng}, gap {D.gap:.4f} eV, W diagonal {D.W.diagonal().real.min():.3f} to '
          f'{D.W.diagonal().real.max():.3f} eV')
    print('lowest bright states: E [eV] (binding gap - E, strength / BSE lowest bright)')
    report('BSE (TDA)', E, f, D.gap, f[i0])
    return E, A, f, f[i0]


def window_W(D, dw, rest):
    """W of a window model. rest: 'bare' (W_SS only), 'diag' (+ W_tt of the rest, MDR-like),
    'cross' (+ W between the window and the rest: only W inside the rest, off the diagonal, is dropped)."""
    S = D.E < D.gap + dw
    if rest == 'cross':
        Wm = D.W.copy()
        R = np.flatnonzero(~S)
        Wm[np.ix_(R, R)] = np.diag(D.W[R, R])
    else:
        Wm = np.zeros_like(D.W)
        Wm[np.ix_(S, S)] = D.W[np.ix_(S, S)]
        if rest == 'diag':
            R = np.flatnonzero(~S)
            Wm[R, R] = D.W[R, R]
    kept = S.mean() ** 2 if rest != 'cross' else 1 - (1 - S.mean()) ** 2
    return S, Wm, kept


def window(D, f_ref):
    print('\n== window: W kept for E_t < gap + D only')
    for rest, lab in (('bare', 'independent (bare E_t)'), ('diag', 'own W_tt in the energy (MDR-like)'),
                      ('cross', 'own W_tt, and W between the window and the rest')):
        print('  rest: ' + lab)
        for dw in (0.1, 0.2, 0.5, 0.75, 1.0, 1.5, 2.0, 1e9):
            S, Wm, kept = window_W(D, dw, rest)
            if S.all() and dw < 1e8:
                continue
            E, A, f = states(np.diag(D.E) + D.X + Wm, D.dip, D.s)
            lab = 'all' if dw > 1e8 else f'D={dw:.2f}'
            report(f'{lab}: N_S={S.sum()} ({S.mean():.0%}, W el. {kept:.1%})', E, f, D.gap, f_ref)


def static(D, Eb, Ab, fb, f_ref):
    print('\n== static: energy-weighted projection of W on a two-point kernel')
    B = D.v * D.s[None, :]                                   # (G, t)
    U, sv, Vh = np.linalg.svd(B, full_matrices=False)
    r = int((sv > SV_TOL * sv[0]).sum())
    P = Vh[:r].conj().T @ Vh[:r]
    idx = np.flatnonzero(fb > 0.01 * fb.max())[:4]
    print(f'  rank of the pair functions {r} of {D.n}; weight of the BSE bright states inside the row space: '
          + '  '.join(f'{Eb[i]:.4f}: {np.linalg.norm(P @ Ab[:, i])**2:.3f}' for i in idx))
    e1 = Eb[idx[0]]
    for w, wl in ((0.0, 'w=0'), (e1, 'w=E_1s'), (D.gap - 0.02, 'w=gap-0.02')):
        for p in (0, 1, 2, 4):
            if p == 0 and w != 0.0:
                continue
            om = ((D.E - w) / (D.gap - w)) ** (-p)
            sq = np.sqrt(om)
            U, sv, Vh = np.linalg.svd(B * sq[None, :], full_matrices=False)
            r = int((sv > SV_TOL * sv[0]).sum())
            P = Vh[:r].conj().T @ Vh[:r]
            Kw = P @ (sq[:, None] * D.W * sq[None, :]) @ P
            Kf = Kw / sq[:, None] / sq[None, :]
            res = np.linalg.norm(Kw - sq[:, None] * D.W * sq[None, :]) / np.linalg.norm(sq[:, None] * D.W * sq[None, :])
            E, A, f = states(np.diag(D.E) + D.X + Kf, D.dip, D.s)
            report(f'{wl} p={p}: rank {r}, wres {res:.2f}', E, f, D.gap, f_ref)


def swin(D, Eb, fb, f_ref):
    print('\n== swin: static two-point kernel fitted on a window S only, f = (v_S^+)^H W_SS v_S^+ / c, used on all transitions')
    B = D.v * D.s[None, :]
    vb, cb = D.table[:, 1], D.table[:, 2]
    sets = [('S = top valence, lowest conduction', (vb == vb.max()) & (cb == cb.min()))]
    sets += [(f'S = E_t < gap + {dw}', D.E < D.gap + dw) for dw in (0.5, 0.75, 0.85, 1.0, 2.0)]
    for lab, S in sets:
        if S.all():
            continue
        U, sv, Vh = np.linalg.svd(B[:, S], full_matrices=False)
        r = int((sv > SV_TOL * sv[0]).sum())
        Bp = (Vh[:r].conj().T / sv[:r][None, :]) @ U[:, :r].conj().T          # pseudo-inverse (t_S, G)
        f = Bp.conj().T @ D.W[np.ix_(S, S)] @ Bp                              # c f, on G
        Kf = B.conj().T @ f @ B
        res = np.linalg.norm(Kf[np.ix_(S, S)] - D.W[np.ix_(S, S)]) / np.linalg.norm(D.W[np.ix_(S, S)])
        out = np.linalg.norm(Kf[np.ix_(~S, ~S)]) / np.linalg.norm(D.W[np.ix_(~S, ~S)])
        E, A, fo = states(np.diag(D.E) + D.X + Kf, D.dip, D.s)
        print(f'  {lab}: N_S {S.sum()}, rank {r}, residual in S {res:.2f}, |Kf|/|W| outside S {out:.2f}')
        report('    all transitions', E, fo, D.gap, f_ref)
        Sx = np.ix_(S, S)
        E, A, fo = states((np.diag(D.E) + D.X + Kf)[Sx], D.dip[S], D.s[S])
        report('    Casida on S only', E, fo, D.gap, f_ref)


def poles(D, Wk=None, tag='', brief=False, frozen=False):
    print(f'\n== poles{tag}: exact kernel on {NGP} in-plane G as static background + poles (linear eigenproblem)')
    Wk = D.W if Wk is None else Wk
    G = np.flatnonzero(abs(D.g[:, 2]) < 1e-5)[:NGP]
    if G[0] != 0:
        raise ValueError('G=0 is not the first G of the dump')
    B = D.v[G] * D.s[None, :]                                # (g, t)
    d = D.d[G]
    Bd = d[:, None] * B                                      # D B: the symmetrized vertices
    X = D.c * (Bd[1:].conj().T @ Bd[1:]) * 27.211386         # exchange on the same G, without G=0
    Href = np.diag(D.E) + X + D.W
    Er, Ar, fr = states(Href, D.dip, D.s)
    i0 = np.flatnonzero(fr > 0.01 * fr.max())[0]
    f_ref = fr[i0]
    report('BSE with the exchange on these G', Er, fr, D.gap, f_ref)
    # proper response P(w) = c sum_l a_l a_l^H / (w - e_l), bubble chi0(w) = c sum_t b_t b_t^H / (w - E_t)
    ew, Aw = np.linalg.eigh(np.diag(D.E) + Wk)
    a = Bd @ Aw                                              # (g, l)
    c = D.c * 27.211386                                      # so that energies are in eV

    def Pt(w):
        return c * (a / (w - ew)[None, :]) @ a.conj().T

    def chi0(w):
        return c * (Bd / (w - D.E)[None, :]) @ Bd.conj().T

    def fker(w):                                             # symmetrized kernel: f = D ft D
        return np.linalg.inv(chi0(w)) - np.linalg.inv(Pt(w))

    def npos(w):
        return int((np.linalg.eigvalsh(Pt(w)) > 0).sum())

    def zeros(lo, hi, out):                                  # eigenvalues of P fall with w between its poles
        nl, nh = npos(lo), npos(hi)
        if nl == nh:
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
        gapl = edges[l + 1] - edges[l]
        if gapl > 1e-7:
            zeros(edges[l] + 1e-9 * max(1, gapl), edges[l + 1] - 1e-9 * max(1, gapl), wz)
    C, wb = [], []
    for w in wz:
        mu, x = np.linalg.eigh(Pt(w))
        k = np.argmin(abs(mu))
        x = x[:, k]
        dmu = -c * (abs(x.conj() @ a) ** 2 / (w - ew) ** 2).sum()        # d mu / d w < 0
        C.append(np.sqrt(c / abs(dmu)) * (Bd.conj().T @ x))
        wb.append(w)
    C, wb = np.array(C).T.reshape(D.n, -1), np.array(wb)
    wt = np.linalg.norm(C, axis=0) ** 2
    below = wb < D.gap
    print(f'  zeros of P (kernel poles) below gap+0.3: {len(wb)}, below the gap: {below.sum()}; '
          f'coupling |C|^2 of the lowest six [eV^2]: ' + ' '.join(f'{wb[i]:.3f}:{wt[i]:.1e}' for i in range(min(6, len(wb)))))
    e1 = Er[i0]
    if frozen:
        # one-frequency (frozen) kernel: Casida with the static f(w0). Its lowest state is exact only at
        # w0 = E_1s; the slope dE/dw0 there also sets its strength, Z = 1/(1 - dE/dw0)
        print('  frozen kernel f(w0): lowest bright state [eV] and strength / BSE, against w0 - E_1s [meV]')
        for dw in (-50, -30, -20, -10, 0, 10, 20, 30, 50):
            K0 = c * Bd.conj().T @ fker(e1 + 1e-3 * dw) @ Bd
            E, A, f = states(np.diag(D.E) + X + 0.5 * (K0 + K0.conj().T), D.dip, D.s)
            j = np.flatnonzero(f > 0.01 * f.max())[:2]
            print(f'    {dw:+4d}: E = {E[j[0]]:.4f} (shift {1e3 * (E[j[0]] - e1):+7.1f} meV), strength {f[j].sum() / fr[np.flatnonzero(fr > 0.01 * fr.max())[:2]].sum():.2f}')
        return
    if Wk is not D.W:                                         # the model's own lowest bright state
        Em, Am, fm = states(np.diag(D.E) + X + Wk, D.dip, D.s)
        e1 = Em[np.flatnonzero(fm > 0.01 * fm.max())[0]]
        report('model BSE (same exchange)', Em, fm, D.gap, f_ref)
    w0s = ((e1, 'w0=E_1s'), (0.5 * (e1 + D.gap), 'w0=(E_1s+gap)/2'), (D.gap - 0.1, 'w0=gap-0.1'))
    for w0, wl in w0s[:1] if brief else w0s:
        f0 = fker(w0)
        if abs(f0 - f0.conj().T).max() > 1e-6 * abs(f0).max():
            raise ValueError('f(w0) is not Hermitian')
        K0 = c * Bd.conj().T @ f0 @ Bd                        # full kernel at w0
        order = np.argsort(-wt * below)                       # strongest poles below the gap first
        for npole in (0, 1, 2, 4, 8, int(below.sum()), len(wb)):
            if npole > below.sum() and npole != len(wb):
                continue
            keep = np.sort(order[:npole]) if npole <= below.sum() else np.arange(len(wb))
            Ck, wk = C[:, keep], wb[keep]
            Kbg = K0 - (Ck / (w0 - wk)[None, :]) @ Ck.conj().T
            n = D.n
            H = np.zeros((n + npole, n + npole), complex)
            H[:n, :n] = np.diag(D.E) + X + Kbg
            H[:n, n:] = Ck
            H[n:, :n] = Ck.conj().T
            H[n:, n:] = np.diag(wk)
            dip = np.concatenate([D.dip, np.zeros(npole)])
            s = np.concatenate([D.s, np.ones(npole)])
            E, A, f = states(H, dip, s)
            report(f'{wl}, {npole} poles', E, f, D.gap, f_ref)
            if npole not in (2, 4) or brief:
                continue
            # background linear in w between w0 and w1: Kbg(w) = Kbg + (w - w0) K1, a Hermitian
            # generalized eigenproblem (H - w0 K1) A = w (1 - K1) A on the transition rows
            for w1, l1 in ((w0 + 0.3, '+0.3'), (D.gap - 0.05, 'gap-0.05')):
                f1 = fker(w1)
                K1 = (c * Bd.conj().T @ f1 @ Bd - (Ck / (w1 - wk)[None, :]) @ Ck.conj().T - Kbg) / (w1 - w0)
                K1 = 0.5 * (K1 + K1.conj().T)
                M = np.eye(n + npole, dtype=complex)
                M[:n, :n] -= K1
                Hl = H.copy()
                Hl[:n, :n] -= w0 * K1
                mm = np.linalg.eigvalsh(M)
                if mm.min() <= 0:
                    print(f'  {wl}, {npole} poles, linear to {l1}: metric not positive ({mm.min():.2e})')
                    continue
                L = np.linalg.cholesky(M)
                Li = np.linalg.inv(L)
                E, Y = np.linalg.eigh(Li @ Hl @ Li.conj().T)
                A = Li.conj().T @ Y
                f = abs((np.conj(dip) * s) @ A) ** 2
                report(f'{wl}, {npole} poles, linear to {l1}', E, f, D.gap, f_ref)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    D = Dump(sys.argv[1])
    what = sys.argv[2:] or ['window', 'static', 'poles']
    Eb, Ab, fb, f_ref = reference(D)
    if 'window' in what:
        window(D, f_ref)
    if 'static' in what:
        static(D, Eb, Ab, fb, f_ref)
    if 'swin' in what:
        swin(D, Eb, fb, f_ref)
    if 'wpoles' in what:
        for rest in ('bare', 'cross'):
            for dw in (0.75, 1.0):
                S, Wm, kept = window_W(D, dw, rest)
                poles(D, Wm, f' of the window model D={dw}, rest {rest} (N_S={S.sum()}, W el. {kept:.1%})', brief=True)
    if 'frozen' in what:
        poles(D, tag=' (frozen)', frozen=True)
    if 'poles' in what:
        poles(D)
