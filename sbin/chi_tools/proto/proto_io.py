#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
proto_io.py -- read the prototype dump of K_Chi_export.F (env YAMBO_CHI_PROTO_DUMP=<file> in a
BSEChiOut= "nqs-res" export) and build the pieces the kernel prototypes share.

Conventions (K_Chi_export.F, TDDFT_Chi_dynamic.F), energies in Hartree in the file, eV here:
  H0 = diag(E) + X + W      the TDA BSE matrix (X: exchange vbar on the dump's G, W: screened part)
  Kf = c S v^H f v S        how a kernel f(G,G') enters the Casida matrix (v(G,t): pair functions)
  strength of state A_l     |sum_t conj(d_t) s_t A_tl|^2
"""
import numpy as np

HA2EV = 27.211386


class Dump:
    def __init__(self, name):
        with open(name, 'rb') as fh:
            n, nh, ng, ns = np.fromfile(fh, np.int32, 4)
            self.c = np.fromfile(fh, np.float64, 1)[0]
            self.E = np.fromfile(fh, np.float64, nh) * HA2EV
            self.s = np.fromfile(fh, np.complex128, nh)
            self.dip = np.fromfile(fh, np.complex128, nh)
            self.d = np.fromfile(fh, np.complex128, ng)
            self.S = np.fromfile(fh, np.int32, ns) - 1
            self.table = np.fromfile(fh, np.int32, nh * 5).reshape(5, nh).T
            self.g = np.fromfile(fh, np.float64, ng * 3).reshape(3, ng).T
            self.v = np.fromfile(fh, np.complex128, ng * nh).reshape(nh, ng).T      # (G, t)
            self.H0 = np.fromfile(fh, np.complex128, nh * nh).reshape(nh, nh).T * HA2EV
            self.W = np.fromfile(fh, np.complex128, nh * nh).reshape(nh, nh).T * HA2EV
            if fh.read(1):
                raise ValueError('dump longer than its header says')
        if n != nh:
            raise ValueError('resonant (TDA) dumps only')
        self.n, self.ng = int(nh), int(ng)
        self.X = self.H0 - np.diag(self.E) - self.W
        self.gap = self.E.min()
        for nm, M in (('H0', self.H0), ('W', self.W)):
            a = abs(M - M.conj().T).max()
            if a > 1e-6 * abs(M).max():
                raise ValueError(f'{nm} is not Hermitian ({a:.2e})')


def states(H, dip, s, nst=None):
    """Eigenvalues, eigenvectors and relative strengths of a Hermitian Casida/BSE matrix."""
    E, A = np.linalg.eigh(H)
    f = abs((np.conj(dip) * s) @ A) ** 2
    return E, A, f


def bright(E, f, n=4, thr=0.01):
    """The n lowest states with strength above thr of the largest: [(E, f/fmax)]."""
    fm = f.max()
    return [(E[i], f[i] / fm) for i in np.flatnonzero(f > thr * fm)[:n]]


def spectrum(E, f, w, eta):
    """Lorentzian-broadened Im of the resonant response (arbitrary units, same for every model)."""
    return (f[None, :] * eta / ((w[:, None] - E[None, :]) ** 2 + eta ** 2)).sum(1)
