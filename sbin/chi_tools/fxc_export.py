#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
fxc_export.py -- write the kernel fxc_GG'(q, w) of an ndb.Chi as plain text (and .npz).

  python fxc_export.py <dir with ndb.Chi> [--out fxc_GGq] [--static] [--sym] [--no-text]

For every q fragment present (a BSEChiOut export holds only the optical q -> 0) the text
file lists q, the G vectors with |q+G|, and the full G x G' matrix at each frequency
(--static: w = 0 only). --sym also writes fxc |q+G||q+G'| / 4 pi, the kernel in units of
the bare Coulomb interaction; its head is -alpha/(4 pi), alpha = -fxc_00 q^2.

Units: fxc as stored (Hartree atomic units); |q+G| in bohr^-1; frequencies in eV.
G as stored in CHI_RL_vecs (Yambo's Cartesian components, units of 2 pi/alat per axis).
The .npz holds the same arrays: G, qpg[iq], q[iq], freqs_eV[iq], fxc[iq] (nw, nG, nG).

--no-text writes only the .npz (no .dat): for large bases and many q, where the text file would be
several GB.

The .npz is complex128. ndb.Chi stores fxc in Yambo's working precision (single unless Yambo was
built with double precision): converting to double keeps every stored digit, it adds none.

--inplane keeps only the G with G_z = 0: for a kernel exported with BSEGinplane the other
rows and columns are zero by construction (exchange and fxc act on the in-plane G only).

--at TABLE writes, for each q of TABLE (lines "iq  w_eV"), the kernel at that one real
frequency, interpolated linearly between the two neighbouring real frequencies of the file.
With w = the self-consistent exciton energy of that q (xq_summary.py writes this table), the
static Casida with this kernel has the exciton as an eigenvalue.
"""
import argparse
import os

import numpy as np
from netCDF4 import Dataset

HA2EV = 27.211386245988


def text(v):
    a = np.asarray(v[:]).ravel()
    return b''.join(x if isinstance(x, bytes) else bytes(str(x), 'ascii') for x in a).decode(errors='ignore').strip()


def cplx(v):
    x = np.asarray(v[:])
    return (x[..., 0] + 1j * x[..., 1]).astype(np.complex128)


def at_frequency(data, table):
    """Kernel of each q of table (iq, w) at the real frequency w: linear between the two
    neighbouring frequencies on the real axis (Im w < 1e-6 eV)."""
    out, note = {}, {}
    for iq, w0 in table:
        iq = int(iq)
        if iq not in data:
            print(f'iq={iq}: not in the file, skipped')
            continue
        w, fx = data[iq]
        real = np.where(np.abs(w.imag) < 1e-6)[0]
        real = real[np.argsort(w[real].real)]
        x = w[real].real
        if len(real) < 2 or not x[0] <= w0 <= x[-1]:
            raise SystemExit(f'iq={iq}: w = {w0} eV outside the real frequencies of the file '
                             f'({x[0] if len(x) else None} .. {x[-1] if len(x) else None} eV)')
        j = min(np.searchsorted(x, w0, side='right') - 1, len(x) - 2)
        t = (w0 - x[j]) / (x[j + 1] - x[j])
        f = (1 - t) * fx[real[j]] + t * fx[real[j + 1]]
        out[iq] = (np.array([complex(w0, 0.0)]), f[None])
        note[iq] = f'linear between {x[j]:.6f} and {x[j + 1]:.6f} eV (weight {t:.4f} on the upper)'
    if not out:
        raise SystemExit('no q of the table in the file')
    return out, note


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('dir')
    ap.add_argument('--out', default='fxc_GGq')
    ap.add_argument('--static', action='store_true', help='w = 0 only')
    ap.add_argument('--sym', action='store_true', help='also fxc |q+G||q+G\'|/4pi')
    ap.add_argument('--inplane', action='store_true', help='keep only the G with G_z = 0')
    ap.add_argument('--no-text', action='store_true', help='write only the .npz')
    ap.add_argument('--at', help='table "iq w_eV": the kernel at one real frequency per q')
    a = ap.parse_args()

    with Dataset(os.path.join(a.dir, 'ndb.Chi')) as ds:
        G = np.asarray(ds.variables['CHI_RL_vecs'][:]).T
        qpg_all = cplx(ds.variables['CHI_QPG'])              # (ng, nq)
        qpts = np.asarray(ds.variables['HEAD_QPT'][:]).T     # (nq, 3)
        mode = text(ds.variables['CHI_G_MODE'])
        conv = text(ds.variables['CHI_CONVENTION'])
        action = text(ds.variables['CHI_QP_ACTION'])
        q0 = np.asarray(ds.variables['CHI_OPTICAL_Q0'][:])
    keep = np.arange(G.shape[0])
    if a.inplane:
        keep = np.where(np.abs(G[:, 2]) < 1e-5)[0]
    gdb = ''
    with Dataset(os.path.join(a.dir, 'ndb.Chi')) as ds:
        if 'CHI_G_DB' in ds.variables:
            gdb = text(ds.variables['CHI_G_DB'])
    G = G[keep]
    qpg_all = qpg_all[keep]
    ng = G.shape[0]

    data = {}
    for iq in range(1, qpts.shape[0] + 1):
        for f in (f'ndb.Chi_fragment_{iq}', 'ndb.Chi'):
            p = os.path.join(a.dir, f)
            if not os.path.exists(p):
                continue
            with Dataset(p) as ds:
                if f'FXC_Q_{iq}' not in ds.variables:
                    continue
                w = cplx(ds.variables[f'CHI_FREQ_Q_{iq}']) * HA2EV
                fx = np.transpose(cplx(ds.variables[f'FXC_Q_{iq}']), (0, 2, 1))[:, keep][:, :, keep]
                data[iq] = (w, fx)
            break
    if not data:
        raise SystemExit('no FXC_Q_* in ' + a.dir)
    at_note = {}
    if a.at:
        data, at_note = at_frequency(data, np.loadtxt(a.at, ndmin=2))
        a.static = True

    if not a.no_text:
        with open(a.out + '.dat', 'w') as o:
            o.write(f'# fxc_GG\'(q, w) from {os.path.abspath(a.dir)}/ndb.Chi\n')
            o.write(f'# mode: {mode}\n# {action}\n# convention: {conv}\n')
            if gdb:
                o.write(f'# G set: {gdb}\n')
            if a.inplane:
                o.write('# --inplane: only the G with G_z = 0 are listed\n')
            o.write(f'# units: fxc Hartree atomic units; |q+G| bohr^-1; w eV. G: CHI_RL_vecs as stored\n')
            o.write(f'# q fragments present: {sorted(data)} of {qpts.shape[0]} q points in the header\n')
            o.write(f'# nG = {ng}\n')
            for iq, (w, fx) in data.items():
                qpg = np.abs(qpg_all[:, iq - 1])
                qv = q0 if (iq == 1 and np.any(q0)) else qpts[iq - 1]
                o.write(f'\n# ===== iq = {iq}   q = {qv[0]:.8e} {qv[1]:.8e} {qv[2]:.8e} (q0 direction for iq=1)\n')
                o.write('#   iG      G_1          G_2          G_3        |q+G|\n')
                for i in range(ng):
                    o.write(f'  {i + 1:4d} {G[i, 0]:12.6f} {G[i, 1]:12.6f} {G[i, 2]:12.6f} {qpg[i]:14.6e}\n')
                iws = [0] if a.static else range(len(w))
                for iw in iws:
                    if iq in at_note:
                        o.write(f'# --- w = {w[iw].real:.6f} eV: {at_note[iq]}\n')
                    else:
                        o.write(f'# --- iw = {iw + 1}   w = {w[iw].real:.6f} {w[iw].imag:+.6f}i eV\n')
                    o.write('#   iG  iG\'      Re fxc            Im fxc' +
                            ('          Re fxc*|q+G||q+G\'|/4pi  Im' if a.sym else '') + '\n')
                    for i in range(ng):
                        for j in range(ng):
                            v = fx[iw, i, j]
                            line = f'  {i + 1:4d} {j + 1:4d} {v.real:17.9e} {v.imag:17.9e}'
                            if a.sym:
                                s = v * qpg[i] * qpg[j] / (4 * np.pi)
                                line += f' {s.real:17.9e} {s.imag:17.9e}'
                            o.write(line + '\n')
    np.savez(a.out + '.npz', G=G, q=np.array([q0 if iq == 1 else qpts[iq - 1] for iq in data]),
             iq=np.array(sorted(data)), qpg=np.array([np.abs(qpg_all[:, iq - 1]) for iq in data]),
             freqs_eV=np.array([data[iq][0] for iq in data]),
             fxc=np.array([data[iq][1][:1] if a.static else data[iq][1] for iq in data]))
    for iq, (w, fx) in data.items():
        qpg = np.abs(qpg_all[:, iq - 1])
        wl = f'{w[0].real:.4f} eV' if a.at else '0'
        print(f'iq={iq}: nG={ng}, {len(w)} frequencies; alpha(w={wl}) = {-fx[0, 0, 0].real * qpg[0] ** 2:.5f}')
    print(f'wrote {a.out}.npz' if a.no_text else f'wrote {a.out}.dat and {a.out}.npz')


if __name__ == '__main__':
    main()
