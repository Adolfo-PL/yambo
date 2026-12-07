#!/usr/bin/env python3
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
"""
exc_kweights.py -- the k-space shape of BSE excitons from ypp's weights files.

    exc_kweights.py PREFIX GAP OUT.dat [REPORT] [--emax=E]

PREFIX: the ypp output prefix, e.g. prod/o-wf_job, which has PREFIX.exc_qpt1_weights_at_<N> (ypp -e a,
one per state or group of degenerate states). GAP: the lowest transition energy of the BSE window (eV).
State energies: from PREFIX.exc_qpt1_E_sorted (ypp -e s) if present, else from the "lowest excitation
energies" line of REPORT (the BSE report: the lowest states, by energy, no strengths).

ypp writes, for every transition t = (v, c, k) of the state, its weight |A_t|^2 (summed over the
degenerate states merged with it) and its energy E_t (excitons_amplitudes.F). Near the direct gap at K,
E_t - GAP grows with |k - K| (parabolic bands), so the transitions fall into shells of equal energy,
one per ring of k points around K and K'. The mean weight per transition of each shell is the radial
profile of the exciton in k space:
  1s-like: largest at K (dE = 0), decreasing outward;
  2s-like: large at K, a near-zero shell (the node of the radial wavefunction), then a second maximum.
A p-like state (zero at K) is dark at q = 0. The ring spacing of the k grid limits the resolution.

--emax=E: list the shells up to E eV above the gap (default 0.8). For excitons made of transitions
away from the band edge (e.g. a bound state of a band-nesting region), use a larger E, e.g. 2.

Prints the table and writes OUT.dat: dE (eV, shell mean), transitions in the shell, then one column
per state (mean weight per transition, normalized to the state's largest shell).
"""
import glob, re, sys
import numpy as np

opts = [a for a in sys.argv[1:] if a.startswith('--emax=')]
args = [a for a in sys.argv[1:] if not a.startswith('--emax=')]
if len(args) not in (3, 4):
    sys.exit(__doc__)
prefix, gap, out = args[0], float(args[1]), args[2]
report = args[3] if len(args) == 4 else None
EMAX = float(opts[-1].split('=')[1]) if opts else 0.8   # eV above the gap: shells beyond are not listed
SHELL = 0.002       # eV: transitions closer than this in energy are one shell

def numbers(f):
    rows = []
    for l in open(f, errors='ignore'):
        if l.lstrip().startswith('#') or not l.strip():
            continue
        try:
            rows.append([float(x) for x in l.split()])
        except ValueError:
            pass
    return rows

srt = glob.glob(f'{prefix}.exc_qpt1_E_sorted')
if srt:
    state = {int(r[2]): (r[0], r[1]) for r in numbers(srt[0]) if len(r) >= 3}
    src = srt[0].split('/')[-1]
elif report:
    low = [l for l in open(report, errors='ignore') if 'lowest excitation energies' in l]
    if not low:
        sys.exit(f'!!! {report}: no "lowest excitation energies" line')
    state = {i + 1: (float(x), float('nan')) for i, x in enumerate(low[-1].split(':')[-1].split())}
    src = report.split('/')[-1] + ' (no strengths)'
else:
    sys.exit(f'!!! {prefix}.exc_qpt1_E_sorted not found (ypp -e s) and no REPORT given')
files = sorted(glob.glob(f'{prefix}.exc_qpt1_weights_at_*'), key=lambda f: int(re.findall(r'_at_(\d+)$', f)[0]))
if not files:
    sys.exit(f'!!! no {prefix}.exc_qpt1_weights_at_* (ypp -e a)')

# per state: {transition: (weight, energy)}; a transition is the row without its last two columns
data, trans = {}, {}
for f in files:
    n = int(re.findall(r'_at_(\d+)$', f)[0])
    d = {}
    for r in numbers(f):
        if len(r) < 8:
            continue
        key = tuple(int(round(x)) for x in r[:-2])
        d[key] = (r[-2], r[-1])
        trans[key] = r[-1]
    if not d:
        sys.exit(f'!!! {f}: no transition rows')
    data[n] = d

# shells of equal transition energy (over all transitions listed for any state)
keys = sorted(trans, key=trans.get)
shells, cur = [], [keys[0]]
for k in keys[1:]:
    if trans[k] - trans[cur[-1]] > SHELL:
        shells.append(cur); cur = []
    cur.append(k)
shells.append(cur)
shells = [s for s in shells if np.mean([trans[k] for k in s]) - gap <= EMAX]
if abs(trans[keys[0]] - gap) > 0.01:
    print(f'  (lowest listed transition {trans[keys[0]]:.4f} eV differs from GAP {gap:.4f} eV)')

ns = sorted(data)
prof = np.zeros((len(shells), len(ns)))
for i, s in enumerate(shells):
    for j, n in enumerate(ns):
        prof[i, j] = np.mean([data[n].get(k, (0.0, 0.0))[0] for k in s])
prof /= np.maximum(prof.max(axis=0), 1e-300)
de = np.array([np.mean([trans[k] for k in s]) - gap for s in shells])
cnt = np.array([len(s) for s in shells])

def shape(p):
    # a dip: a shell below 30% of the larger of the maxima on both sides
    for i in range(1, len(p) - 1):
        left, right = p[:i].max(), p[i + 1:].max()
        if p[i] < 0.3 * min(left, right) and right > 0.1:
            return f'node-like dip at dE = {de[i]:.3f} eV, second maximum {right:.2f} (2s-like)'
    if np.argmax(p) == 0 and np.all(np.diff(p[:min(len(p), 6)]) <= 0.05):
        return 'largest at K, decreasing outward (1s-like)'
    return f'largest at dE = {de[np.argmax(p)]:.3f} eV'

print(f'  exciton states (energies from {src}), gap {gap:.4f} eV:')
for n in ns:
    e, s = state.get(n, (float('nan'), float('nan')))
    st = '' if s != s else f', strength {s:.3e}'
    print(f'    state {n:3d}: E = {e:.4f} eV, binding {gap - e:.4f} eV{st}: {shape(prof[:, ns.index(n)])}')
print('  mean weight per transition of each energy shell (normalized per state):')
print('    dE [eV]  trans ' + ''.join(f'  st {n:3d}' for n in ns))
for i in range(len(shells)):
    print(f'    {de[i]:7.4f} {cnt[i]:6d} ' + ''.join(f'  {x:6.3f}' for x in prof[i]))
hdr = 'dE_eV n_trans ' + ' '.join(f'state_{n}(E={state.get(n, (0, 0))[0]:.4f})' for n in ns)
np.savetxt(out, np.c_[de, cnt, prof], fmt='%.6f', header=hdr)
print(f'  wrote {out}')
