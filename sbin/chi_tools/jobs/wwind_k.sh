#!/bin/bash
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --partition=normal
#SBATCH --mem=150G
#SBATCH --time=04:00:00
#SBATCH --job-name=wwind_k
#SBATCH --output=log/wwind_k.o%A
#SBATCH --error=log/wwind_k.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The window model of W (BSEWWind) against the full BSE of bse_wf.sh: one BSE per window D.
# W is kept inside the window (transitions within D of the lowest one), between it and the rest, and
# on the diagonal; W between two transitions outside it is dropped. Needs a yambo built with BSEWWind.
# Run in the folder with SAVE, after w.sh and bse_wf.sh, with bsew.in next to SAVE
# (inputs/exciton_wf/bsew.in: bse.in with a BSEWWind line, without WRbsWF):
#   mkdir -p log && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/wwind_k.sh
#   mkdir -p log && WINDOWS="0.3 0.5" sbatch ~/yambo-cpu/sbin/chi_tools/jobs/wwind_k.sh
# Per window D: input bsew_<D>.in (bsew.in with BSEWWind= D eV), job bsew<D> (dots as p), spectrum
# o-bsew<D>.alpha_q1_diago_bse, report r-bsew<D>_*. Then a table against the full BSE: lowest bright
# exciton and binding (report), first and second peak of the spectrum (energy, height / full BSE's),
# wall time. Plot: plot_eps2_bse_vs_nq.py with one curve line per window. Finished windows are kept.

WINDOWS=${WINDOWS:-"0.5 0.75 1.0"}     # eV
module purge
module use "$HOME/modulefiles"
module load cuda_hpc_sdk/24.5
module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
module load yambo/5.3-cpu
source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi

[ -f SAVE/ns.db1 ] || { echo "!!! no SAVE here: run in the folder with SAVE"; exit 1; }
[ -f bsew.in ]     || { echo "!!! no bsew.in here (copy it from ~/yambo-cpu/sbin/chi_tools/inputs/exciton_wf/)"; exit 1; }
grep -q '^ *BSEWWind *=' bsew.in || { echo "!!! bsew.in has no BSEWWind line"; exit 1; }
grep -q '^ *WRbsWF' bsew.in && { echo "!!! bsew.in has WRbsWF: remove it (no eigenvectors needed here)"; exit 1; }
NQ=$(awk -F: '/IBZ K-points/{print $2+0; exit}' r_setup 2>/dev/null)
[ "$(ls prod/w/ndb.em1s_fragment_* 2>/dev/null | wc -l)" -ge "${NQ:-1}" ] ||
  { echo "!!! prod/w is incomplete (or missing): run w.sh until it reports all ${NQ:-?} q"; exit 1; }
REF=$(ls r-bse_*optics* 2>/dev/null | head -1)
[ -n "$REF" ] && [ -f o-bse.alpha_q1_diago_bse ] || { echo "!!! no full BSE here (r-bse_*, o-bse.alpha_q1_diago_bse): run bse_wf.sh first"; exit 1; }
mkdir -p prod/LOG

JOBS=""
for D in $WINDOWS; do
  J=bsew$(echo $D | tr . p); JOBS="$JOBS $J"
  if [ -f o-$J.alpha_q1_diago_bse ]; then echo "$J exists: kept (to redo: delete o-$J.*, r-${J}_* and prod/$J)"; continue; fi
  rm -rf prod/$J r-${J}_* o-$J.*
  sed "s/^ *BSEWWind *=.*/BSEWWind= $D eV/" bsew.in > bsew_$D.in
  echo "window $D eV: started $(date +%H:%M)"
  yambo $NOMPI -F bsew_$D.in -J $J,w -O prod -C . > log/$J.out 2>&1
  mv LOG/* l-${J}_* prod/LOG/ 2>/dev/null; rmdir LOG 2>/dev/null
  [ -f o-$J.alpha_q1_diago_bse ] || { echo "!!! $J failed: see log/$J.out and prod/LOG/l-${J}_*"
    grep -h ERROR prod/LOG/l-${J}_* 2>/dev/null | sort -u | head -5; exit 1; }
  grep -q "BSEWWind: W inside" r-${J}_* || { echo "!!! $J: no BSEWWind line in its report: this yambo ignores BSEWWind (build lacks it)"; exit 1; }
  echo "window $D eV: done $(date +%H:%M); $(grep -h 'BSEWWind: W inside' r-${J}_* | sed 's/^ *//' | head -1)"
done

python3 - "$REF" $JOBS <<'PY'
import glob, sys
import numpy as np
ref, jobs = sys.argv[1], sys.argv[2:]
def rep(f):
    t = open(f, errors='ignore').read().split('\n')
    last = lambda key: next((l.split(':')[-1].split() for l in reversed(t) if key in l), [])
    b, e = last('lowest bright excitation (strength'), last('binding energy, gap - lowest bright')
    w = last('[Time-Profile]')
    return (float(b[0]) if b else np.nan, float(e[0]) if e else np.nan, w[0] if w else '?')
def peaks(f):
    d = np.loadtxt(f); E, a = d[:, 0], d[:, 1]
    i = [k for k in range(1, len(a) - 1) if a[k] > a[k-1] and a[k] >= a[k+1] and a[k] > 0.02 * a.max()]
    return [(E[k], a[k]) for k in i]
gap = float(next(l.split(':')[-1] for l in open(ref, errors='ignore') if 'lowest transition energy of the window' in l))
def row(name, r, o):
    x1, b, w = rep(r); p = peaks(o)
    p1 = p[0] if p else (np.nan, np.nan)
    p2 = next(((e, h) for e, h in p[1:] if e < gap), (np.nan, np.nan))   # second peak below the gap
    return name, x1, b, p1, p2, w
rows = [row('full BSE', ref, 'o-bse.alpha_q1_diago_bse')]
for j in jobs:
    r = sorted(glob.glob(f'r-{j}_*'))
    if r: rows.append(row(j.replace('bsew', 'window ').replace('p', '.') + ' eV', r[0], f'o-{j}.alpha_q1_diago_bse'))
_, _, b0, p10, p20, _ = rows[0]
print(f'  gap {gap:.4f} eV; peaks of Im alpha (broadened spectrum); heights relative to the full BSE')
print('  run              1s [eV]   binding  (% of full)   peak 1 [eV] height   peak 2 [eV] height   wall')
for name, x1, b, p1, p2, w in rows:
    print(f'  {name:15s} {x1:8.4f}  {b:7.4f}  ({100*b/b0:5.1f}%)    {p1[0]:7.4f}  {p1[1]/p10[1]:5.2f}    '
          f'{p2[0]:7.4f}  {p2[1]/p20[1]:5.2f}    {w}')
PY
