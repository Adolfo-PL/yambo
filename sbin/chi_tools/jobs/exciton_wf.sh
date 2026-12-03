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
#SBATCH --time=02:00:00
#SBATCH --job-name=exc_wf
#SBATCH --output=log/exc_wf.o%A
#SBATCH --error=log/exc_wf.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The k-space shape of the lowest BSE excitons: is the second bright peak (1.54 eV with bands 13-14)
# a 2s state of the A exciton? Run from the BSE folder of nqs_exact.sh (prod/ holds the BSE input REF.in):
#   mkdir -p log && sbatch exciton_wf.sh
#   mkdir -p log && REF=nqr1200_b12_15_ks_br0p05_n1500_ref STATES="1 - 10" sbatch exciton_wf.sh
# 1. wf_<REF>: the BSE of prod/REF.in again, with WRbsWF (the eigenvectors in ndb.BS_diago_Q1); its
#    lowest excitations must equal those of REF (same input otherwise);
# 2. ypp -e s: the states sorted by energy, with their strength (o-wf_<REF>.exc_qpt1_E_sorted);
# 3. ypp -e a: the weight |A_t|^2 and energy of every transition of the STATES (degenerate states within
#    DEGEN eV merged, i.e. the K and K' partners), o-wf_<REF>.exc_qpt1_weights_at_<N>;
# 4. exc_kweights.py: the mean weight per transition of each shell of equal transition energy (rings of
#    k points around K), per state, with a 1s-like / 2s-like reading; prod/wf_<REF>_kweights.dat
#    (plot: plot_exc_kweights.py).

REF=${REF:-nqr1200_b13_14_ks_br0p05_n1500_ref}  # the BSE input in prod/ (TDA, bands 13-14, DFT energies)
STATES=${STATES:-"1 - 8"}                      # ypp States: indexes of the BSE states, by energy
DEGEN=${DEGEN:-0.001}                          # eV: states closer than this are merged (K/K' pairs)
WTHR=${WTHR:-1.E-7}                            # ypp Weight_treshold: list (almost) every transition
YSRC=${YSRC:-$HOME/yambo-cpu}
T=${CHI_TOOLS:-$YSRC/sbin/chi_tools}

if type module >/dev/null 2>&1 && [ -n "$SLURM_JOB_ID" ]; then
  module purge
  module use "$HOME/modulefiles"
  module load cuda_hpc_sdk/24.5
  module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
  module load yambo/5.3-cpu
  source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-${OMP_NUM_THREADS:-1}}

# --- inputs, fail fast ---
TOP=$PWD; P=$TOP/prod; J=wf_$REF
[ -f $P/$REF.in ] || { echo "!!! prod/$REF.in not found: run from the BSE folder of nqs_exact.sh"; exit 1; }
[ -f $TOP/r_setup ] || { echo "!!! r_setup not found in $TOP"; exit 1; }
[[ $REF == *_nc_* ]] && WJ=w_nc || WJ=w      # the screening the BSE reads (nqs_exact.sh CUT=0: w_nc)
ls $P/$WJ/ndb.em1s >/dev/null 2>&1 || { echo "!!! prod/$WJ/ndb.em1s not found: the screening REF reads"; exit 1; }
grep -qE '^ *BSSmod *= *"[^"]*d' $P/$REF.in || { echo "!!! prod/$REF.in: BSSmod is not the diagonalization (d): no eigenvectors"; exit 1; }
for x in yambo ypp; do which $x >/dev/null 2>&1 || { echo "!!! $x not found (module yambo/5.3-cpu; make $x in $YSRC)"; exit 1; }; done
[ -f $T/exc_kweights.py ] || { echo "!!! $T/exc_kweights.py not found: git pull in $YSRC"; exit 1; }
python3 -c "import numpy" 2>/dev/null || { echo "!!! python3 lacks numpy"; exit 1; }
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi
YNOMPI=""; ypp -h 2>&1 | grep -q nompi && YNOMPI=-nompi
low () { awk '/lowest excitation energies/{v=$0} END{sub(/.*: */,"",v); print v}' $P/r-$1_* 2>/dev/null; }
REFLOW=$(low $REF)
GAP=$(awk '/lowest transition energy of the window/{v=$NF} END{print v}' $P/r-${REF}_* 2>/dev/null)
echo "=== exciton_wf: $REF -> $J, states $STATES, $OMP_NUM_THREADS threads ($(date +%H:%M)) ==="

# --- 1. the BSE again, writing its eigenvectors ---
if [ -s $P/$J/ndb.BS_diago_Q1 ] && [ -n "$(low $J)" ] && grep -q '^ *WRbsWF' $P/$J.in 2>/dev/null; then echo "  $J exists: kept"
else
  rm -rf $P/$J $P/o-$J.* $P/r-${J}_* $P/l-${J}_* $P/LOG/l-${J}_*
  grep -v 'WRbsWF' $P/$REF.in > $P/$J.in && echo "WRbsWF" >> $P/$J.in
  t0=$SECONDS
  ( cd $P && yambo $NOMPI -F $J.in -J "$J,$WJ" > $J.out 2>&1 )
  [ -s $P/$J/ndb.BS_diago_Q1 ] && [ -n "$(low $J)" ] || { echo "!!! $J failed: prod/$J.out, prod/LOG/l-${J}_*";
    grep -h ERROR $P/LOG/l-${J}_* $P/l-${J}_* 2>/dev/null | sort -u | head -5; exit 1; }
  echo "  $J done in $(( (SECONDS - t0) / 60 )) min"
fi
[ -z "$GAP" ] && GAP=$(awk '/lowest transition energy of the window/{v=$NF} END{print v}' $P/r-${J}_* 2>/dev/null)
[ -n "$GAP" ] || { echo "!!! no 'lowest transition energy of the window' in the reports"; exit 1; }
echo "  lowest excitations [eV]: $J $(low $J)"
if [ -n "$REFLOW" ]; then
  echo "  lowest excitations [eV]: $REF $REFLOW"
  python3 -c "
import sys
a, b = [float(x) for x in '$(low $J)'.split()], [float(x) for x in '$REFLOW'.split()]
d = max(abs(x - y) for x, y in zip(a, b))
print(f'  max difference {d:.1e} eV'); sys.exit(0 if d < 1e-4 else 1)" ||
    { echo "!!! $J does not reproduce $REF: not the same calculation"; exit 1; }
fi

# --- 2. ypp: the states sorted ---
( cd $P && rm -f o-$J.exc_qpt1_* && ypp $YNOMPI -e s -J $J > ${J}_ypp_sort.out 2>&1 )
ls $P/o-$J.exc_qpt1_E_sorted >/dev/null 2>&1 || { echo "!!! ypp -e s wrote no o-$J.exc_qpt1_E_sorted: prod/${J}_ypp_sort.out"; tail -5 $P/${J}_ypp_sort.out; exit 1; }

# --- 3. ypp: weights of every transition of the STATES (input generated by ypp, then edited) ---
A=${J}_amp.in
( cd $P && rm -f $A && ypp $YNOMPI -Q -V gen -e a -F $A -J $J > ${J}_ypp_in.out 2>&1 )
[ -s $P/$A ] || { echo "!!! ypp did not write prod/$A: prod/${J}_ypp_in.out"; exit 1; }
python3 - $P/$A "$STATES" $WTHR $DEGEN <<'PY' || exit 1
import re, sys
f, states, wthr, deg = sys.argv[1:5]
lines = open(f).read().split('\n')
for key, val in [('States', f'"{states}"'), ('Weight_treshold', wthr), ('Degen_Step', f'{deg} eV'), ('BSQindex', '1')]:
    hit = [i for i, l in enumerate(lines) if re.match(rf'^\s*{key}\s*=', l)]
    if len(hit) != 1:
        sys.exit(f'!!! {f}: {len(hit)} lines set {key} (expected 1): ypp input format changed?')
    lines[hit[0]] = f'{key}= {val}'
open(f, 'w').write('\n'.join(lines))
PY
( cd $P && ypp $YNOMPI -F $A -J $J > ${J}_ypp_amp.out 2>&1 )
ls $P/o-$J.exc_qpt1_weights_at_* >/dev/null 2>&1 || { echo "!!! ypp -e a wrote no weights: prod/${J}_ypp_amp.out"; tail -5 $P/${J}_ypp_amp.out; exit 1; }

# --- 4. the radial profiles ---
python3 $T/exc_kweights.py $P/o-$J $GAP $P/${J}_kweights.dat | tee $P/${J}_kweights.txt
