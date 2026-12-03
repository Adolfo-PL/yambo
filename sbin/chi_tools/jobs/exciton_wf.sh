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
# 2. ypp -e a: the weight |A_t|^2 and energy of every transition of the STATES (degenerate states within
#    DEGEN eV merged, i.e. the K and K' partners), o-wf_<REF>.exc_qpt1_weights_at_<N>. ypp checks the RIM
#    of the BSE stored in ndb.BS_diago (RL components, random points): they are copied into its input
#    from the ndb.RIM lines of the BSE report (needs the fork's ypp, which reads RandQpts/RandGvec);
# 3. exc_kweights.py: the mean weight per transition of each shell of equal transition energy (rings of
#    k points around K), per state, with a 1s-like / 2s-like reading; state energies from the BSE
#    report (its lowest 6); prod/wf_<REF>_kweights.dat (plot: plot_exc_kweights.py).
# (ypp -e s is not used: in sort mode ypp reads no input, so it cannot pass the RIM check.)

REF=${REF:-nqr1200_b13_14_ks_br0p05_n1500_ref}  # the BSE input in prod/ (TDA, bands 13-14, DFT energies)
STATES=${STATES:-"1 - 6"}                      # ypp States: indexes of the BSE states, by energy (energies: 6)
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
grep -q "RandGvec" $YSRC/ypp/interface/INIT_load_ypp.F 2>/dev/null || { echo "!!! $YSRC: ypp lacks RandQpts/RandGvec: git pull there, then make ypp"; exit 1; }
[ "$(which ypp)" -nt $YSRC/ypp/interface/INIT_load_ypp.F ] || { echo "!!! $(which ypp) is older than ypp/interface/INIT_load_ypp.F: make ypp in $YSRC"; exit 1; }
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

# RIM of the BSE (ndb.RIM section of its report; none: no RIM lines for ypp)
RIMG=$(awk '/ndb.RIM\]/{f=1} f&&/Coulombian RL components/{print $NF; exit}' $P/r-${J}_* 2>/dev/null)
RIMQ=$(awk '/ndb.RIM\]/{f=1} f&&/RIM random points/{print $NF; exit}' $P/r-${J}_* 2>/dev/null)
if grep -q '^ *rim_cut' $P/$J.in; then
  [ -n "$RIMG" ] && [ -n "$RIMQ" ] || { echo "!!! $J uses RIM but its report has no ndb.RIM lines (RL components, random points)"; exit 1; }
  echo "  RIM of the BSE: $RIMG RL components, $RIMQ random points (copied into the ypp input)"
fi

# --- 2. ypp: weights of every transition of the STATES (input generated by ypp, then edited) ---
A=${J}_amp.in
( cd $P && rm -f $A o-$J.exc_qpt1_* && ypp $YNOMPI -Q -V gen -e a -F $A -J $J > ${J}_ypp_in.out 2>&1 )
[ -s $P/$A ] || { echo "!!! ypp did not write prod/$A: prod/${J}_ypp_in.out"; exit 1; }
python3 - $P/$A "$STATES" $WTHR $DEGEN "$RIMQ" "$RIMG" <<'PY' || exit 1
import re, sys
f, states, wthr, deg, rimq, rimg = sys.argv[1:7]
lines = open(f).read().split('\n')
edits = [('States', f'"{states}"'), ('Weight_treshold', wthr), ('Degen_Step', f'{deg} eV'), ('BSQindex', '1')]
for key, val in edits:
    hit = [i for i, l in enumerate(lines) if re.match(rf'^\s*{key}\s*=', l)]
    if len(hit) != 1:
        sys.exit(f'!!! {f}: {len(hit)} lines set {key} (expected 1): ypp input format changed?')
    lines[hit[0]] = f'{key}= {val}'
# the RIM of the BSE: set if ypp wrote the line (verbosity RL), else appended
for key, val in ([('RandQpts', rimq), ('RandGvec', f'{rimg} RL')] if rimg else []):
    hit = [i for i, l in enumerate(lines) if re.match(rf'^\s*{key}\s*=', l)]
    if len(hit) > 1:
        sys.exit(f'!!! {f}: {len(hit)} lines set {key}')
    if hit: lines[hit[0]] = f'{key}= {val}'
    else: lines.append(f'{key}= {val}')
open(f, 'w').write('\n'.join(lines) + '\n')
PY
( cd $P && ypp $YNOMPI -F $A -J $J > ${J}_ypp_amp.out 2>&1 )
ls $P/o-$J.exc_qpt1_weights_at_* >/dev/null 2>&1 || { echo "!!! ypp -e a wrote no weights: prod/${J}_ypp_amp.out,"\
  "prod/r-${J}_amplitude* (*ERR* lines: the database values ypp's input does not match)"; tail -5 $P/${J}_ypp_amp.out
  grep -h '\*ERR\*\|WARNING' $P/r-${J}_* $P/l-${J}_* 2>/dev/null | sort -u | head; exit 1; }

# --- 3. the radial profiles ---
python3 $T/exc_kweights.py $P/o-$J $GAP $P/${J}_kweights.dat "$(ls $P/r-${J}_*bse* | head -1)" | tee $P/${J}_kweights.txt
