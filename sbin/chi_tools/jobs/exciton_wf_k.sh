#!/bin/bash
#
# License-Identifier: GPL
#
# Copyright (C) 2026 Adolfo Partida
#
# Authors: Adolfo Partida, with AI assistance (Claude Code)
#
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=24
#SBATCH --cpus-per-task=2
#SBATCH --partition=normal
#SBATCH --mem=150G
#SBATCH --time=24:00:00
#SBATCH --job-name=exc_wf_k
#SBATCH --output=log/exc_wf_k.o%A
#SBATCH --error=log/exc_wf_k.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The k-space shape of the lowest BSE excitons on any k grid, from scratch: is the 1.54 eV state (24x24,
# bands 13-14) a 2s state? Its node shows only on a grid whose rings of k points around K are close
# enough (48x48: ring energies 1/4 of the 24x24 ones). Run from a folder with SAVE and r_setup (QE nscf
# + p2y.sh), nothing else needed:
#   mkdir -p log && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/exciton_wf_k.sh
# 1. prod/w: the static screening, the input of the 24x24 production (N-0/BSE, prod/w.in of
#    exact_kernel.sh STAGE=w) with only the CPU lines fitted to this grid and job: 100 bands, 6 Ry,
#    slab cutoff, RIM 10^6 points / 100 RL, no ElecTemp line (the temperature stored in the SAVE);
# 2. prod/ref_b13_14.in: the BSE of the 24x24 exciton_wf run (wf_nqr1200_b13_14_ks_br0p05_n1500_ref):
#    TDA, bands 13-14, DFT energies, exchange 1200 RL, W block 3 Ry, RIM-W 15 RL, diagonalization;
# 3. exciton_wf.sh with REF=ref_b13_14, in this job with all its cores (one task): the BSE with WRbsWF,
#    ypp -e a and exc_kweights.py -> prod/wf_ref_b13_14_kweights.{txt,dat} (plot: plot_exc_kweights.py).
# Finished steps are kept (prod/w/ndb.em1s; exciton_wf.sh keeps its BSE). The 24x24 numbers to compare
# with come from the same lattice only: N-0/BSE has a = 3.1765 A, 02_test/k_* 3.1842 A (alat factors).

YSRC=${YSRC:-$HOME/yambo-cpu}
T=${CHI_TOOLS:-$YSRC/sbin/chi_tools}
REF=ref_b13_14

if type module >/dev/null 2>&1 && [ -n "$SLURM_JOB_ID" ]; then
  module purge
  module use "$HOME/modulefiles"
  module load cuda_hpc_sdk/24.5
  module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
  module load yambo/5.3-cpu
  source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-${OMP_NUM_THREADS:-1}}
NP=${SLURM_NTASKS:-1}
NT=$((NP * OMP_NUM_THREADS))                     # cores of the one-task steps (BSE, ypp)

# --- inputs, fail fast ---
TOP=$PWD; P=$TOP/prod
[ -f $TOP/SAVE/ns.db1 ] || { echo "!!! SAVE/ns.db1 not found in $TOP: run from the folder of the SAVE"; exit 1; }
[ -f $TOP/r_setup ] || { echo "!!! r_setup not found in $TOP: run yambo once there (p2y.sh does)"; exit 1; }
rs () { awk -F: -v p="$1" '$0 ~ p {sub(/^ */, "", $2); print $2; exit}' $TOP/r_setup; }
NB=$(rs '^ *Bands  '); NB=${NB%% *}
NSP=$(rs 'Spinor components'); NSP=${NSP%% *}
VB=$(rs 'Filled Bands'); VB=${VB%% *}
NK=$(rs 'IBZ K-points'); NK=${NK%% *}
NKBZ=$(rs '^ *BZ +K-points'); NKBZ=${NKBZ%% *}
GAP=$(rs 'Direct Gap  '); ALAT=$(rs 'Alat factors'); TEMP=$(rs 'Electronic Temperature')
[ -n "$NB" ] && [ -n "$NSP" ] && [ -n "$VB" ] && [ -n "$NK" ] && [ -n "$NKBZ" ] ||
  { echo "!!! r_setup: bands, spinors, filled bands or k-points not found"; exit 1; }
[ "$NSP" = 1 ] || { echo "!!! $NSP spinor components: the inputs are those of the run without SOC (bands 13-14)"; exit 1; }
[ "$VB" = 13 ] || { echo "!!! $VB filled bands: bands 13-14 are the top valence and bottom conduction band only for 13"; exit 1; }
[ "$NB" -ge 100 ] || { echo "!!! $NB bands in the SAVE: the screening needs 100 (redo the nscf with nbnd >= 100)"; exit 1; }
which yambo >/dev/null 2>&1 || { echo "!!! yambo not found (module yambo/5.3-cpu)"; exit 1; }
[ -f $T/jobs/exciton_wf.sh ] || { echo "!!! $T/jobs/exciton_wf.sh not found: git pull in $YSRC"; exit 1; }
# the checks of exciton_wf.sh that come after the screening, here before it
which ypp >/dev/null 2>&1 || { echo "!!! ypp not found (module yambo/5.3-cpu; make ypp in $YSRC)"; exit 1; }
grep -q "RandGvec" $YSRC/ypp/interface/INIT_load_ypp.F 2>/dev/null || { echo "!!! $YSRC: ypp lacks RandQpts/RandGvec: git pull there, then make ypp"; exit 1; }
[ "$(which ypp)" -nt $YSRC/ypp/interface/INIT_load_ypp.F ] || { echo "!!! $(which ypp) is older than ypp/interface/INIT_load_ypp.F: make ypp in $YSRC"; exit 1; }
[ -f $T/exc_kweights.py ] || { echo "!!! $T/exc_kweights.py not found: git pull in $YSRC"; exit 1; }
python3 -c "import numpy" 2>/dev/null || { echo "!!! python3 lacks numpy"; exit 1; }

fit () {     # ntasks cap1 cap2 cap3 -> a b c, a*b*c = ntasks, each <= its cap (as exact_kernel.sh)
  local n=$1 c1=$2 c2=$3 c3=$4 a b c
  for ((a = c1 < n ? c1 : n; a >= 1; a--)); do (( n % a )) && continue
    for ((b = c2 < n / a ? c2 : n / a; b >= 1; b--)); do (( (n / a) % b )) && continue
      c=$((n / a / b)); (( c <= c3 )) && { echo $a $b $c; return 0; }
    done
  done
  return 1
}
NC=$((100 - VB))
d=($(fit $NP $NC $NK $VB)) || { echo "!!! $NP MPI tasks do not fit the dipoles: c <= $NC, k <= $NK, v <= $VB"; exit 1; }
x=($(fit $NP $NC $NKBZ $NK)) || { echo "!!! $NP MPI tasks do not fit the screening: c <= $NC, k <= $NKBZ, q <= $NK"; exit 1; }

echo "=== exciton_wf_k: $TOP ($(date +%H:%M)) ==="
echo "  SAVE: $NB bands, $NK IBZ / $NKBZ BZ k-points (q: the same), VB $VB, direct KS gap $GAP"
echo "  alat factors $ALAT; temperature $TEMP"
echo "  BSE: $((NKBZ)) transitions (bands 13-14); MPI $NP x $OMP_NUM_THREADS threads, one-task steps $NT threads"
mkdir -p $P
[ -e $P/SAVE ] || ln -s ../SAVE $P/SAVE           # yambo runs in prod/ (as exact_kernel.sh)
[ -f $P/SAVE/ns.db1 ] || { echo "!!! prod/SAVE does not lead to the SAVE of $TOP: remove it and resubmit"; exit 1; }

# --- 1. static screening ---
if ls $P/w/ndb.em1s >/dev/null 2>&1; then echo "  prod/w/ndb.em1s exists: kept"
else
  rm -rf $P/w $P/[rl]-w_* $P/LOG/l-w_*
  cat > $P/w.in <<EOF
em1s
rim_cut
X_Threads= $OMP_NUM_THREADS
DIP_Threads= $OMP_NUM_THREADS
DIP_CPU= "${d[1]} ${d[0]} ${d[2]}"
DIP_ROLEs= "k c v"
X_and_IO_CPU= "${x[2]} 1 ${x[1]} ${x[0]} 1"
X_and_IO_ROLEs= "q g k c v"
CUTGeo= "slab z"
RandQpts= 1000000
RandGvec= 100 RL

Chimod= "hartree"
% DipBands
 1 | 100 |
%
% BndsRnXs
 1 | 100 |
%
NGsBlkXs= 6 Ry
% LongDrXs
 1.0 | 0.0 | 0.0 |
%
EOF
  echo "  screening: DIP_CPU \"${d[1]} ${d[0]} ${d[2]}\", X_and_IO_CPU \"${x[2]} 1 ${x[1]} ${x[0]} 1\" ($(date +%H:%M))"
  t0=$SECONDS
  for try in 1 2; do
    ( cd $P && srun -n $NP --cpus-per-task=$OMP_NUM_THREADS yambo -F w.in -J w > w.out 2>&1 )
    ls $P/w/ndb.em1s >/dev/null 2>&1 && break
    # Yambo race: the master writes ndb.cutoff while a slower task reads it (exact_kernel.sh)
    grep -qs "Reading File .*ndb.cutoff" $P/LOG/l-w_* $P/l-w_* && [ $try = 1 ] || break
    echo "  ndb.cutoff read while being written (MPI race): retrying"
    rm -rf $P/w/ndb.cutoff* $P/[rl]-w_* $P/LOG/l-w_*
  done
  ls $P/w/ndb.em1s >/dev/null 2>&1 || { echo "!!! screening failed: prod/w.out, prod/LOG/l-w_*"
    grep -h ERROR $P/LOG/l-w_* $P/l-w_* 2>/dev/null | sort -u | head -5; tail -5 $P/w.out; exit 1; }
  echo "  screening done in $(( (SECONDS - t0) / 60 )) min"
fi

# --- 2. the BSE input (that of the 24x24 exciton_wf run) ---
cat > $P/$REF.in <<EOF
optics
bse
bss
rim_cut
rim_w
RandGvecW= 15 RL
BSKmod= "SEX"
BSEmod= "resonant"
BSENGexx= 1200 RL
BSENGBlk= 3 Ry
BSSmod= "d"
K_Threads= $NT
DIP_Threads= $NT

CUTGeo= "slab z"
RandQpts= 1000000
RandGvec= 100 RL

% BSEQptR
 1 | 1 |
%
% DipBands
 1 | 100 |
%
% BSEBands
 13 | 14 |
%
% BEnRange
 0 | 2.914 | eV
%
% BDmRange
 0.05 | 0.05 | eV
%
BEnSteps= 1500
% BLongDir
 1.0 | 0.0 | 0.0 |
%
BSEprop= "abs"
EOF

# --- 3. BSE with eigenvectors, ypp, radial profiles: exciton_wf.sh, one task with all the cores ---
SLURM_CPUS_PER_TASK=$NT REF=$REF YSRC=$YSRC CHI_TOOLS=$T bash $T/jobs/exciton_wf.sh
