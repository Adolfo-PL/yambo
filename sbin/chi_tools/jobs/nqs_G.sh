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
#SBATCH --time=24:00:00
#SBATCH --job-name=nqs_G
#SBATCH --output=log/nqs_G.o%A
#SBATCH --error=log/nqs_G.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The static Nanoquanta kernel (q = 0) with N G vectors: does its rank, and the binding it gives,
# grow with the basis? Same transitions, screening and energies as nqs_wf.sh; only BSENGexx and
# BSENGfxc (both N RL) change. Run in the folder with SAVE, nqs.in and nqcas.in (the inputs of
# nqs_wf.sh), after w.sh and bse_wf.sh. One job per N:
#   mkdir -p log && for N in 2400 4800 9600 19200 38400; do N=$N sbatch ~/yambo-cpu/sbin/chi_tools/jobs/nqs_G.sh; done
#   N=9600 CASIDA=1 sbatch .../nqs_G.sh       # also the Casida spectrum with this kernel
#   N=9600 REF=1 sbatch .../nqs_G.sh          # also the BSE with the exchange on the same N G
# 1. export (job nqsG<N>, input nqs_G<N>.in): rank and residual of the kernel -> prod/nqsG<N>/ndb.Chi;
# 2. CASIDA=1: Casida (job nqcasG<N>) -> o-nqcasG<N>.alpha_q1_diago_bse, its 1s and binding;
# 3. REF=1: the BSE of bse.in with BSENGexx= N RL (job bseG<N>) -> o-bseG<N>.alpha_q1_diago_bse.
# Each job adds a line to nqs_G.txt (N, G, rank, residual, export wall time; 1s and binding if run).
# Cost: the export is ~20-35 min (RIM-W dominates); the Casida kernel step grows as N^2 (139 s at
# 1211 G: ~2.4 h at 9600, ~10 h at 19200 G), so CASIDA=1 is refused above 19200 RL.
# Finished steps are kept.

YSRC=$HOME/yambo-cpu
module purge
module use "$HOME/modulefiles"
module load cuda_hpc_sdk/24.5
module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
module load yambo/5.3-cpu
source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi
CASIDA=${CASIDA:-0}
REF=${REF:-0}

# checks, before anything expensive
[[ "$N" =~ ^[0-9]+$ ]] || { echo "!!! give the number of G vectors: N=<RL> sbatch nqs_G.sh"; exit 1; }
[ "$CASIDA" != 1 ] || [ "$N" -le 19200 ] || { echo "!!! CASIDA=1 with N=$N: the Casida kernel step grows as N^2 (over 24 h); run the export only"; exit 1; }
[ -f SAVE/ns.db1 ] || { echo "!!! no SAVE here: run in the folder with SAVE"; exit 1; }
for f in nqs.in nqcas.in; do [ -f $f ] || { echo "!!! no $f here (copy it from $YSRC/sbin/chi_tools/inputs/exciton_wf/)"; exit 1; }; done
[ "$REF" != 1 ] || [ -f bse.in ] || { echo "!!! REF=1 needs bse.in here"; exit 1; }
grep -q '^ *BSEChiOut *= *"nqs-res"' nqs.in || { echo "!!! nqs.in: BSEChiOut is not \"nqs-res\""; exit 1; }
grep -q '^ *BSKmod *= *"CHI"' nqcas.in      || { echo "!!! nqcas.in: BSKmod is not \"CHI\""; exit 1; }
for f in nqs.in nqcas.in; do
  grep -q '^ *BSENGexx *=' $f && grep -q '^ *BSENGfxc *=' $f || { echo "!!! $f needs both a BSENGexx and a BSENGfxc line"; exit 1; }
done
NG=$(awk -F: '/G-vectors/ && /RL space/{print $2+0; exit}' r_setup 2>/dev/null)
[ -z "$NG" ] || [ "$N" -le "$NG" ] || { echo "!!! N=$N RL: SAVE has only $NG G vectors (r_setup)"; exit 1; }
NQ=$(awk -F: '/IBZ K-points/{print $2+0; exit}' r_setup 2>/dev/null)
[ "$(ls prod/w/ndb.em1s_fragment_* 2>/dev/null | wc -l)" -ge "${NQ:-1}" ] ||
  { echo "!!! prod/w is incomplete (or missing): run w.sh until it reports all ${NQ:-?} q"; exit 1; }
mkdir -p prod/LOG
tidy () { mv LOG/* l-$1_* prod/LOG/ 2>/dev/null; rmdir LOG 2>/dev/null; }
wall () { awk '/Time-Profile/{v=$NF} END{print v}' r-$1_* 2>/dev/null; }
fail () { echo "!!! $1 failed: see log/$1.out and prod/LOG/l-$1_*"; grep -h ERROR prod/LOG/l-$1_* 2>/dev/null | sort -u | head -5; exit 1; }
setg () { sed -e "s/^ *BSENGexx *=.*/BSENGexx= $N RL/" -e "s/^ *BSENGfxc *=.*/BSENGfxc= $N RL/" $1 > $2; }
J=nqsG$N; JC=nqcasG$N; JK=nqkG$N; JB=bseG$N
echo "=== nqs_G: N = $N RL, CASIDA=$CASIDA, REF=$REF ($(date +%H:%M))"

# 1. export
setg nqs.in nqs_G$N.in
if ls prod/$J/ndb.Chi >/dev/null 2>&1; then echo "prod/$J/ndb.Chi exists: export kept (to redo: delete prod/$J and r-${J}_*)"
else
  echo "export started $(date +%H:%M)"
  yambo $NOMPI -F nqs_G$N.in -J $J,w -O prod -C . > log/$J.out 2>&1; tidy $J
  ls prod/$J/ndb.Chi >/dev/null 2>&1 || fail $J
  echo "export done $(date +%H:%M)"
fi
G=$(awk -F: '/Chi export components/{print $NF+0; exit}' r-${J}_*)
RK=$(awk -F: '/\[Chi\/BSK\] NQS: transitions \(rows\), G vectors, rank/{print $NF}' r-${J}_* | awk '{print $1, $2, $3}')
RS=$(awk -F: '/\[Chi\/BSK\] NQS: smallest kept\/largest singular value, residual/{print $NF}' r-${J}_* | awk '{print $2}')
echo "  transitions, G, rank: $RK; residual |Kf-W|/|W|: $RS; wall $(wall $J)"

# 2. Casida with this kernel (from a copy: a Casida job must not find the exporting job's BSE kernel)
bind ()   { awk '/binding energy, gap - lowest bright excitation/{v=$NF} END{print v}' $1 2>/dev/null; }
bright () { awk '/lowest bright excitation \(strength/{v=$NF} END{print v}' $1 2>/dev/null; }
E1=""; B1=""
if [ "$CASIDA" = 1 ]; then
  if [ -f o-$JC.alpha_q1_diago_bse ]; then echo "o-$JC.alpha_q1_diago_bse exists: Casida kept (to redo: delete it, prod/$JC and r-${JC}_*)"
  else
    setg nqcas.in nqcas_G$N.in
    rm -rf prod/$JK prod/$JC && mkdir -p prod/$JK && cp prod/$J/ndb.Chi* prod/$JK/
    echo "Casida started $(date +%H:%M)"
    yambo $NOMPI -F nqcas_G$N.in -J $JC,$JK,w -O prod -C . > log/$JC.out 2>&1; tidy $JC
    [ -f o-$JC.alpha_q1_diago_bse ] || fail $JC
    echo "Casida done $(date +%H:%M)"
  fi
  E1=$(bright "$(ls r-${JC}_* | head -1)"); B1=$(bind "$(ls r-${JC}_* | head -1)")
  echo "  Casida: lowest bright $E1 eV, binding $B1 eV; wall $(wall $JC)"
fi

# 3. BSE with the exchange on the same N G
if [ "$REF" = 1 ]; then
  if [ -f o-$JB.alpha_q1_diago_bse ]; then echo "o-$JB.alpha_q1_diago_bse exists: BSE kept"
  else
    setg bse.in bse_G$N.in; sed -i '/^ *WRbsWF/d' bse_G$N.in
    echo "BSE started $(date +%H:%M)"
    yambo $NOMPI -F bse_G$N.in -J $JB,w -O prod -C . > log/$JB.out 2>&1; tidy $JB
    [ -f o-$JB.alpha_q1_diago_bse ] || fail $JB
    echo "BSE done $(date +%H:%M)"
  fi
  echo "  BSE with $N RL exchange: lowest bright $(bright "$(ls r-${JB}_* | head -1)") eV, binding $(bind "$(ls r-${JB}_* | head -1)") eV"
fi

# compared with the BSE of bse_wf.sh (1200 RL exchange) and, if run, the BSE at this N
B0=$(bind "$(ls r-bse_*optics* 2>/dev/null | head -1)")
BN=$(bind "$(ls r-${JB}_* 2>/dev/null | head -1)")
[ -n "$B1" ] && [ -n "$B0" ] && python3 -c "print(f'  binding kept: {100*$B1/$B0:.1f}% of the 1200 RL BSE')"
[ -n "$B1" ] && [ -n "$BN" ] && python3 -c "print(f'  binding kept: {100*$B1/$BN:.1f}% of the BSE at $N RL')"
[ -f nqs_G.txt ] || echo "# N_RL  G  transitions  rank  residual  export_wall  1s_eV  binding_eV" > nqs_G.txt
set -- $RK
printf "%6s %6s %6s %6s %10s %10s %10s %10s\n" $N "${G:-$2}" "$1" "$3" "$RS" "$(wall $J)" "${E1:--}" "${B1:--}" >> nqs_G.txt
echo "  added to nqs_G.txt"
