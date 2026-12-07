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
#SBATCH --job-name=nqs_allq
#SBATCH --output=log/nqs_allq.o%A
#SBATCH --error=log/nqs_allq.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The static Nanoquanta kernel (BSEChiOut= "nqs-res") at every q of BSEQptR, for a TDDFT code.
# The input J.in (default J=nqs_allq) is the q = 0 export input with the q range set, e.g.
# BSEQptR 1 | 217 | on 48x48 (inputs/exciton_wf/nqs_allq.in), 1 | 61 | on 24x24. Two layouts:
#  - new (bse_wf.sh, w.sh): J.in next to SAVE; databases in prod/J/, reports here (-O prod -C .)
#  - old (nqs_exact.sh, e.g. N-0/BSE): prod/J.in, everything in prod/
#   mkdir -p log && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/nqs_allq.sh
# Long runs: split the q range over jobs, each with its own input and name, e.g.
#   nqs_q1.in (1 | 55 |), nqs_q2.in (56 | 110 |), ...   J=nqs_q1 sbatch .../nqs_allq.sh   (one per range)
# then copy every prod/nqs_q*/ndb.Chi_fragment_* and prod/nqs_q1/ndb.Chi into one folder for fxc_export.py.
# Output: prod/J/ndb.Chi*, and a table of rank and residual per q. To a file for the TDDFT code:
#   python3 ~/yambo-cpu/sbin/chi_tools/fxc_export.py prod/nqs_allq --static --no-text --out fxc_nqs_allq

module purge
module use "$HOME/modulefiles"
module load cuda_hpc_sdk/24.5
module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
module load yambo/5.3-cpu
source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi
J=${J:-nqs_allq}

if [ -f $J.in ] && [ -f SAVE/ns.db1 ]; then R=.;    RUN="yambo $NOMPI -F $J.in -J $J,w -O prod -C ."   # new layout
elif [ -f prod/$J.in ];               then R=prod; RUN="yambo $NOMPI -F $J.in -J $J,w"               # old layout
else echo "!!! no $J.in next to SAVE and no prod/$J.in (see the header)"; exit 1; fi
IN=$R/$J.in
[ -e prod/SAVE ] || [ -f SAVE/ns.db1 ] || { echo "!!! no SAVE"; exit 1; }
grep -q '^ *BSEChiOut *= *"nqs-res"' $IN || { echo "!!! $IN: BSEChiOut is not \"nqs-res\""; exit 1; }
grep -q '^ *BSEmod *= *"resonant"' $IN   || { echo "!!! $IN: BSEmod is not \"resonant\" (nqs-res is the TDA kernel)"; exit 1; }
NQ=$(awk -F: '/IBZ K-points/{print $2+0; exit}' r_setup 2>/dev/null)
ls prod/w/ndb.em1s* >/dev/null 2>&1 || { echo "!!! no screening in prod/w"; exit 1; }
nf=$(ls prod/w/ndb.em1s_fragment_* 2>/dev/null | wc -l)
[ "$nf" -eq 0 ] || [ "$nf" -ge "${NQ:-1}" ] || { echo "!!! prod/w has $nf of $NQ q: finish w.sh first"; exit 1; }
QR=$(awk '/BSEQptR/{getline; sub(/#.*/,""); gsub(/ /,""); print; exit}' $IN)
echo "$IN: q range $QR (IBZ q points of the grid: ${NQ:-?})"

if ls prod/$J/ndb.Chi >/dev/null 2>&1; then echo "prod/$J/ndb.Chi exists: run kept (to redo: delete prod/$J and $R/r-${J}_*)"
else
  echo "export started $(date +%H:%M), $OMP_NUM_THREADS threads"
  ( cd $R && $RUN ) > log/$J.out 2>&1
  [ $R = . ] && { mkdir -p prod/LOG; mv LOG/* l-${J}_* prod/LOG/ 2>/dev/null; rmdir LOG 2>/dev/null; }
  ls prod/$J/ndb.Chi >/dev/null 2>&1 || { echo "!!! export failed: see log/$J.out and prod/LOG/l-${J}_*"
    grep -h ERROR prod/LOG/l-${J}_* prod/l-${J}_* 2>/dev/null | sort -u | head -5; exit 1; }
  echo "export done $(date +%H:%M)"
fi

# rank and residual of each q, in the order of the report (the first q of the range first)
q0=${QR%%|*}
echo "  q  transitions  G  rank   residual |Kf-W|/|W|"
paste <(awk -F: '/\[Chi\/BSK\] NQS: transitions \(rows\), G vectors, rank/{print $NF}' $R/r-${J}_*) \
      <(awk -F: '/\[Chi\/BSK\] NQS: smallest kept\/largest singular value, residual/{print $NF}' $R/r-${J}_*) |
  awk -v q0=$q0 '{printf "%3d  %6d  %6d  %6d   %s\n", q0+NR-1, $1, $2, $3, $5}'
echo "fragments written: $(ls prod/$J/ndb.Chi_fragment_* 2>/dev/null | wc -l)"
