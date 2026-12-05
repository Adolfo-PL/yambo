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
# The static Nanoquanta kernel (BSEChiOut= "nqs-res") at every q of the grid, for a TDDFT code.
# Run in the BSE folder of nqs_exact.sh (e.g. N-0/BSE), which holds prod/ with the screening prod/w.
# Input: prod/nqs_allq.in, a copy of the q = 0 export input with the q range set to all IBZ q:
#   cp prod/nqr1200_b13_14_ks_kx.in prod/nqs_allq.in      # then edit BSEQptR to  1 | 61 |  (24x24)
#   mkdir -p log && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/nqs_allq.sh
# Output: prod/nqs_allq/ndb.Chi*, and a table of rank and residual per q (q = 1 must equal the
# q = 0 run). To a file for the TDDFT code (double precision, no text):
#   python3 ~/yambo-cpu/sbin/chi_tools/fxc_export.py prod/nqs_allq --static --no-text --out fxc_nqs_allq

module purge
module use "$HOME/modulefiles"
module load cuda_hpc_sdk/24.5
module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
module load yambo/5.3-cpu
source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi
IN=prod/nqs_allq.in

[ -f $IN ]               || { echo "!!! no $IN: copy the q = 0 export input and set BSEQptR (see the header)"; exit 1; }
[ -f prod/w/ndb.em1s ]   || { echo "!!! no prod/w/ndb.em1s here: run in the BSE folder of nqs_exact.sh"; exit 1; }
[ -e prod/SAVE ]         || { echo "!!! no prod/SAVE: run in the BSE folder of nqs_exact.sh"; exit 1; }
grep -q '^ *BSEChiOut *= *"nqs-res"' $IN || { echo "!!! $IN: BSEChiOut is not \"nqs-res\""; exit 1; }
grep -q '^ *BSEmod *= *"resonant"' $IN   || { echo "!!! $IN: BSEmod is not \"resonant\" (nqs-res is the TDA kernel)"; exit 1; }
NQ=$(awk -F: '/IBZ K-points/{print $2+0; exit}' r_setup 2>/dev/null)
QR=$(awk '/BSEQptR/{getline; gsub(/ /,""); print; exit}' $IN)
echo "q range of $IN: $QR (IBZ q points of the grid: ${NQ:-?})"
[ "$QR" = "1|${NQ}|" ] || echo "  (not all q: fine for a test, but the TDDFT code needs 1 | $NQ |)"

if ls prod/nqs_allq/ndb.Chi >/dev/null 2>&1; then echo "prod/nqs_allq/ndb.Chi exists: run kept (to redo: delete prod/nqs_allq and prod/r-nqs_allq_*)"
else
  echo "export started $(date +%H:%M), $OMP_NUM_THREADS threads"
  ( cd prod && yambo $NOMPI -F nqs_allq.in -J "nqs_allq,w" ) > log/nqs_allq.out 2>&1
  ls prod/nqs_allq/ndb.Chi >/dev/null 2>&1 || { echo "!!! export failed: see log/nqs_allq.out and prod/LOG/l-nqs_allq_*"
    grep -h ERROR prod/LOG/l-nqs_allq_* prod/l-nqs_allq_* 2>/dev/null | sort -u | head -5; exit 1; }
  echo "export done $(date +%H:%M)"
fi

# rank and residual of each q, in the order of the report (q = 1, 2, ...)
echo "  q  transitions  G  rank   residual |Kf-W|/|W|"
paste <(awk -F: '/\[Chi\/BSK\] NQS: transitions \(rows\), G vectors, rank/{print $NF}' prod/r-nqs_allq_*) \
      <(awk -F: '/\[Chi\/BSK\] NQS: smallest kept\/largest singular value, residual/{print $NF}' prod/r-nqs_allq_*) |
  awk '{printf "%3d  %6d  %6d  %6d   %s\n", NR, $1, $2, $3, $5}'
echo "fragments written: $(ls prod/nqs_allq/ndb.Chi_fragment_* 2>/dev/null | wc -l)"
