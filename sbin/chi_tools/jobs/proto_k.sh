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
#SBATCH --job-name=proto_k
#SBATCH --output=log/proto_k.o%A
#SBATCH --error=log/proto_k.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The kernel prototypes (static Nanoquanta, window model, swin, pole form) on this grid, for figures.
# Run in the folder with SAVE, after w.sh, with nqs.in next to SAVE (the q = 0 export of nqs_wf.sh):
#   mkdir -p log && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/proto_k.sh
# 1. dump: the export of nqs.in again as job nqsd, with YAMBO_CHI_PROTO_DUMP set, writes the BSE matrix,
#    its W part and the pair functions to prod/proto.dump (16 N_t^2 bytes per matrix: 0.2 GB at 2304
#    transitions). Needs a yambo whose K_Chi_export.F has the dump (branch claude/great-brahmagupta-nztd71);
#    the report must say "prototype dump written";
# 2. proto/proto_spectra.py on it: the lowest bright states of every model (printed) and their spectra
#    in proto_spectra.dat (plot: plot_proto_spectra.py). Finished steps are kept.

YSRC=$HOME/yambo-cpu
PROTO=$YSRC/sbin/chi_tools/proto
module purge
module use "$HOME/modulefiles"
module load cuda_hpc_sdk/24.5
module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
module load yambo/5.3-cpu
source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi

[ -f SAVE/ns.db1 ] || { echo "!!! no SAVE here: run in the folder with SAVE"; exit 1; }
[ -f nqs.in ]      || { echo "!!! no nqs.in here (copy it from $YSRC/sbin/chi_tools/inputs/exciton_wf/)"; exit 1; }
grep -q '^ *BSEChiOut *= *"nqs-res"' nqs.in || { echo "!!! nqs.in: BSEChiOut is not \"nqs-res\""; exit 1; }
for f in proto_io.py proto_kernels.py proto_spectra.py; do
  [ -f $PROTO/$f ] || { echo "!!! $PROTO/$f not found (git restore it from the branches, see the header)"; exit 1; }; done
python3 -c "import numpy" 2>/dev/null || { echo "!!! python3 lacks numpy"; exit 1; }
NQ=$(awk -F: '/IBZ K-points/{print $2+0; exit}' r_setup 2>/dev/null)
[ "$(ls prod/w/ndb.em1s_fragment_* 2>/dev/null | wc -l)" -ge "${NQ:-1}" ] ||
  { echo "!!! prod/w is incomplete (or missing): run w.sh until it reports all ${NQ:-?} q"; exit 1; }
DUMP=$PWD/prod/proto.dump
mkdir -p prod/LOG

# 1. the dump
if [ -s $DUMP ] && grep -q "prototype dump written" r-nqsd_* 2>/dev/null; then echo "$DUMP exists: kept (to redo: delete it, prod/nqsd and r-nqsd_*)"
else
  rm -rf prod/nqsd r-nqsd_* $DUMP
  echo "dump export started $(date +%H:%M)"
  YAMBO_CHI_PROTO_DUMP=$DUMP yambo $NOMPI -F nqs.in -J nqsd,w -O prod -C . > log/nqsd.out 2>&1
  mv LOG/* l-nqsd_* prod/LOG/ 2>/dev/null; rmdir LOG 2>/dev/null
  grep -q "prototype dump written" r-nqsd_* 2>/dev/null && [ -s $DUMP ] ||
    { echo "!!! no dump: this yambo has no prototype dump (build it from the theory branch), or the export failed:"\
        "log/nqsd.out, prod/LOG/l-nqsd_*"; grep -h ERROR prod/LOG/l-nqsd_* 2>/dev/null | sort -u | head -5; exit 1; }
  echo "dump done $(date +%H:%M): $(du -h $DUMP | cut -f1)"
fi

# 2. the models and their spectra
echo "models started $(date +%H:%M)"
PYTHONPATH=$PROTO python3 $PROTO/proto_spectra.py $DUMP proto_spectra.dat | tee proto_spectra.txt
[ -s proto_spectra.dat ] || { echo "!!! proto_spectra.py wrote no proto_spectra.dat"; exit 1; }
