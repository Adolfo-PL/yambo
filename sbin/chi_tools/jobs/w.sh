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
#SBATCH --job-name=w
#SBATCH --output=log/w.o%A
#SBATCH --error=log/w.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# Static screening (em1s) for a BSE. Run in the folder with SAVE, which holds w.in
# (e.g. a copy of sbin/chi_tools/inputs/exciton_wf/w.in; its CPU lines are for 24 MPI tasks):
#   mkdir -p log && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/w.sh
# Files: databases in prod/w/, report r-w_* here, yambo's per-CPU logs in prod/LOG/.
# Done = one prod/w/ndb.em1s_fragment_<q> per IBZ q of r_setup. A run stopped by the time limit is
# resumed by resubmitting: yambo checks the q already written and computes only the others.

module purge
module use "$HOME/modulefiles"
module load cuda_hpc_sdk/24.5
module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
module load yambo/5.3-cpu
source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

[ -f SAVE/ns.db1 ] || { echo "!!! no SAVE here: run in the folder with SAVE"; exit 1; }
[ -f w.in ]        || { echo "!!! no w.in here"; exit 1; }
NQ=$(awk -F: '/IBZ K-points/{print $2+0; exit}' r_setup 2>/dev/null)
[ -n "$NQ" ] || { echo "!!! no r_setup here (IBZ K-points): run yambo once in this folder"; exit 1; }
nfrag () { ls prod/w/ndb.em1s_fragment_* 2>/dev/null | wc -l; }
[ "$(nfrag)" -ge "$NQ" ] && { echo "prod/w: all $NQ q done, nothing to do (to redo: delete prod/w and r-w_*)"; exit 0; }
[ "$(nfrag)" -gt 0 ] && echo "prod/w: $(nfrag) of $NQ q done before: resuming"

echo "screening started $(date +%H:%M)"
srun -n $SLURM_NTASKS --cpus-per-task=$OMP_NUM_THREADS yambo -F w.in -J w -O prod -C . > log/w.out 2>&1
mkdir -p prod/LOG && mv LOG/* prod/LOG/ 2>/dev/null && rmdir LOG

if [ "$(nfrag)" -ge "$NQ" ]; then
  echo "screening done $(date +%H:%M): prod/w, $NQ q"
else
  echo "!!! screening not complete: $(nfrag) of $NQ q in prod/w (time limit? resubmit to resume)"
  echo "    see log/w.out and prod/LOG/l-w_*"
  grep -h ERROR prod/LOG/l-w_* r-w_* 2>/dev/null | sort -u | head -5
  exit 1
fi
