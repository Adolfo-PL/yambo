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
#SBATCH --job-name=bse_wf
#SBATCH --output=log/bse_wf.o%A
#SBATCH --error=log/bse_wf.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The k-space shape of the lowest excitons, after w.sh. Run in the folder with SAVE, which holds
# bse.in and ypp.in (e.g. copies of sbin/chi_tools/inputs/exciton_wf/):
#   mkdir -p log && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/bse_wf.sh
# 1. BSE with its eigenvectors (bse.in has WRbsWF), reading the screening in prod/w/;
# 2. ypp: the weight of every transition in the lowest states (ypp.in);
# 3. exc_kweights.py: weight per ring of k points around K -> kweights.txt, kweights.dat
#    (plot: plot_exc_kweights.py). KW=<name> writes <name>.txt/.dat instead (keeps earlier tables);
#    EMAX=<eV> lists shells up to that energy above the gap (default 0.8), e.g. for higher excitons:
#    KW=kweights_high EMAX=2 sbatch .../bse_wf.sh   (with the States of ypp.in set to those excitons)
# Files: databases in prod/bse/, reports r-bse_* and outputs o-bse.* here, yambo's logs in prod/LOG/.
# ypp must be told the RIM of the BSE (RandQpts, RandGvec in ypp.in): if they differ from the BSE
# report the job stops after the BSE; fix ypp.in and resubmit (the BSE is kept).

YSRC=$HOME/yambo-cpu
module purge
module use "$HOME/modulefiles"
module load cuda_hpc_sdk/24.5
module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
module load yambo/5.3-cpu
source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi
YNOMPI=""; ypp -h 2>&1 | grep -q nompi && YNOMPI=-nompi   # an MPI ypp started without srun hangs at start

[ -f SAVE/ns.db1 ]     || { echo "!!! no SAVE here: run in the folder with SAVE"; exit 1; }
[ -f bse.in ]          || { echo "!!! no bse.in here"; exit 1; }
[ -f ypp.in ]          || { echo "!!! no ypp.in here"; exit 1; }
NQ=$(awk -F: '/IBZ K-points/{print $2+0; exit}' r_setup 2>/dev/null)
[ "$(ls prod/w/ndb.em1s_fragment_* 2>/dev/null | wc -l)" -ge "${NQ:-1}" ] ||
  { echo "!!! prod/w is incomplete (or missing): run w.sh until it reports all ${NQ:-?} q"; exit 1; }
which ypp >/dev/null 2>&1 || { echo "!!! ypp not found: make ypp in $YSRC"; exit 1; }
[ -n "$YNOMPI" ] || echo "  (ypp has no -nompi option: if it hangs with an empty log/ypp.out, it is an MPI build started without srun)"

# 1. BSE
if [ -f prod/bse/ndb.BS_diago_Q1 ]; then echo "prod/bse exists: BSE kept (to redo: delete prod/bse and r-bse_*)"
else
  echo "BSE started $(date +%H:%M)"
  yambo $NOMPI -F bse.in -J bse,w -O prod -C . > log/bse.out 2>&1
  mkdir -p prod/LOG && mv LOG/* l-bse_* prod/LOG/ 2>/dev/null; rmdir LOG 2>/dev/null
  [ -f prod/bse/ndb.BS_diago_Q1 ] || { echo "!!! BSE failed: see log/bse.out and prod/LOG/l-bse_*"; exit 1; }
  echo "BSE done $(date +%H:%M)"
fi
REP=$(ls r-bse_*optics* | head -1)
grep "lowest excitation energies" $REP

# 2. ypp: its RIM lines must equal those of the BSE
G=$(awk '/ndb.RIM\]/{f=1} f&&/Coulombian RL components/{print $NF; exit}' $REP)
Q=$(awk '/ndb.RIM\]/{f=1} f&&/RIM random points/{print $NF; exit}' $REP)
grep -q "^RandGvec= *$G RL" ypp.in && grep -q "^RandQpts= *$Q$" ypp.in ||
  { echo "!!! the BSE used RIM RandGvec= $G RL, RandQpts= $Q: put these two lines in ypp.in and resubmit"; exit 1; }
rm -f o-bse.exc_qpt1_*
ypp $YNOMPI -F ypp.in -J bse -O prod -C . > log/ypp.out 2>&1
mv l-bse_* prod/LOG/ 2>/dev/null
ls o-bse.exc_qpt1_weights_at_* >/dev/null 2>&1 || { echo "!!! ypp wrote no weights: see log/ypp.out"; exit 1; }

# 3. radial profiles
GAP=$(awk '/lowest transition energy of the window/{v=$NF} END{print v}' $REP)
KW=${KW:-kweights}
python3 $YSRC/sbin/chi_tools/exc_kweights.py o-bse $GAP $KW.dat $REP ${EMAX:+--emax=$EMAX} | tee $KW.txt
