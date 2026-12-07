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
#SBATCH --time=08:00:00
#SBATCH --job-name=nqs_wf
#SBATCH --output=log/nqs_wf.o%A
#SBATCH --error=log/nqs_wf.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The static Nanoquanta kernel at q = 0 and its TDDFT (Casida) spectrum, against the BSE of bse_wf.sh.
# Run in the folder with SAVE, after w.sh and bse_wf.sh, with nqs.in and nqcas.in next to SAVE
# (copies of sbin/chi_tools/inputs/exciton_wf/: the BSE of bse.in with BSEChiOut, and the Casida run):
#   mkdir -p log && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/nqs_wf.sh
# 1. export: the BSE of nqs.in writes the kernel to prod/nqs0/ndb.Chi (report: rank, residual);
# 2. Casida: nqcas.in with the kernel (a copy in prod/nqk/) -> o-nqcas.alpha_q1_diago_bse;
# 3. binding energy of the BSE (r-bse_*) and of the Casida run, and the fraction kept.
# Plot: plot_eps2_bse_vs_nq.py (o-bse.* and o-nqcas.*). Finished steps are kept.

YSRC=$HOME/yambo-cpu
module purge
module use "$HOME/modulefiles"
module load cuda_hpc_sdk/24.5
module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
module load yambo/5.3-cpu
source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi

[ -f SAVE/ns.db1 ] || { echo "!!! no SAVE here: run in the folder with SAVE"; exit 1; }
for f in nqs.in nqcas.in; do [ -f $f ] || { echo "!!! no $f here (copy it from $YSRC/sbin/chi_tools/inputs/exciton_wf/)"; exit 1; }; done
grep -q '^ *BSEChiOut *= *"nqs-res"' nqs.in || { echo "!!! nqs.in: BSEChiOut is not \"nqs-res\""; exit 1; }
grep -q '^ *BSKmod *= *"CHI"' nqcas.in      || { echo "!!! nqcas.in: BSKmod is not \"CHI\""; exit 1; }
g1=$(awk '/^ *BSENGfxc/{print $2}' nqs.in); g2=$(awk '/^ *BSENGfxc/{print $2}' nqcas.in)
[ -n "$g1" ] && [ "$g1" = "$g2" ] || { echo "!!! BSENGfxc differs: nqs.in '$g1', nqcas.in '$g2'"; exit 1; }
NQ=$(awk -F: '/IBZ K-points/{print $2+0; exit}' r_setup 2>/dev/null)
[ "$(ls prod/w/ndb.em1s_fragment_* 2>/dev/null | wc -l)" -ge "${NQ:-1}" ] ||
  { echo "!!! prod/w is incomplete (or missing): run w.sh until it reports all ${NQ:-?} q"; exit 1; }
REF=$(ls r-bse_*optics* 2>/dev/null | head -1)
[ -n "$REF" ] || echo "  (no r-bse_* report here: run bse_wf.sh for the BSE to compare with)"
mkdir -p prod/LOG
tidy () { mv LOG/* l-$1_* prod/LOG/ 2>/dev/null; rmdir LOG 2>/dev/null; }
wall () { awk '/Time-Profile/{v=$NF} END{print v}' r-$1_* 2>/dev/null; }

# 1. export
if ls prod/nqs0/ndb.Chi >/dev/null 2>&1; then echo "prod/nqs0/ndb.Chi exists: export kept (to redo: delete prod/nqs0 and r-nqs0_*)"
else
  echo "export started $(date +%H:%M)"
  yambo $NOMPI -F nqs.in -J nqs0,w -O prod -C . > log/nqs0.out 2>&1; tidy nqs0
  ls prod/nqs0/ndb.Chi >/dev/null 2>&1 || { echo "!!! export failed: see log/nqs0.out and prod/LOG/l-nqs0_*"
    grep -h ERROR prod/LOG/l-nqs0_* 2>/dev/null | sort -u | head -5; exit 1; }
  echo "export done $(date +%H:%M)"
fi
grep -h "\[Chi/BSK\] NQS: transitions\|\[Chi/BSK\] NQS: smallest kept" r-nqs0_* | sed 's/^ */  /'

# 2. Casida with the kernel (from a copy: a Casida job must not find the exporting job's BSE kernel)
if [ -f o-nqcas.alpha_q1_diago_bse ]; then echo "o-nqcas.alpha_q1_diago_bse exists: Casida kept (to redo: delete it, prod/nqcas and r-nqcas_*)"
else
  rm -rf prod/nqk prod/nqcas && mkdir -p prod/nqk && cp prod/nqs0/ndb.Chi* prod/nqk/
  echo "Casida started $(date +%H:%M)"
  yambo $NOMPI -F nqcas.in -J nqcas,nqk,w -O prod -C . > log/nqcas.out 2>&1; tidy nqcas
  [ -f o-nqcas.alpha_q1_diago_bse ] || { echo "!!! Casida failed: see log/nqcas.out and prod/LOG/l-nqcas_*"
    grep -h ERROR prod/LOG/l-nqcas_* 2>/dev/null | sort -u | head -5; exit 1; }
  echo "Casida done $(date +%H:%M)"
fi

# 3. binding energies (gap - lowest bright excitation)
bind () { awk '/binding energy, gap - lowest bright excitation/{v=$NF} END{print v}' $1 2>/dev/null; }
bright () { awk '/lowest bright excitation \(strength/{v=$NF} END{print v}' $1 2>/dev/null; }
CAS=$(ls r-nqcas_* 2>/dev/null | head -1)
B1=$(bind "$REF"); B2=$(bind "$CAS")
echo "  BSE:     lowest bright $(bright "$REF") eV, binding ${B1:-?} eV"
echo "  Casida:  lowest bright $(bright "$CAS") eV, binding ${B2:-?} eV"
[ -n "$B1" ] && [ -n "$B2" ] && python3 -c "print(f'  Nanoquanta keeps {100*$B2/$B1:.1f}% of the BSE binding')"
echo "  wall time: export $(wall nqs0), Casida $(wall nqcas)"
