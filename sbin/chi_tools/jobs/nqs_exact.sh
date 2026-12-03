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
#SBATCH --time=06:00:00
#SBATCH --job-name=nqs_exact
#SBATCH --output=log/nqs_exact.o%A
#SBATCH --error=log/nqs_exact.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu
#
# The static Nanoquanta kernel BSEChiOut= "nqs-res"/"nqs" (doc/greens_function_fxc.md, "Static
# Nanoquanta kernel") in its exact regime, checked against the BSE: with at least as many 3D G
# as transitions the Casida matrix of the kernel is the BSE matrix, so a static Casida run with
# it must give the BSE spectrum to round-off.
#
# Run from a BSE folder of exact_kernel.sh (it holds prod/ with kx_bse.in, bcp.in and cas0.in
# from STAGE=export and STAGE=static0, and the screening prod/w):
#   mkdir -p log && sbatch nqs_exact.sh                  # resonant only (STAGE=res, the default)
#   mkdir -p log && STAGE=all sbatch nqs_exact.sh        # resonant, then coupling if it passed
#   mkdir -p log && STAGE=scan sbatch nqs_exact.sh       # exports only, rank vs basis (SCAN)
#   mkdir -p log && FORCE=1 NG_RES=3600 sbatch nqs_exact.sh  # Casida also with a projected kernel
#   mkdir -p log && BANDS=13-14 QP=0 METHOD=b sbatch nqs_exact.sh  # slides' setup, per-G inverse
#   mkdir -p log && BANDS=13-14 QP=0 BROAD=0.05 NSTEPS=1500 METHOD=m sbatch nqs_exact.sh  # MDR, fxc(w)
# Per mode (res: "nqs-res" with BSEmod= "resonant"; cpl: "nqs" with BSEmod= "coupling") and basis
# NG (RL), in prod/ (the basis is in the job names, so another NG makes new runs):
#   nq<m><NG><s>_ref  : the BSE of bcp.in in the 3D basis (no BSEGinplane, BSENGexx= NG RL)
#   nq<m><x><NG><s>_kx  : the export of kx_bse.in at q1 with the NQS mode, BSENGexx = BSENGfxc =
#                   NG RL, no BSEGinplane, BSEmod of the mode: resonant for the TDA kernels (the
#                   lean export: no coupled matrix), coupling for "nqs"; the kernel at w = 0 only,
#                   and no BSE solver after it
#   nq<m><x><NG><s>_cas : the static Casida of cas0.in in the same basis, reading the export
# <m> is r or c; <x> is empty for METHOD=c, g for METHOD=b and a for METHOD=a; <s> names the options that change
# the inputs: _b13_14 for BANDS=13-14 (BSEBands of all three inputs), _ks for QP=0 (no KfnQPdb or
# KfnQP_E: DFT energies). METHOD: c, BSEChiOut= "nqs-res"/"nqs", the inverse of the pair functions
# in (transition, G) (SVD); b, BSEChiOut= "nqsg-res", the inverse per G of the square matrix of all
# (v k1, c k2) pairs (the UCF slides read literally): resonant only, needs as many valence as
# conduction bands, never exact, so its Casida always runs (as FORCE=1); a, BSEChiOut= "nqsa-res",
# the inverse element by element (1/Phi; what b gives when the cross-k pairs vanish), resonant
# only, Casida always run. The BSE reference is shared by the three methods: a lock (a directory,
# prod/<ref>.lockd, made with mkdir) lets one job build it while another job waits for it. Not
# flock: on the cluster's shared filesystem flock is per node, so jobs on two nodes both took it.
# A lock left by a job that ended without removing it is removed once squeue no longer lists that job.
# METHOD=e: the exact kernel (BSEChiOut= "exc", f = chi0^-1 - P^-1 on the in-plane G of kx_bse.in)
# frozen at the A exciton, for the cost/accuracy comparison: (1) nqe<s>_ref, the coupled BSE of
# bcp.in in the kernel's own basis (the BSE this kernel reproduces) -> E_A, its lowest bright
# exciton; (2) nqe<s>_kx, the export of kx_bse.in at the frequencies E_A, E_A + 1 meV only;
# (3) nqe<s>_cas, the Casida run of cas0.in with BSEChiDyn on the same grid, dumping its matrix at
# E_A (BSEChiKoutW); (4) ktt_casida.py diagonalizes it (eps2 up to a constant: relative units).
# E_A is taken from the BSE: finding it from scratch needs a scan of the frozen frequency
# (exact_kernel.sh STAGE=wscan), several exports. Coupled (the exact kernel needs it); the dump is
# text of (2 N_t)^2 lines, so N_t is limited (2 N_t <= 6000).
# METHOD=m: the Marini-Del Sole-Rubio kernel (BSEChiOut= "mdr", PRL 91, 256402: W to first order in
# its off-diagonal part, its diagonal moved into the energies; needs no BSE solution), in the basis
# of METHOD=e and against the same coupled BSE (nqe<s>_ref, shared under its lock): (1) nqm<s>_kx,
# the export of kx_bse.in on the BSE's spectrum grid (BEnRange, BEnSteps, BDmRange of nqe<s>_ref;
# fxc is not interpolated in frequency, so the grids must match); (2) nqm<s>_cas, the Casida of
# cas0.in with BSEChiDyn: fxc(w) at every frequency, the spectrum without eigenvalues; (3)
# nqm<s>_cst, the static Casida with fxc(0) (eigenvalues). The summary gives the first peak of each
# spectrum, the binding (gap - peak) and its fraction of the BSE one, and the time of each step.
# BSEChiDyn holds about three (2 N_t)^2 complex(8) matrices per thread: a job whose estimate
# exceeds 80% of its memory stops before running.
# CUT (Coulomb truncation): 1, as the inputs (slab cutoff, RIM, RIM-W); norimw, the slab cutoff and
# RIM of the bare Coulomb but no RIM-W (W at q -> 0 as Yambo's default); 0, no truncation and no
# RIM at all: the screening is recomputed without them in prod/w_nc (from prod/w.in, once, under a
# lock) and the three runs read it. Job names get _nrw or _nc. Without truncation the layer
# interacts with its images: the results depend on the vacuum of the cell.
# BROAD (eV) and NSTEPS set the broadening (BDmRange) and the energy steps (BEnSteps) of the two
# spectra (BSE and Casida); they go into those two job names (_br0p05, _n1500), the export is
# unchanged. Each job writes its block of the summary at once (no interleaving with other jobs),
# with the wall time and CPU hours of each run ([Time-Profile] of its report; CPU hours = wall x
# NODE_CORES x nodes, the cores of the node the job holds) and of the two chains: BSE = the BSE
# run; Nanoquanta = export + Casida (with CUT=0 the screening w_nc is listed: both chains need it).
# The Casida run starts only if the export reports rank = transitions and residual <= 1e-6, or
# with FORCE=1 also for a projected (not exact) kernel, then labelled so: its spectrum is not
# expected to match. The two spectra are compared (max relative difference of Re and Im,
# tolerance TOL). STAGE=scan runs only the exports for each NG of SCAN (mode SCAN_MODE) and
# tabulates rank and residual in prod/nqs_scan.txt. Finished runs are kept and skipped; the
# summary goes to prod/nqs_exact_summary.txt. All runs are one MPI task with OpenMP threads (the
# export is MPI-serial); its frequency loop holds 8 NG x NG double-complex matrices per thread, so
# a basis whose estimate exceeds 80% of the job memory stops before running.

STAGE=${STAGE:-res}                  # res | cpl | all (cpl only if res passed, or FORCE=1) | scan
FORCE=${FORCE:-0}                    # 1: run the Casida also when the kernel is not exact (projection)
SCAN=${SCAN:-"1200 2400 3600"}       # STAGE=scan: bases (RL) of the exports
SCAN_MODE=${SCAN_MODE:-res}          # STAGE=scan: res or cpl
NG_RES=${NG_RES:-1200}               # RL: G vectors of the resonant-only kernel (>= transitions)
NG_CPL=${NG_CPL:-2400}               # RL: G vectors of the coupling kernel (>= 2 x transitions)
NSTEP=${NSTEP:-3}                    # frequency steps of the export
TOL=${TOL:-1e-4}                     # max relative difference of the Casida and BSE spectra
YSRC=${YSRC:-$HOME/yambo-cpu}        # the fork's source
BANDS=${BANDS:-}                     # e.g. 13-14: BSEBands of the three runs (empty: as in the inputs)
QP=${QP:-1}                          # 0: DFT energies (drop KfnQPdb/KfnQP_E from the inputs)
METHOD=${METHOD:-c}                  # c: inverse in (transition, G); b: per-G inverse; a: 1/Phi (b, a: resonant);
                                     # e: the exact kernel frozen at the A exciton; m: the MDR kernel, fxc(w)
CUT=${CUT:-1}                        # 1: as the inputs; norimw: no RIM-W; 0: no truncation, no RIM (new screening)
BROAD=${BROAD:-}                     # eV: broadening of the two spectra (empty: as the inputs)
NSTEPS=${NSTEPS:-}                   # energy steps of the two spectra (empty: as the inputs)
NODE_CORES=${NODE_CORES:-48}         # cores of one node (Stokes: 48), for the CPU hours

if type module >/dev/null 2>&1 && [ -n "$SLURM_JOB_ID" ]; then
  module purge
  module use "$HOME/modulefiles"
  module load cuda_hpc_sdk/24.5
  module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
  module load yambo/5.3-cpu
  source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-${OMP_NUM_THREADS:-1}}
NOMPI=""; yambo -h 2>&1 | grep -q nompi && NOMPI=-nompi

case $STAGE in res|cpl|all|scan) ;; *) echo "!!! STAGE=$STAGE: use res, cpl, all or scan"; exit 1;; esac
case $SCAN_MODE in res|cpl) ;; *) echo "!!! SCAN_MODE=$SCAN_MODE: use res or cpl"; exit 1;; esac
case $METHOD in c|b|a|e|m) ;; *) echo "!!! METHOD=$METHOD: use c, b, a, e or m"; exit 1;; esac
{ [ $METHOD = e ] || [ $METHOD = m ]; } && [ $STAGE != res ] && { echo "!!! METHOD=$METHOD runs its own chain: leave STAGE=res"; exit 1; }
case $QP in 0|1) ;; *) echo "!!! QP=$QP: use 1 (as the inputs) or 0 (DFT energies)"; exit 1;; esac
case $CUT in 1|0|norimw) ;; *) echo "!!! CUT=$CUT: use 1, norimw or 0"; exit 1;; esac
[ -z "$BROAD" ] || [[ $BROAD =~ ^[0-9]*\.?[0-9]+$ ]] || { echo "!!! BROAD=$BROAD: a broadening in eV, e.g. 0.05"; exit 1; }
[ -z "$NSTEPS" ] || [[ $NSTEPS =~ ^[0-9]+$ ]] || { echo "!!! NSTEPS=$NSTEPS: a number of energy steps"; exit 1; }
SPS=""                               # spectrum options: in the names of the BSE and Casida runs
[ -n "$BROAD" ] && SPS="${SPS}_br${BROAD/./p}"
[ -n "$NSTEPS" ] && SPS="${SPS}_n$NSTEPS"
SPEC=()
[ -n "$BROAD" ] && SPEC+=(ROW BDmRange " $BROAD | $BROAD | eV")
[ -n "$NSTEPS" ] && SPEC+=(SET BEnSteps "$NSTEPS")
if [ $METHOD = b ] || [ $METHOD = a ]; then   # the per-G and element-wise inverses: resonant only (TDA)
  { [ $STAGE = cpl ] || [ $STAGE = all ] || { [ $STAGE = scan ] && [ $SCAN_MODE = cpl ]; }; } &&
    { echo "!!! METHOD=$METHOD is resonant only: STAGE=res or scan with SCAN_MODE=res"; exit 1; }
  FORCE=1
fi
if [ -n "$BANDS" ]; then
  [[ $BANDS =~ ^[0-9]+-[0-9]+$ ]] || { echo "!!! BANDS=$BANDS: use first-last, e.g. 13-14"; exit 1; }
fi
SUF=""
[ -n "$BANDS" ] && SUF="${SUF}_b${BANDS/-/_}"
[ $QP = 0 ] && SUF="${SUF}_ks"
[ $CUT = norimw ] && SUF="${SUF}_nrw"
[ $CUT = 0 ] && SUF="${SUF}_nc"
WJ=w; [ $CUT = 0 ] && WJ=w_nc        # the screening the runs read
TOP=$PWD; P=$TOP/prod
SUMF=$P/nqs_exact_summary.txt        # the summary; this job's block is collected in SUM, appended at exit
SCANF=$P/nqs_scan.txt
SUM=$(mktemp $P/.nqs_sum.XXXXXX) && SCANT=$(mktemp $P/.nqs_scan.XXXXXX) || { echo "!!! cannot write in prod/"; exit 1; }
HELD=""                              # the locks this job holds, removed at exit
lock () {    # lock NAME CMD...: run CMD holding prod/NAME.lockd (mkdir is atomic across nodes)
  local n=$1 d=$P/$1.lockd who now rc; shift
  until mkdir $d 2>/dev/null; do
    who=$(cat $d/owner 2>/dev/null)    # "<job id> <host> <pid>" of the holder
    if [ -n "$who" ] && [ "${who%% *}" != local ] && squeue -h -u $USER >/dev/null 2>&1 &&
       [ -z "$(squeue -h -o %i -j ${who%% *} 2>/dev/null)" ]; then
      now=$(cat $d/owner 2>/dev/null)
      [ "$now" = "$who" ] && { echo "  $n: lock of ended job ${who%% *} removed"; rm -rf $d; }
      continue
    fi
    sleep 20
  done
  echo "${SLURM_JOB_ID:-local} $(hostname) $$" > $d/owner
  HELD="$HELD $d"
  "$@"; rc=$?
  rm -rf $d; HELD=${HELD/ $d/}
  return $rc
}
appendto () { cat $1 >> $2; }
flush () {   # this job's blocks, each appended in one piece under a lock; the locks still held
  [ -n "$HELD" ] && rm -rf $HELD
  HELD=""
  [ -s $SUM ] && lock nqs_summary appendto $SUM $SUMF
  [ -s $SCANT ] && lock nqs_scan appendto $SCANT $SCANF
  rm -f $SUM $SCANT
}
trap flush EXIT
trap 'exit 143' TERM INT             # scancel or the time limit: run flush (the EXIT trap) too

# --- the fork: the NQS kernel, and a binary built after it ---
grep -q "l_tda" $YSRC/src/bse/K_Chi_export.F 2>/dev/null || {
  echo "!!! $YSRC lacks the lean (TDA) export of the static kernels: git pull there"; exit 1; }
grep -q "TDDFT_Chi_static_nq_kernel" $YSRC/src/tddft/TDDFT_Chi_dynamic.F 2>/dev/null || {
  echo "!!! $YSRC lacks BSEChiOut= \"nqs\": git pull there (branch claude/nbd-file-generation-path-yidcr2)"; exit 1; }
[ $METHOD = b ] && { grep -q "TDDFT_Chi_perG_inverse" $YSRC/src/tddft/TDDFT_Chi_dynamic.F 2>/dev/null &&
  [ -f $YSRC/src/bse/K_Chi_cross_pairs.F ] || { echo "!!! $YSRC lacks BSEChiOut= \"nqsg-res\" (METHOD=b): git pull there"; exit 1; }; }
[ $METHOD = a ] && { grep -q "TDDFT_Chi_elementwise_inverse" $YSRC/src/tddft/TDDFT_Chi_dynamic.F 2>/dev/null ||
  { echo "!!! $YSRC lacks BSEChiOut= \"nqsa-res\" (METHOD=a): git pull there"; exit 1; }; }
[ $METHOD = m ] && { grep -q "TDDFT_Chi_mdr_response" $YSRC/src/tddft/TDDFT_Chi_dynamic.F 2>/dev/null ||
  { echo "!!! $YSRC lacks BSEChiOut= \"mdr\" (METHOD=m): git pull there"; exit 1; }; }
for f in src/bse/K_Chi_export.F src/tddft/TDDFT_Chi_dynamic.F src/bse/K_kernel.F src/bse/K_solvers.F \
         src/bse/K_driver_init.F $([ $METHOD = b ] && echo src/bse/K_Chi_cross_pairs.F) \
         $([ $METHOD = m ] && echo src/bse/K_Chi_dynamic.F); do
  [ "$(which yambo)" -nt $YSRC/$f ] || { echo "!!! $(which yambo) is older than $YSRC/$f: make yambo"; exit 1; }
done
python3 -c "import numpy" 2>/dev/null || { echo "!!! python3 lacks numpy (spectrum comparison)"; exit 1; }

# --- the BSE folder ---
for f in kx_bse.in bcp.in cas0.in; do
  [ -f $P/$f ] || { echo "!!! prod/$f not found: run exact_kernel.sh STAGE=export and STAGE=static0 here first"; exit 1; }
done
ls $P/w/ndb.em1s >/dev/null 2>&1 || { echo "!!! prod/w/ndb.em1s not found: the screening of this folder"; exit 1; }
[ $CUT = 0 ] && ! ls $P/w_nc/ndb.em1s >/dev/null 2>&1 && [ ! -f $P/w.in ] && {
  echo "!!! CUT=0 needs prod/w.in (the screening input of exact_kernel.sh STAGE=w) to build prod/w_nc"; exit 1; }
[ -f $TOP/r_setup ] || { echo "!!! r_setup not found in $TOP"; exit 1; }
NKBZ=$(awk -F: '/BZ +K-points/ && !/IBZ/{print $2+0; exit}' $TOP/r_setup)
VB=$(awk -F: '/Filled Bands/{print $2+0; exit}' $TOP/r_setup)
read BLO BHI <<< $(awk '/% *BSEBands/{getline; gsub(/\|/," "); print $1, $2; exit}' $P/kx_bse.in)
[ -n "$BANDS" ] && { BLO=${BANDS%-*}; BHI=${BANDS#*-}; }
[ -n "$NKBZ" ] && [ -n "$VB" ] && [ -n "$BLO" ] && [ -n "$BHI" ] || {
  echo "!!! cannot read BZ k, VB (r_setup) or BSEBands (prod/kx_bse.in)"; exit 1; }
[ "$BLO" -le "$VB" ] && [ "$BHI" -gt "$VB" ] || { echo "!!! bands $BLO-$BHI do not contain the VB ($VB) and a CB"; exit 1; }
NV=$(( VB - BLO + 1 )); NC=$(( BHI - VB ))
NT=$(( NKBZ * NV * NC ))   # resonant transitions of the window (upper bound)
[ $METHOD = e ] && [ $((2 * NT)) -gt 6000 ] && { echo "!!! METHOD=e: the Casida matrix dump has (2 x $NT)^2"\
  "lines and ktt_casida.py a dense $((2 * NT)) x $((2 * NT)) eigenproblem: use fewer bands (2 N_t <= 6000)"; exit 1; }
[ $METHOD = e ] && { T=${CHI_TOOLS:-$YSRC/sbin/chi_tools}; [ -f $T/ktt_casida.py ] || { echo "!!! $T/ktt_casida.py not found"; exit 1; }; }
# METHOD=m: memory of BSEChiDyn, about three (2 N_t)^2 complex(8) matrices per OpenMP thread
if [ $METHOD = m ]; then
  need=$(awk -v n=$((2 * NT)) -v t=$OMP_NUM_THREADS 'BEGIN{printf "%d", 3*16*n*n*t/1048576}')
  mem=${SLURM_MEM_PER_NODE:-0}
  [ "$mem" -gt 0 ] && [ "$need" -gt $((mem * 8 / 10)) ] && { echo "!!! METHOD=m: BSEChiDyn with 2 x $NT"\
    "transitions needs about $((need / 1024)) GB ($OMP_NUM_THREADS threads) > 80% of the job's $((mem / 1024)) GB:"\
    "fewer threads (--cpus-per-task) or fewer bands"; exit 1; }
fi
[ $METHOD = b ] && [ $NV != $NC ] && { echo "!!! METHOD=b inverts the square (v k1) x (c k2) matrix per G:"\
  "as many valence as conduction bands ($NV and $NC in bands $BLO-$BHI; e.g. BANDS=$VB-$((VB + 1)))"; exit 1; }
# exactness needs NG >= transitions (rows); a scan or FORCE=1 may use fewer
msg=""
if [ "$STAGE" != scan ] && [ "$FORCE" != 1 ] && [ $METHOD != e ] && [ $METHOD != m ]; then
  [ "$STAGE" = cpl ] || [ "$NG_RES" -ge "$NT" ] || msg="$msg\n!!! NG_RES=$NG_RES < $NT resonant transitions: the kernel cannot be exact (FORCE=1 runs the projection)"
  [ "$STAGE" = res ] || [ "$NG_CPL" -ge $((2 * NT)) ] || msg="$msg\n!!! NG_CPL=$NG_CPL < $((2 * NT)) coupled rows (FORCE=1 runs the projection)"
fi
# memory of the export's frequency loop: 8 NG x NG complex(DP) matrices per OpenMP thread; METHOD=b
# adds the pair functions of all (v k1, c k2) on NG G (single precision) and two square pair matrices per thread
memchk () {   # NG (RL; the G count is a little larger after the shell closure)
  local need mem=${SLURM_MEM_PER_NODE:-0}
  need=$(awk -v n=$1 -v t=$OMP_NUM_THREADS -v m=$METHOD -v a=$((NKBZ * NV)) 'BEGIN{
    b=8*16*(1.05*n)^2*t; if (m=="b") b+=8*a*a*1.05*n+2*16*a*a*t; printf "%d", b/1048576}')
  [ "$mem" -gt 0 ] && [ "$need" -gt $((mem * 8 / 10)) ] &&
    echo "!!! the export with $1 RL needs about $((need / 1024)) GB ($OMP_NUM_THREADS threads) > 80% of the job's $((mem / 1024)) GB: fewer threads (--cpus-per-task) or a smaller NG"
}
NGS=""
case $STAGE in res) NGS=$NG_RES;; cpl) NGS=$NG_CPL;; all) NGS="$NG_RES $NG_CPL";; scan) NGS=$SCAN;; esac
for ng in $NGS; do msg="$msg$(m=$(memchk $ng); [ -n "$m" ] && echo "\n$m")"; done
[ -z "$msg" ] || { echo -e "${msg#\\n}"; exit 1; }

# --- an input from an exact_kernel.sh one; every edited line must occur exactly once (DROP: at most) ---
mkin () {   # src dst edits... : "SET key value", "DEL key", "DROP key", "DROPF flag", "ROW block row", "ADD line", "Q1"
  python3 - "$@" <<'PY'
import re, sys
src, dst, edits = sys.argv[1], sys.argv[2], sys.argv[3:]
lines = open(src).read().split('\n')
def find(rx):
    hit = [i for i, l in enumerate(lines) if re.match(rx, l)]
    if len(hit) != 1:
        sys.exit(f'!!! {src}: {len(hit)} lines match {rx!r} (expected 1): input format changed?')
    return hit[0]
i = 0
while i < len(edits):
    e = edits[i]
    if e == 'SET':
        k, v = edits[i + 1], edits[i + 2]; i += 3
        lines[find(rf'^\s*{re.escape(k)}\s*=')] = f'{k}= {v}'
    elif e == 'DEL':
        k = edits[i + 1]; i += 2
        del lines[find(rf'^\s*{re.escape(k)}\s*(#.*)?$')]
    elif e == 'DROP':   # a "key= value" line, removed if present
        k = edits[i + 1]; i += 2
        hit = [j for j, l in enumerate(lines) if re.match(rf'^\s*{re.escape(k)}\s*=', l)]
        if len(hit) > 1:
            sys.exit(f'!!! {src}: {len(hit)} lines set {k}')
        for j in hit:
            del lines[j]
    elif e == 'DROPF':  # a flag line (runlevel), removed if present
        k = edits[i + 1]; i += 2
        hit = [j for j, l in enumerate(lines) if re.match(rf'^\s*{re.escape(k)}\s*(#.*)?$', l)]
        if len(hit) > 1:
            sys.exit(f'!!! {src}: {len(hit)} lines {k}')
        for j in hit:
            del lines[j]
    elif e == 'ADD':    # a line appended at the end
        lines.append(edits[i + 1]); i += 2
    elif e == 'ROW':    # the row of a % block, e.g. ROW BSEBands " 13 | 14 |"
        k, v = edits[i + 1], edits[i + 2]; i += 3
        lines[find(rf'^\s*%\s*{re.escape(k)}\b') + 1] = v
    elif e == 'Q1':
        i += 1
        lines[find(r'^\s*%\s*BSEQptR\b') + 1] = ' 1 | 1 |'
    else:
        sys.exit(f'!!! mkin: unknown edit {e}')
open(dst, 'w').write('\n'.join(lines))
PY
}

fresh () { rm -rf $P/$1 $P/o-$1.* $P/r-$1_* $P/l-$1_* $P/LOG/l-$1_*; }
run () {    # job -J-string done-test
  local t0=$SECONDS
  ( cd $P && yambo $NOMPI -F $1.in -J "$2" > $1.out 2>&1 )
  if ( cd $P && eval "$3" ); then echo "  $1 done in $(( (SECONDS - t0) / 60 )) min ($(date +%H:%M))"; return 0; fi
  echo "!!! $1 failed: see prod/$1.out and prod/LOG/l-$1_* (or prod/l-$1_*)"
  grep -h "ERROR" $P/LOG/l-$1_* $P/l-$1_* 2>/dev/null | sed 's/.*\[ERROR\]/  [ERROR]/' | sort -u | head -5
  return 1
}
# the report line that starts with "[Chi/BSK] <p>" (the rcond line also mentions NQS: not matched)
nqs_line () { awk -F: -v p="[Chi/BSK] $2" '{l=$0; sub(/^ */,"",l)} index(l,p)==1{v=$NF} END{print v}' $P/r-$1_* 2>/dev/null; }
low () { awk '/lowest excitation energies/{v=$0} END{sub(/.*: */,"",v); print v}' $P/r-$1_* 2>/dev/null; }
bind () { awk '/binding energy, gap - lowest excitation/{v=$NF} END{print v}' $P/r-$1_* 2>/dev/null; }
# wall seconds of a run, from "[Time-Profile]: 01h-02m-03s" (or 05m-32s, 27s, 1d-...) of its report
tsec () { awk '/Time-Profile/{v=$NF} END{n=split(v,a,"-"); t=0; for(i=1;i<=n;i++){u=substr(a[i],length(a[i]));
  x=substr(a[i],1,length(a[i])-1)+0; t+=x*(u=="d"?86400:u=="h"?3600:u=="m"?60:1)}; if (v!="") print t}' $P/r-$1_* 2>/dev/null; }
NODES=${SLURM_JOB_NUM_NODES:-1}
tline () {   # label seconds... : wall and CPU hours of the sum
  local lab=$1 t=0 x; shift
  for x in "$@"; do [ -n "$x" ] || { printf '  %-44s (time not in the report)\n' "$lab:"; return; }; t=$((t + x)); done
  awk -v l="$lab" -v t=$t -v c=$((NODE_CORES * NODES)) 'BEGIN{printf "  %-44s %7d s = %7.3f h, %8.2f CPU hours (%d cores)\n", l":", t, t/3600, t*c/3600, c}'
}

# edits of all three inputs for BANDS and QP=0
COMMON=()
[ -n "$BANDS" ] && COMMON+=(ROW BSEBands " $BLO | $BHI |")
[ $QP = 0 ] && COMMON+=(DROP KfnQPdb DROP KfnQP_E)
[ $CUT != 1 ] && COMMON+=(DROPF rim_w DROP RandGvecW)
[ $CUT = 0 ] && COMMON+=(DROPF rim_cut DROP CUTGeo DROP RandQpts DROP RandGvec)
DESC="method $METHOD, bands $BLO-$BHI, $([ $QP = 0 ] && echo 'DFT energies' || echo 'energies as in the inputs'),"\
" Coulomb: $(case $CUT in 1) echo 'as the inputs';; norimw) echo 'cutoff, no RIM-W';; 0) echo 'no cutoff, no RIM';; esac)"
# no cutoff or RIM line may survive in a generated input (CUT=0; CUT=norimw: no RIM-W line)
cutchk () {   # input
  local bad=""
  [ $CUT = 0 ] && bad=$(grep -nE '^ *(rim_cut|rim_w|CUTGeo|RandQpts|RandGvec|RandGvecW)\b' $1)
  [ $CUT = norimw ] && bad=$(grep -nE '^ *(rim_w|RandGvecW)\b' $1)
  [ -z "$bad" ] || { echo "!!! $1 still has: $bad"; return 1; }
}
# CUT=0: the screening without truncation or RIM, once, shared under a lock
wscreen () {
  [ $CUT = 0 ] || return 0
  lock w_nc wscreen_build
}
wscreen_build () {
    if ls $P/w_nc/ndb.em1s >/dev/null 2>&1; then echo "  w_nc exists: kept"
    else
      fresh w_nc
      mkin $P/w.in $P/w_nc.in DROPF rim_cut DROP CUTGeo DROP RandQpts DROP RandGvec || return 1
      cutchk $P/w_nc.in || return 1
      run w_nc w_nc "ls w_nc/ndb.em1s >/dev/null 2>&1" || return 1
    fi
}

# the BSE reference $ref (built once, under its lock; mode and mode_e set BSEMOD and NGEXX, the
# BSENGexx of the 3D basis or empty for the kernel's own basis)
ref_build () {
  if ls $P/o-$ref.*_q1_* >/dev/null 2>&1 && [ -n "$(low $ref)" ]; then echo "  $ref exists: kept"
  else
    fresh $ref
    if [ -n "$NGEXX" ]; then
      mkin $P/bcp.in $P/$ref.in SET BSEmod "$BSEMOD" DEL BSEGinplane SET BSENGexx "$NGEXX RL" "${COMMON[@]}" \
           "${SPEC[@]}" || return 1
    else
      mkin $P/bcp.in $P/$ref.in SET BSEmod "$BSEMOD" "${COMMON[@]}" "${SPEC[@]}" || return 1
    fi
    cutchk $P/$ref.in || return 1
    wscreen || return 1
    run $ref "$ref,$WJ" "ls o-$ref.*_q1_* >/dev/null 2>&1" || return 1
  fi
}

mvars () {  # res | cpl : TAG (BSE runs), XT (export and Casida), OUT (BSEChiOut), BSEMOD
  if [ $1 = res ]; then TAG=r; OUT='"nqs-res"'; BSEMOD='"resonant"'
  else TAG=c; OUT='"nqs"'; BSEMOD='"coupling"'; fi
  XT=$TAG
  [ $METHOD = b ] && { XT=${TAG}g; OUT='"nqsg-res"'; }
  [ $METHOD = a ] && { XT=${TAG}a; OUT='"nqsa-res"'; }
}
export_run () {   # m NG : the export (kept if done); sets KX ROWS NGK RANK SV RES RESP REDO KMIN (b: RCG DEV DIAG)
  local t0=$SECONDS done_l
  mvars $1; KX=nq$XT$2${SUF}_kx; REDO=0; KMIN=kept
  done_l='NQS: transitions (rows), G vectors, rank'
  [ $METHOD = b ] && done_l='NQSG: transitions (rows), G vectors'
  [ $METHOD = a ] && done_l='NQSA: transitions (rows), G vectors'
  # a resonant-only (TDA) kernel is exported from a resonant BSE (the lean export); an export made
  # before, from the coupled BSE, is redone so that its time is that of the lean one
  if [ -s $P/$KX/ndb.Chi ] && [ -n "$(nqs_line $KX "$done_l")" ] &&
     { [ $1 = cpl ] || grep -q "TDA export: kernel from the resonant BSE" $P/r-${KX}_* 2>/dev/null; }; then
    echo "  $KX exists: kept"
  else
    fresh $KX; REDO=1
    mkin $P/kx_bse.in $P/$KX.in SET BSEChiOut "$OUT" SET BSEmod "$BSEMOD" Q1 DEL BSEGinplane SET BSENGexx "$2 RL" \
         SET BSENGfxc "$2 RL" SET BEnSteps "$NSTEP" "${COMMON[@]}" || return 1
    cutchk $P/$KX.in || return 1
    wscreen || return 1
    run $KX "$KX,$WJ" "ls $KX/ndb.Chi >/dev/null 2>&1" || return 1
    KMIN=$(( (SECONDS - t0) / 60 ))
  fi
  RESP=$(nqs_line $KX 'NQS: response of E + Kf vs')
  if [ $METHOD = b ]; then
    read ROWS NGK NPAIR <<< "$(nqs_line $KX 'NQSG: transitions (rows), G vectors')"
    read RCG DEV RES <<< "$(nqs_line $KX 'NQSG: smallest rcond of the per-G pair matrices')"
    DIAG=$(nqs_line $KX 'NQSG: diagonal of the pair matrices vs the Chi vertices')
    NBAD=$(nqs_line $KX 'NQSG: G with per-G rcond below')
    RANK=-; SV=-
    [ -n "$RES" ] && [ -n "$DIAG" ] || { echo "!!! $KX: no NQSG lines in prod/r-${KX}_*"; return 1; }
    echo "  $KX: transitions $ROWS, G $NGK, (v k1, c k2) pairs $NPAIR, smallest rcond over G $RCG,"\
         "|Phi+ Phi - 1| $DEV, residual $RES, diagonal vs Chi vertices $DIAG, response check $RESP;"\
         "G with rcond below 1e-10, 1e-8, 1e-6 (of all G): $NBAD"
  elif [ $METHOD = a ]; then
    read ROWS NGK <<< "$(nqs_line $KX 'NQSA: transitions (rows), G vectors')"
    read RCG DEV RES <<< "$(nqs_line $KX 'NQSA: min/max |v|')"
    RANK=-; SV=-; NPAIR=-; DIAG=-
    [ -n "$RES" ] || { echo "!!! $KX: no NQSA lines in prod/r-${KX}_*"; return 1; }
    echo "  $KX: transitions $ROWS, G $NGK, min/max |Phi| $RCG, |Phi+ Phi - 1| $DEV, residual $RES,"\
         "response check $RESP"
  else
    read ROWS NGK RANK <<< "$(nqs_line $KX 'NQS: transitions (rows), G vectors, rank')"
    read SV RES <<< "$(nqs_line $KX 'NQS: smallest kept/largest singular value, residual')"
    [ -n "$RANK" ] && [ -n "$RES" ] || { echo "!!! $KX: no NQS lines in prod/r-${KX}_*"; return 1; }
    echo "  $KX: transitions $ROWS, G $NGK, rank $RANK, smallest kept/largest singular value $SV, residual $RES,"\
         "response check $RESP"
  fi
}

mode () {   # res | cpl : the three runs and the checks; 0 if the Casida spectrum is the BSE one (FORCE: if it ran)
  local m=$1 ng ref cas exact=1 lab
  [ $m = res ] && ng=$NG_RES || ng=$NG_CPL
  mvars $m; ref=nq$TAG$ng${SUF}${SPS}_ref; cas=nq$XT$ng${SUF}${SPS}_cas
  echo "=== $m: BSEChiOut= $OUT, BSEmod= $BSEMOD, $ng RL 3D G, $NT resonant transitions ($DESC, $NKBZ k) ==="
  # 1. the export (first: a kernel that is not exact stops before the BSE)
  export_run $m $ng || return 1
  { echo "=== $m ($(date)): BSEChiOut= $OUT, $ng RL, $DESC"
    if [ $METHOD = b ]; then
      echo "  export: transitions $ROWS, G $NGK, pairs $NPAIR, smallest rcond over G $RCG, |Phi+ Phi - 1| $DEV,"\
           "residual $RES, diagonal vs Chi vertices $DIAG, response check $RESP; G with rcond < 1e-10, 1e-8, 1e-6"\
           "(of all): $NBAD"
    elif [ $METHOD = a ]; then
      echo "  export: transitions $ROWS, G $NGK, min/max |Phi| $RCG, |Phi+ Phi - 1| $DEV, residual $RES,"\
           "response check $RESP"
    else
      echo "  export: transitions $ROWS, G $NGK, rank $RANK, singular value ratio $SV, residual $RES, response check $RESP"
    fi
  } >> $SUM
  lab='PROJECTED kernel (FORCE=1)'
  if [ $METHOD != c ]; then
    exact=0; lab="$([ $METHOD = b ] && echo PER-G || echo ELEMENT-WISE) inverse kernel (METHOD=$METHOD)"
    echo "  METHOD=$METHOD: the Casida with the $lab (residual $RES); no pass/fail" | tee -a $SUM
  elif [ "$RANK" != "$ROWS" ] || ! awk -v r="$RES" 'BEGIN{exit !(r <= 1e-6)}'; then
    exact=0
    if [ "$FORCE" != 1 ]; then
      echo "!!! $m: the kernel is not exact (rank $RANK of $ROWS, residual $RES): Casida skipped; raise"\
           "NG_$(echo $m | tr a-z A-Z) (more 3D G), or FORCE=1 to run it with the projected kernel" | tee -a $SUM
      return 1
    fi
    echo "  FORCE=1: the Casida with the projected kernel (rank $RANK of $ROWS, residual $RES); its spectrum is"\
         "not expected to match the BSE" | tee -a $SUM
  fi
  # 2. the BSE in the 3D basis, shared by the methods: one job builds it, another waits (lock)
  NGEXX=$ng
  lock $ref ref_build || return 1
  # 3. the static Casida with it
  [ $REDO = 1 ] && fresh $cas
  if ls $P/o-$cas.*_q1_* >/dev/null 2>&1; then echo "  $cas exists: kept"
  else
    fresh $cas
    mkin $P/cas0.in $P/$cas.in SET BSEmod "$BSEMOD" DEL BSEGinplane SET BSENGexx "$ng RL" \
         SET BSENGfxc "$ng RL" "${COMMON[@]}" "${SPEC[@]}" || return 1
    cutchk $P/$cas.in || return 1
    run $cas "$cas,$KX,$WJ" "ls o-$cas.*_q1_* >/dev/null 2>&1" || return 1
  fi
  # 4. the spectra
  python3 - $P $ref $cas $TOL $exact "$lab" <<'PY' | tee -a $SUM
import glob, sys
import numpy as np
p, ref, cas, tol, exact, lab = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5] == '1', sys.argv[6]
def spec(j):
    return np.loadtxt(sorted(glob.glob(f'{p}/o-{j}.*_q1_*'))[0])[:, :3]
b, c = spec(ref), spec(cas)
if b.shape != c.shape or np.max(abs(b[:, 0] - c[:, 0])) > 1e-4:
    print(f'  !!! the two spectra have different grids: {b.shape} vs {c.shape}'); sys.exit(1)
scale = max(abs(b[:, 1]).max(), abs(b[:, 2]).max())
dev = max(abs(c[:, 1] - b[:, 1]).max(), abs(c[:, 2] - b[:, 2]).max()) / scale
ib, ic = np.argmax(b[:, 1]), np.argmax(c[:, 1])
print(f'  spectrum: max |Casida - BSE| / max |BSE| = {dev:.2e} (tolerance {tol:g});'
      f' strongest peak BSE {b[ib, 0]:.4f} eV, Casida {c[ic, 0]:.4f} eV')
if not exact:
    print(f'  {lab}: no pass/fail; the difference above is the effect of the kernel')
    sys.exit(0)
print('  PASS: the static Casida with the NQS kernel gives the BSE spectrum' if dev <= tol else
      '  FAIL: the static Casida with the NQS kernel differs from the BSE')
sys.exit(0 if dev <= tol else 1)
PY
  local ok=${PIPESTATUS[0]}
  echo "  lowest excitations [eV]: BSE $(low $ref) | Casida $(low $cas)" | tee -a $SUM
  local gap=$(awk '/lowest transition energy of the window/{v=$NF} END{print v}' $P/r-${cas}_* 2>/dev/null)
  local bb=$(bind $ref); [ -z "$bb" ] && [ -n "$gap" ] && bb=$(awk -v g=$gap -v e="$(low $ref)" 'BEGIN{split(e,x," "); printf "%.6f", g-x[1]}')
  echo "  binding [eV] (lowest transition of the window - lowest excitation): BSE $bb | Casida $(bind $cas)" |
    tee -a $SUM
  { echo "  timing (from the [Time-Profile] of each report):"
    [ $CUT = 0 ] && tline "screening w_nc (needed by both chains)" "$(tsec w_nc)"
    tline "BSE: $ref" "$(tsec $ref)"
    tline "Nanoquanta: export $KX" "$(tsec $KX)"
    tline "Nanoquanta: Casida $cas" "$(tsec $cas)"
    tline "Nanoquanta: export + Casida" "$(tsec $KX)" "$(tsec $cas)"
  } | tee -a $SUM
  return $ok
}

mode_e () {   # METHOD=e: coupled BSE -> E_A; exact kernel exported at E_A; Casida matrix there; ktt_casida.py
  local ref=nqe${SUF}${SPS}_ref kx=nqe${SUF}_kx cas=nqe${SUF}_cas ea w2 gap dm wf t0 kt kl
  echo "=== METHOD=e: the exact kernel (exc) frozen at the A exciton ($DESC, $NT transitions, coupled) ==="
  echo "=== e ($(date)): exact kernel (exc, in-plane G of kx_bse.in) frozen at E_A, $DESC" >> $SUM
  # 1. the coupled BSE of the kernel's basis (bcp.in), shared under a lock -> E_A
  BSEMOD='"coupling"' NGEXX=""
  lock $ref ref_build || return 1
  ea=$(awk '/lowest bright excitation \(strength/{v=$NF} END{print v}' $P/r-${ref}_* 2>/dev/null)
  [ -n "$ea" ] || { echo "!!! $ref: no lowest bright excitation in its report"; return 1; }
  w2=$(awk -v e=$ea 'BEGIN{printf "%.6f", e + 0.001}')
  dm=$(awk '/% *BDmRange/{getline; gsub(/\|/," "); print $1; exit}' $P/kx_bse.in)
  echo "  E_A = $ea eV (lowest bright exciton of the coupled BSE $ref): kernel frozen there" | tee -a $SUM
  # 2. the exact kernel at E_A (and z = 0, always the first frequency of ndb.Chi)
  if [ -s $P/$kx/ndb.Chi ] && grep -q " $ea | $w2 | eV" $P/$kx.in 2>/dev/null; then echo "  $kx exists: kept"
  else
    fresh $kx; fresh $cas
    mkin $P/kx_bse.in $P/$kx.in SET BSEChiOut '"exc"' SET BSEmod '"coupling"' Q1 ROW BEnRange " $ea | $w2 | eV" SET BEnSteps 2 \
         "${COMMON[@]}" || return 1
    cutchk $P/$kx.in || return 1
    wscreen || return 1
    run $kx "$kx,$WJ" "ls $kx/ndb.Chi >/dev/null 2>&1" || return 1
  fi
  # 3. the Casida matrix with the kernel at E_A (BSEChiDyn on the export's grid, dumped there)
  if ls $P/o-$cas.Ktt_q1_w[0-9]* >/dev/null 2>&1; then echo "  $cas exists: kept"
  else
    fresh $cas
    mkin $P/cas0.in $P/$cas.in SET BSEmod '"coupling"' Q1 ROW BEnRange " $ea | $w2 | eV" SET BEnSteps 2 ROW BDmRange " $dm | $dm | eV" \
         DROPF BSEChiDyn ADD BSEChiDyn ADD "% BSEChiKoutW" ADD " $(awk -v e=$ea 'BEGIN{printf "%.6f | %.6f", e - 0.0005, e + 0.0005}') | eV" \
         ADD "%" "${COMMON[@]}" || return 1
    cutchk $P/$cas.in || return 1
    run $cas "$cas,$kx,$WJ" "ls o-$cas.Ktt_q1_w[0-9]* >/dev/null 2>&1" || return 1
  fi
  # 4. its eigenvalues
  wf=$(ls $P/o-$cas.Ktt_q1_w[0-9]* | head -1)
  t0=$SECONDS
  ( cd $P && python3 $T/ktt_casida.py o-$cas.Ktt_q1_transitions $(basename $wf) --spectrum nqe${SUF}${SPS}_eps2.dat \
      --eta ${BROAD:-0.05} > nqe${SUF}${SPS}_ktt.log 2>&1 ) || { tail -5 $P/nqe${SUF}${SPS}_ktt.log; return 1; }
  kt=$((SECONDS - t0))
  kl=$(grep -m1 "lowest bright:" $P/nqe${SUF}${SPS}_ktt.log)
  gap=$(awk '/lowest transition energy of the window/{v=$NF} END{print v}' $P/r-${ref}_* 2>/dev/null)
  { echo "  BSE (coupled, kernel's basis): lowest excitations $(low $ref) eV; lowest bright $ea eV;"\
         "binding $(awk -v g=$gap -v e=$ea 'BEGIN{if (g!="") printf "%.6f", g-e}') eV"
    echo "  frozen exact kernel at E_A (ktt_casida.py):${kl#*:}"
    echo "  spectrum (eps2 up to a constant): prod/nqe${SUF}${SPS}_eps2.dat"
    echo "  timing (from the [Time-Profile] of each report; ktt_casida.py: wall of this job):"
    tline "BSE (coupled, kernel's basis): $ref" "$(tsec $ref)"
    tline "exact kernel: export $kx" "$(tsec $kx)"
    tline "exact kernel: Casida matrix $cas" "$(tsec $cas)"
    tline "exact kernel: diagonalization (ktt_casida)" "$kt"
    tline "exact kernel: export + Casida + diag" "$(tsec $kx)" "$(tsec $cas)" "$kt"
    echo "  (E_A was taken from the BSE above; from scratch it needs a scan of the frozen frequency)"
  } | tee -a $SUM
}

mode_m () {   # METHOD=m: coupled BSE (shared with e); MDR kernel on its grid; Casida with fxc(w) and fxc(0)
  local ref=nqe${SUF}${SPS}_ref kx=nqm${SUF}${SPS}_kx cas=nqm${SUF}${SPS}_cas cst=nqm${SUF}${SPS}_cst
  local lo hi ns dm gap chk g
  echo "=== METHOD=m: the MDR kernel, fxc(w) and fxc(0), against the coupled BSE ($DESC, $NT transitions) ==="
  echo "=== m ($(date)): MDR kernel (mdr, in-plane G of kx_bse.in), fxc(w) and fxc(0), $DESC" >> $SUM
  # 1. the coupled BSE of the kernel's basis (bcp.in), shared with METHOD=e under its lock
  BSEMOD='"coupling"' NGEXX=""
  lock $ref ref_build || return 1
  read lo hi <<< $(awk '/% *BEnRange/{getline; gsub(/\|/," "); print $1, $2; exit}' $P/$ref.in)
  ns=$(awk -F= '/^ *BEnSteps *=/{print $2+0; exit}' $P/$ref.in)
  dm=$(awk '/% *BDmRange/{getline; gsub(/\|/," "); print $1; exit}' $P/$ref.in)
  gap=$(awk '/lowest transition energy of the window/{v=$NF} END{print v}' $P/r-${ref}_* 2>/dev/null)
  [ -n "$lo" ] && [ -n "$hi" ] && [ -n "$ns" ] && [ -n "$dm" ] && [ -n "$gap" ] || {
    echo "!!! $ref: cannot read BEnRange, BEnSteps, BDmRange (prod/$ref.in) or the gap (its report)"; return 1; }
  g=(ROW BEnRange " $lo | $hi | eV" SET BEnSteps "$ns" ROW BDmRange " $dm | $dm | eV")
  echo "  grid of the BSE: $lo-$hi eV, $ns steps, broadening $dm eV (export and Casida use it)" | tee -a $SUM
  # 2. the MDR kernel on that grid (z = 0 first, then the grid)
  if [ -s $P/$kx/ndb.Chi ] && grep -qF " $lo | $hi | eV" $P/$kx.in 2>/dev/null && grep -qF " $dm | $dm | eV" $P/$kx.in &&
     grep -qE "^ *BEnSteps *= *$ns *$" $P/$kx.in; then echo "  $kx exists: kept"
  else
    fresh $kx; fresh $cas; fresh $cst
    mkin $P/kx_bse.in $P/$kx.in SET BSEChiOut '"mdr"' SET BSEmod '"coupling"' Q1 "${g[@]}" "${COMMON[@]}" || return 1
    cutchk $P/$kx.in || return 1
    wscreen || return 1
    run $kx "$kx,$WJ" "ls $kx/ndb.Chi >/dev/null 2>&1" || return 1
  fi
  chk=$(nqs_line $kx 'MDR: P of the exchange-free matrix vs the exact P')
  echo "  export: P of the exchange-free matrix vs the exact P (must be ~0: the exchange removed is the BSE's) ${chk:--}" |
    tee -a $SUM
  # 3. Casida with fxc(w) (BSEChiDyn: the spectrum) and with fxc(0) (static: eigenvalues)
  if ls $P/o-$cas.*_q1_chidyn_bse >/dev/null 2>&1; then echo "  $cas exists: kept"
  else
    fresh $cas
    mkin $P/cas0.in $P/$cas.in SET BSEmod '"coupling"' Q1 "${g[@]}" DROPF BSEChiDyn ADD BSEChiDyn "${COMMON[@]}" || return 1
    cutchk $P/$cas.in || return 1
    run $cas "$cas,$kx,$WJ" "ls o-$cas.*_q1_chidyn_bse >/dev/null 2>&1" || return 1
  fi
  if ls $P/o-$cst.*_q1_* >/dev/null 2>&1; then echo "  $cst exists: kept"
  else
    fresh $cst
    mkin $P/cas0.in $P/$cst.in SET BSEmod '"coupling"' Q1 "${g[@]}" DROPF BSEChiDyn "${COMMON[@]}" || return 1
    cutchk $P/$cst.in || return 1
    run $cst "$cst,$kx,$WJ" "ls o-$cst.*_q1_* >/dev/null 2>&1" || return 1
  fi
  # 4. the spectra: first peak (a local maximum of Im above 2% of the largest), binding, difference
  python3 - $P $ref $cas $cst $gap <<'PY' | tee -a $SUM
import glob, sys
import numpy as np
p, ref, cas, cst, gap = *sys.argv[1:5], float(sys.argv[5])
def spec(j, tail):
    f = sorted(glob.glob(f'{p}/o-{j}.*_q1_{tail}'))
    return np.loadtxt(f[0], comments='#')[:, :2] if f else None
def peak(s):
    w, y = s[:, 0], s[:, 1]
    for j in range(1, len(w) - 1):
        if y[j] >= y[j - 1] and y[j] > y[j + 1] and y[j] >= 0.02 * y.max():
            return w[j], y[j]
    return None, None
b = spec(ref, 'diago_bse')
eb, hb = peak(b)
print(f'  gap (lowest transition of the window) {gap:.4f} eV; first peak: BSE {eb:.4f} eV, binding {gap - eb:.4f} eV')
for lab, s in [('MDR fxc(w), BSEChiDyn', spec(cas, 'chidyn_bse')), ('MDR fxc(0), static', spec(cst, 'diago_bse'))]:
    if s is None:
        print(f'  {lab}: no spectrum'); continue
    if s.shape != b.shape or np.max(abs(s[:, 0] - b[:, 0])) > 1e-4:
        print(f'  {lab}: grid differs from the BSE ({s.shape} vs {b.shape})'); continue
    e, h = peak(s)
    dev = abs(s[:, 1] - b[:, 1]).max() / abs(b[:, 1]).max()
    neg = s[:, 1].min() / s[:, 1].max()
    if e is None:
        print(f'  {lab}: no peak; max |Im - BSE| / max |Im BSE| = {dev:.2e}'); continue
    print(f'  {lab}: first peak {e:.4f} eV (height {h / hb:.3f} of the BSE one), binding {gap - e:.4f} eV ='
          f' {100 * (gap - e) / (gap - eb):.0f}% of the BSE; max |Im - BSE| / max |Im BSE| = {dev:.2e};'
          f' min/max Im {neg:.2e}{"  (negative absorption)" if neg < -1e-3 else ""}')
PY
  echo "  lowest excitations [eV]: BSE $(low $ref) | MDR fxc(0), static Casida $(low $cst)" | tee -a $SUM
  { echo "  spectra: prod/o-$ref.*_q1_diago_bse, prod/o-$cas.*_q1_chidyn_bse, prod/o-$cst.*_q1_diago_bse"
    echo "  timing (from the [Time-Profile] of each report):"
    tline "BSE (coupled, kernel's basis): $ref" "$(tsec $ref)"
    tline "MDR: export $kx" "$(tsec $kx)"
    tline "MDR: Casida fxc(w) $cas" "$(tsec $cas)"
    tline "MDR: Casida fxc(0) $cst" "$(tsec $cst)"
    tline "MDR: export + Casida fxc(w)" "$(tsec $kx)" "$(tsec $cas)"
  } | tee -a $SUM
}

scan () {   # the exports of SCAN_MODE for each NG of SCAN: rank and residual vs basis
  local ng out=$SCANT
  mvars $SCAN_MODE
  { echo "# nqs scan ($(date)): BSEChiOut= $OUT, $NT resonant transitions ($DESC, $NKBZ k)"
    if [ $METHOD != c ]; then
      echo "# method $METHOD: rcond = smallest over G of the pair matrices (b) or min/max |Phi| (a); dev = |Phi+ Phi - 1|/|1|"
      printf '# %7s %7s %7s %12s %12s %12s %12s %6s\n' NG_RL G rows rcond dev residual response min
    else
      echo "# exact needs rank = rows and residual <= 1e-6; sv = smallest kept/largest singular value (cut 1e-6)"
      printf '# %7s %7s %7s %7s %12s %12s %12s %6s\n' NG_RL G rows rank sv residual response min
    fi
  } | tee -a $out
  for ng in $SCAN; do
    echo "=== scan: $ng RL ($(date +%H:%M)) ==="
    export_run $SCAN_MODE $ng || { echo "!!! $ng RL failed: next basis" | tee -a $out; continue; }
    if [ $METHOD != c ]; then
      printf '  %7s %7s %7s %12s %12s %12s %12s %6s\n' $ng $NGK $ROWS $RCG $DEV $RES "${RESP:--}" $KMIN | tee -a $out
    else
      printf '  %7s %7s %7s %7s %12s %12s %12s %6s\n' $ng $NGK $ROWS $RANK $SV $RES "${RESP:--}" $KMIN | tee -a $out
    fi
  done
}

echo "=== job ${SLURM_JOB_ID:-local} ($(date)): $(basename $TOP), STAGE=$STAGE, $DESC" >> $SUM
echo "=== nqs_exact: $(basename $TOP), STAGE=$STAGE, FORCE=$FORCE, $DESC, 1 task x $OMP_NUM_THREADS threads ($(date +%H:%M)) ==="
[ $METHOD = e ] && { mode_e; exit $?; }
[ $METHOD = m ] && { mode_m; exit $?; }
case $STAGE in
  res)  mode res; exit $? ;;
  cpl)  mode cpl; exit $? ;;
  all)  mode res || [ "$FORCE" = 1 ] || { echo "!!! resonant-only check failed: coupling not run"; exit 1; }
        mode cpl; exit $? ;;
  scan) scan; exit 0 ;;
esac
