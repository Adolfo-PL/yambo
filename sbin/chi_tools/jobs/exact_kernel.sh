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
#SBATCH --time=48:00:00
#SBATCH --job-name=xkernel
#SBATCH --output=log/xkernel.o%A
#SBATCH --error=log/xkernel.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu

# Production run of the exact kernel fxc_GG'(q, w) of a monolayer (WS2, WSe2, ...) from a fresh
# SAVE, with the parameters converged for WS2 (gw_converge.sh, bse_converge.sh):
#
#   STAGE=setup  : yambo setup, system (bands, k grid, VB, spinors), plan of the run; checks only
#   STAGE=gw     : G0W0 plasmon pole, RIM-W, slab cutoff, QP energies of the BSE bands at every k
#                  -> prod/gw/ndb.QP, or <GWDIR>/prod_gw/gw/ndb.QP with GWDIR (below)       (MPI)
#   STAGE=w      : static screening of the BSE -> prod/w/ndb.em1s                            (MPI)
#   STAGE=occ    : doped SAVE, a minute (not part of "all"): the occupations of the BSE. An
#                  independent-particle run with KfnQP_KeepOcc prints, in prod/r-occ_*, the kept
#                  (reference) occupations next to the Fermi-Dirac refill of the QP levels that
#                  Yambo does by default, state by state
#   STAGE=ref    : reference BSE at q = 0: Tamm-Dancoff, exchange on all G (BSENGexx = EXX_REF), as
#                  in the convergence; its A exciton is the number to quote                  (MPI)
#   STAGE=export : coupled BSE at every q with BSEChiOut "exc" and BSEGinplane, on undamped real
#                  frequencies below the lowest gap: writes the kernel prod/kx/ndb.Chi and checks
#                  every q (exported response = BSE response, in-plane G, conditioning)    (1 task)
#   STAGE=scan   : Casida with the kernel at each q of QS: static (fxc(q,0)) and self-consistent
#                  (lambda(w) = w); must give the BSE excitons of the export              (1 task)
#   STAGE=summary: prod/summary.txt, xq_dispersion.dat/.png and the kernel files:
#                    fxc_GGq_static.*  fxc(q, w=0)
#                    fxc_GGq_allw.*    fxc(q, w) on the whole grid
#                    fxc_GGq_scw.*     fxc(q, w*) at the self-consistent exciton energy w* of each q
#   Checks of the kernel (not part of "all"; after STAGE=export, q = 1 unless set):
#   STAGE=basis  : static (w = 0) binding against the size of the kernel basis: export + static Casida
#                  at q1 for NG_LIST (Ry; the in-plane stars of each are kept) -> prod/basis_scan.dat
#   STAGE=wscan  : the kernel frozen at each w of 0..WHI (step WSTEP) at q = QW: lowest bright eigenvalue
#                  lambda(w) of static Casida with fxc(w); crosses lambda = w at the BSE exciton
#                  -> prod/wscan_q<QW>.dat and .png
#   STAGE=static0: Casida with fxc(0) against the same BSE (broadened, q1): equal at w = 0 (the static
#                  response the w = 0 kernel is defined by), different at the exciton -> prod/static0.*
#   STAGE=spectra: absorption at q1 (Im alpha, broadening ETAS, default 0.03 eV): the export's BSE, chi0
#                  (QP transitions), chi (+ Hartree local fields) and Casida with the exact kernel frozen at
#                  w = 0 and at the A exciton, chi0 also on DFT energies, and with fxc(w) at every w (kernel exported on the same
#                  broadened grid; lies on the BSE) -> prod/casida_spectra.dat/.png, and the two halves
#                  casida_spectra_chi.png (chi0, chi) and casida_spectra_tddft.png (BSE, TDDFT) (LABEL= sets the title)
#   STAGE=tddft  : Yambo's own TDDFT kernels at q1, after STAGE=spectra and on its grid, broadening, bands
#                  and QP energies: ALDA in transition space (BSKmod "ALDA", coupled: exchange + ALDA) and
#                  LRC in the G-space Dyson equation (Chimod "LRC", fxc_00 = -alpha/|q|^2) with the alpha of
#                  the exact kernel's head at w = 0 and at E_A, and with LRC_ALPHAS (default "1 1.5 2 2.5 3")
#                  -> prod/o-tal.* (ALDA), prod/o-tlr<alpha>.* (LRC), prod/tddft_compare.dat (A peak of each,
#                  next to the BSE). ALDA: the matrix elements int rho_t*(r) fxc(r) rho_t'(r) dr are done on the
#                  real-space FFT grid (FxcMode "R-def", ALDA_MODE= to change): no G cutoff to converge. LRC: the
#                  local fields (Hartree) on NGsBlkXd = LRC_NG (default NG_X, the BSE exchange size); an RPA run in
#                  G space (prod/o-trpa.*, LRC with alpha = 0) checks that this baseline matches the transition-
#                  space RPA of STAGE=spectra (chi). G-space ALDA is not run: in a slab it is a vacuum artifact
#                  (doc/greens_function_fxc.md). Not part of "all".
#   STAGE=all    : all of them in a row (default). Every stage skips what is already done, so a job
#                  that stops (time limit, error) is resubmitted with the same command.
#
# Run from the directory with SAVE (QE nscf on the production k grid + p2y). Everything goes to
# prod/. Typical use, one directory per material and grid:
#   cd WSe2/k18 && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/exact_kernel.sh
#
# GWDIR=<folder with a coarser SAVE of the same material and spinors> runs the GW there (at all of
# its k) and interpolates the QP corrections onto this SAVE's grid (Yambo's KfnQPdb interpolation,
# QPINTERP=ubi: smooth Fourier interpolation; uki: nearest k). The GW converges on a coarser grid than
# the BSE (WS2 with RIM-W: GW 12x12, BSE 24x24), and this SAVE then needs only the BSE bands (WB).
# The corrections at k-points of both grids (Gamma, K for N/3 grids) are the GW values themselves.
#   e.g.  cd WS2/k24soc && GWDIR=../soc sbatch exact_kernel.sh
#
# Spinor (SOC) SAVE: detected from r_setup ("Spinor components: 2"). Each band then holds one
# electron, so the band counts double (GW_BANDS, WB) and the BSE window is 2:4 instead of 1:2.
#
# The kernel stages (export, scan) run as one task with all the job's CPUs as OpenMP threads (the
# export supports one MPI rank only); the others use srun with the job's MPI tasks.
#
# Choices that differ from the convergence runs, and why (see doc/greens_function_fxc.md):
#  - The export BSE has coupling (the exact kernel needs the full response) and BSEGinplane:
#    exchange and kernel on the in-plane G (G_z = 0) of NG_X (default 2 Ry: G = 0 and the first
#    in-plane star). The pure-G_z plane waves of the vacuum make the kernel ill-conditioned. Its
#    BSE is therefore a slightly different model from the reference BSE; summary.txt prints both
#    binding energies, and the kernel is exact for the export BSE.
#  - Frequencies are undamped, WLO..WHI with WHI just below the indirect QP gap (the lowest gap of
#    any q) and WLO = WMARGIN below the lowest exciton of the reference BSE, step DW. fxc(w) has poles
#    between the excitons; an exciton within a step or two of one can be missed by the scan (summary
#    says so): re-export with a smaller DW (test: 51 meV off at DW = 0.01, 0.2 meV at DW = 0.002).
#
# What the kernel cannot do: P is the density response, so an exciton with no density vertex (the
# spin-forbidden dark excitons of a spinor SAVE, relative strength ~1e-8) is not a pole of P, and
# no density kernel puts it back: Casida leaves those transitions at their bare energies. The
# summary lists them. With SOC the lowest exciton of WSe2/WS2 is such a dark state.
#
# Doped SAVE (extra electrons in the conduction band, nscf with tot_charge): the electrons add
# transitions out of the partly filled band, CB -> CB+1 at q1 (far below A, nearly dark) and CB -> CB
# at finite q (at any energy). The lowest BSE state is then not the exciton, and neither Yambo's
# "[K+QP] Indirect Gap" nor the report's "lowest transition energy of the window" is the band gap.
# Detected after the reference BSE (lowest state more than 0.3 eV below A, or more than EBMAX below
# the QP direct gap; DOPED=1/0 forces it). At heavy doping the lowest bright state is itself such a
# transition: the script then stops and lists the peaks of the reference spectrum near the gap;
# XA=<eV> sets the A exciton by hand.
# the kernel at q1 only (at finite q the CB -> CB transitions reach the window around A), the grid
# from WMARGIN below A up to just below the QP direct gap VB -> CB of the GW (WTOP overrides it), and
# every Eb = that gap - E. The scan lists the transitions inside the grid (CB -> CB+1 ones are poles
# of chi0 there too). The doped kernel has no intraband (Drude) part at q1.
#
# Occupations of a doped BSE (doc/HANDOFF_doped_occupations.md): with QP energies Yambo refills the
# levels (Fermi-Dirac on the QP energies, QP_apply.F), so the BSE has other occupations than the
# screening and the GW. KEEPOCC=1 adds KfnQP_KeepOcc to every BSE input: QP energies with the
# reference occupations. Runs with and without it must not share a folder: PROD=<name> (default
# prod) is the folder of the run, e.g. KEEPOCC=1 PROD=prod_ko; the screening (and a GW done in
# prod) is linked from prod, since neither depends on this choice.

STAGE=${STAGE:-all}
# GW (converged for WS2: 40 Ry, 800 bands or 400 with the BG terminator, 12 Ry, RIM-W)
GW_EXX=${GW_EXX:-40}; GW_BLOCK=${GW_BLOCK:-12}; GTERM=${GTERM-BG}
RIMW_G=${RIMW_G:-15}
PPA=${PPA:-'PPAPntXp= 27.21138 eV'}
# BSE (converged for WS2 at 12x12: 100 bands, 3 Ry, 6 Ry, 1:2)
XBLK=${XBLK:-6}; WBLK=${WBLK:-3}; EXX_REF=${EXX_REF:-6}
# kernel export
NG_X=${NG_X:-"2 Ry"}                 # BSENGexx = BSENGfxc of the export (in-plane G of it are kept)
DW=${DW:-}; WMARGIN=${WMARGIN:-0.5}; DWIN=${DWIN:-0.04}  # eV: grid step (default 0.002, 0.005 for large systems), margin below the exciton, scan half-window
QS=${QS:-}                           # q of the scan (default: all if cheap, else 1; see below)
DOPED=${DOPED:-auto}; WTOP=${WTOP:-} # doped mode (auto: from the reference BSE) and the gap its grid stays below (eV)
XA=${XA:-}; EBMAX=${EBMAX:-1.0}      # doped: the A exciton (eV) if the lowest bright state is not it; largest plausible Eb (eV)
NG_LIST=${NG_LIST:-"2 4.5 6 8"}      # STAGE=basis: kernel bases (Ry); WS2: 2 Ry = 1 star (7 in-plane G), 4.5 = 2, 6 = 3
QW=${QW:-1}; WSTEP=${WSTEP:-0.02}    # STAGE=wscan: momentum and frequency step
ETA=${ETA:-0.05}; DE=${DE:-0.005}    # broadening and step of the reference spectrum
CUT=${CUT:-'CUTGeo= "slab z"'}
RIM=${RIM:-$'RandQpts= 1000000\nRandGvec= 100 RL'}
FFTG=${FFTG:-""}
EXTRA_GW=${EXTRA_GW:-""}; EXTRA_BSE=${EXTRA_BSE:-""}
YSRC=${YSRC:-$HOME/yambo-cpu}        # the fork's source (tools in sbin/chi_tools)
FORKCHECK=${FORKCHECK:-1}
YFLAGS=${YFLAGS-auto}
RUNNER=${RUNNER:-""}
CHECK=${CHECK:-1}
KEEPOCC=${KEEPOCC:-0}; PROD=${PROD:-prod}   # see "Occupations of a doped BSE" in the header
TEL=${TEL:-0.025852}                 # eV, electronic temperature of every run (300 K); the 5.2.3 p2y stores
                                     # ~1 meV in the SAVE, which would set the occupations of a doped system
GWDIR=${GWDIR:-}                     # coarse SAVE folder for the GW (default: the GW runs here)
QPINTERP=${QPINTERP:-ubi}            # interpolation of the QP corrections from GWDIR: ubi (smooth) or uki (nearest k)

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
[ "$YFLAGS" = auto ] && YFLAGS=$NOMPI
NP=${NP:-${SLURM_NTASKS:-1}}
NT1=${NT1:-$((NP * OMP_NUM_THREADS))}        # threads of the one-task stages
if [ "$NP" -gt 1 ]; then
  if [ "$NP" = "${SLURM_NTASKS:-}" ]; then
    [ -n "$RUNNER" ] || RUNNER="srun --cpus-per-task=$OMP_NUM_THREADS"
  else
    [ -n "$RUNNER" ] || RUNNER="srun -n $NP --cpus-per-task=$OMP_NUM_THREADS"
  fi
  YFLAGS=""
fi
TOP="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$TOP"; mkdir -p log $PROD
P=$TOP/$PROD
[ -e "$P/SAVE" ] || ln -s ../SAVE "$P/SAVE"
FFTGL=""; [ -n "$FFTG" ] && FFTGL="FFTGvecs= $FFTG"
T=$YSRC/sbin/chi_tools

# --- the fork: kernel export and tools ---
if [ "$FORKCHECK" = 1 ]; then
  for f in sbin/chi_tools/xq_summary.py sbin/chi_tools/sc_scan.py sbin/chi_tools/ktt_casida.py sbin/chi_tools/fxc_export.py \
           src/bse/K_Chi_export.F src/bse/K_Chi_Kdump.F; do
    [ -e "$YSRC/$f" ] || { echo "!!! $YSRC/$f missing: set YSRC to the fork's source (git pull there)"; exit 1; }
  done
  grep -q "explicit anti-resonant" $YSRC/src/bse/K_driver_init.F &&
  grep -q "BSEGinplane" $YSRC/src/bse/K_driver_init.F &&
  grep -q "lowest bright excitation" $YSRC/src/bse/K_diago_driver.F || {
    echo "!!! $YSRC lacks the finite-q export, BSEGinplane or the binding report: git pull + make yambo"; exit 1; }
  [ "$(which yambo)" -nt $YSRC/src/bse/K_Chi_export.F ] || {
    echo "!!! $(which yambo) is older than $YSRC/src/bse/K_Chi_export.F: make yambo (FORKCHECK=0 skips this test)"; exit 1; }
  if [ "$KEEPOCC" = 1 ] || [ "$STAGE" = occ ]; then
    grep -qs "KfnQP_KeepOcc" $YSRC/src/qp_control/QP_apply.F && [ -e $YSRC/src/qp_control/QP_apply_keep_occupations.F ] || {
      echo "!!! $YSRC lacks KfnQP_KeepOcc: git pull + make yambo"; exit 1; }
    [ "$(which yambo)" -nt $YSRC/src/qp_control/QP_apply_keep_occupations.F ] || {
      echo "!!! $(which yambo) is older than KfnQP_KeepOcc in $YSRC: make yambo (FORKCHECK=0 skips this test)"; exit 1; }
  fi
fi
# a folder holds runs of one kind of occupations: the reference BSE of $P says which
KOL=""; [ "$KEEPOCC" = 1 ] && KOL="KfnQP_KeepOcc"
SUMF=summary.txt; [ "$PROD" = prod ] || SUMF=summary_$PROD.txt
if ls $P/r-bse_ref_* >/dev/null 2>&1; then
  HASKO=0; grep -qs "KfnQP_KeepOcc: occupations of the reference levels kept" $P/r-bse_ref_* && HASKO=1
  [ "$HASKO" = "$KEEPOCC" ] || {
    echo "!!! $P holds a reference BSE with $([ $HASKO = 1 ] && echo "the reference occupations (KEEPOCC=1)" || echo "refilled occupations (KEEPOCC=0)"), this run has KEEPOCC=$KEEPOCC"
    echo "    use another folder: PROD=<name> (nothing was run)"; exit 1; }
fi
if [ "$PROD" != prod ]; then   # the screening and the GW do not depend on the occupations of the BSE
  [ -e $P/w ] || { ls $TOP/prod/w/ndb.em1s >/dev/null 2>&1 && ln -s ../prod/w $P/w; }
  if [ -z "$GWDIR" ] && [ ! -e $P/gw ] && [ -s $TOP/prod/gw/ndb.QP ] && [ -s $TOP/prod/o-gw.qp ]; then
    ln -s ../prod/gw $P/gw; ln -s ../prod/o-gw.qp $P/o-gw.qp
  fi
fi

# --- system ---
setup_info () {   # [dir] (default TOP)
  local d=${1:-$TOP}
  [ -f "$d/SAVE/ns.db1" ] || { echo "!!! $d/SAVE/ns.db1 not found: run p2y in the nscf .save folder and put its SAVE there"; exit 1; }
  [ -f "$d/r_setup" ] || (cd "$d" && $RUNNER yambo $YFLAGS > log_setup.out 2>&1)
  local r=$d/r_setup
  NB_SAVE=$(awk -F: '/^ *Bands  /{print $2+0; exit}' $r 2>/dev/null)
  NK=$(awk -F: '/IBZ K-points/{print $2+0; exit}' $r 2>/dev/null)
  NKBZ=$(awk -F: '/BZ +K-points/ && !/IBZ/{print $2+0; exit}' $r 2>/dev/null)
  NQ=$(awk -F: '/IBZ Q-points/{print $2+0; exit}' $r 2>/dev/null)
  VB=$(awk -F: '/Filled Bands/{print $2+0; exit}' $r 2>/dev/null)
  NSP=$(awk -F: '/Spinor components/{print $2+0; exit}' $r 2>/dev/null)
  NGRID=$(awk -F: '/Grid dimensions/{print $2+0; exit}' $r 2>/dev/null)
  [ -n "$NB_SAVE" ] && [ -n "$NK" ] && [ -n "$NKBZ" ] && [ -n "$NQ" ] && [ -n "$VB" ] && [ -n "$NSP" ] || {
    echo "!!! cannot read bands/k-points/q-points/spinors from $r (yambo setup failed?)"
    tail -5 $d/log_setup.out 2>/dev/null; [ -f $r ] && tail -5 $r; rm -f $r; exit 1; }
  CB=$((VB + 1))
  KSIND=$(awk -F: '/\[X\] Indirect Gap  /{print $2+0; exit}' $r 2>/dev/null)
}
if [ -n "$GWDIR" ]; then             # the GW grid: its k, q and bands
  GWDIR=$(cd "$GWDIR" 2>/dev/null && pwd) || { echo "!!! GWDIR not found"; exit 1; }
  setup_info "$GWDIR"
  GNB=$NB_SAVE; GNK=$NK; GNKBZ=$NKBZ; GNQ=$NQ; GVB=$VB; GNSP=$NSP; GGRID=$NGRID
  GP=$GWDIR/prod_gw; mkdir -p $GP; [ -e $GP/SAVE ] || ln -s ../SAVE $GP/SAVE
fi
setup_info
[ -n "$GWDIR" ] || { GNB=$NB_SAVE; GNK=$NK; GNKBZ=$NKBZ; GNQ=$NQ; GVB=$VB; GNSP=$NSP; GGRID=$NGRID; GP=$P; }
[ "$GVB" = "$VB" ] && [ "$GNSP" = "$NSP" ] || { echo "!!! GWDIR has VB $GVB and $GNSP spinor components, this SAVE $VB and $NSP: not the same system"; exit 1; }
QPDB="gw/ndb.QP"
if [ -n "$GWDIR" ]; then QPDB="gwqp/ndb.QP $QPINTERP"; [ -e $P/gwqp ] || ln -s $GP/gw $P/gwqp; fi
SF=$NSP                                   # 2: spinors, one electron per band
GBASE=800; [ -n "$GTERM" ] && GBASE=400            # converged for WS2: 800 bands, or 400 with the BG terminator
GW_BANDS=${GW_BANDS:-$((GBASE * SF))}
WB=${WB:-$((100 * SF))}
BANDS=${BANDS:-$([ "$SF" = 2 ] && echo 2:4 || echo 1:2)}
NV=${BANDS%%:*}; NC=${BANDS##*:}
BLO=$((VB - NV + 1)); BHI=$((VB + NC))
NTR=$((NKBZ * NV * NC))
[ -n "$DW" ] || { [ $NTR -le 1000 ] && DW=0.002 || DW=0.005; }
if [ -z "$QS" ]; then   # each scanned frequency diagonalizes a 2N x 2N Casida matrix read from text (~1 GB at 2N = 5000)
  if [ $NTR -le 1000 ]; then QS=$(seq -s ' ' 1 $NQ); else QS=1; QS_NOTE=1; fi
fi

plan () {
  echo "=== $(basename "$TOP"): SAVE $NB_SAVE bands, ${NGRID:-?}x${NGRID:-?} grid, $NK IBZ k, $NQ q, VB $VB, $([ $SF = 2 ] && echo spinors \(SOC\) || echo no SOC); $NP MPI tasks x $OMP_NUM_THREADS threads, one-task stages $NT1 threads ==="
  echo "    GW   : PPA, EXX $GW_EXX Ry, $GW_BANDS bands${GTERM:+ + $GTERM terminator}, block $GW_BLOCK Ry, RIM-W, QP bands $BLO-$BHI at all $GNK k${GWDIR:+ of the ${GGRID}x$GGRID grid in $GWDIR, interpolated ($QPINTERP) onto this grid}"
  echo "    W    : static screening, $WB bands, block $XBLK Ry"
  echo "    ref  : BSE bands $BLO-$BHI ($BANDS), TDA, exchange $EXX_REF Ry (all G), W block $WBLK Ry, RIM-W"
  echo "    kernel: coupled BSE + export at q = 1..$NQ (q1 only if doped: decided after the reference BSE), exchange/kernel $NG_X (in-plane G), $NTR resonant transitions per q (Casida matrix $((2 * NTR)))"
  echo "    scan : Casida at q = $QS"
  [ -n "${QS_NOTE:-}" ] && echo "           (large matrices: scan the other q in parallel jobs, e.g. STAGE=scan QS=\"2 3 4 5\" sbatch ...)"
  return 0
}
plan
msg=""
[ "$GW_BANDS" -le "$GNB" ] || msg="$msg\n!!! GW_BANDS=$GW_BANDS > the $GNB bands of the GW SAVE: redo the nscf with nbnd >= $GW_BANDS (or GWDIR=<a coarser SAVE with them>)"
[ "$WB" -le "$NB_SAVE" ] || msg="$msg\n!!! WB=$WB > the $NB_SAVE bands of the SAVE"
[ "$BHI" -le "$WB" ] || msg="$msg\n!!! BSE bands up to $BHI need WB >= $BHI"
[ "$NV" -le "$VB" ] || msg="$msg\n!!! $NV valence bands requested, there are $VB"
awk -v a=$WBLK -v b=$XBLK 'BEGIN{exit !(a > b)}' && msg="$msg\n!!! WBLK $WBLK Ry > XBLK $XBLK Ry"
[ -z "$msg" ] || { printf "$msg\n"; echo "!!! nothing was run"; exit 1; }

# --- MPI layouts (Yambo aborts when a role has more tasks than elements; see gw_converge.sh) ---
split () {   # ntasks cap1 cap2 ... -> tasks per role, greedy largest divisor; nothing if impossible
  local r=$1 out="" c d; shift
  for c in "$@"; do
    for ((d = c < r ? c : r; d > 1; d--)); do [ $((r % d)) -eq 0 ] && break; done
    [ "$d" -lt 1 ] && d=1
    out="$out $d"; r=$((r / d))
  done
  [ "$r" -eq 1 ] && echo $out
}
fit () {     # ntasks cap1 cap2 cap3 -> a b c, a*b*c = ntasks, each <= its cap
  local n=$1 c1=$2 c2=$3 c3=$4 a b c
  for ((a = c1 < n ? c1 : n; a >= 1; a--)); do (( n % a )) && continue
    for ((b = c2 < n / a ? c2 : n / a; b >= 1; b--)); do (( (n / a) % b )) && continue
      c=$((n / a / b)); (( c <= c3 )) && { echo $a $b $c; return 0; }
    done
  done
  return 1
}
NQP=$((GNK * (BHI - BLO + 1)))   # QP states of the GW
par_gw () {   # nbands -> DIP, X, SE lines of the GW
  [ "$NP" -gt 1 ] || return 0
  local nc=$(( $1 - VB )) d x s
  d=($(split $NP $nc $GNK)); [ ${#d[@]} -eq 2 ] || { echo "!!! $NP tasks do not fit the GW dipoles: c <= $nc, k <= $GNK" >&2; return 1; }
  x=($(split $NP $nc $GNKBZ $GNQ)); [ ${#x[@]} -eq 3 ] || { echo "!!! $NP tasks do not fit the GW screening: c <= $nc, k <= $GNKBZ, q <= $GNQ" >&2; return 1; }
  s=($(split $NP $BHI $GNQ $NQP)); [ ${#s[@]} -eq 3 ] || { echo "!!! $NP tasks do not fit the self-energy: b <= $BHI, q <= $GNQ, qp <= $NQP" >&2; return 1; }
  printf 'DIP_CPU= "%d %d 1"\nDIP_ROLEs= "k c v"\n' ${d[1]} ${d[0]}
  printf 'X_and_IO_CPU= "%d 1 %d %d 1"\nX_and_IO_ROLEs= "q g k c v"\n' ${x[2]} ${x[1]} ${x[0]}
  printf 'SE_CPU= "%d %d %d"\nSE_ROLEs= "q qp b"\n' ${s[1]} ${s[2]} ${s[0]}
}
par_w () {    # DIP and X lines of the static screening (DipBands 1..WB in every BSE run)
  [ "$NP" -gt 1 ] || return 0
  local nc=$((WB - VB)) d x
  d=($(fit $NP $nc $NK $VB)) || { echo "!!! $NP tasks do not fit the dipoles: c <= $nc, k <= $NK, v <= $VB" >&2; return 1; }
  x=($(fit $NP $nc $NKBZ $NQ)) || { echo "!!! $NP tasks do not fit the screening: c <= $nc, k <= $NKBZ, q <= $NQ" >&2; return 1; }
  printf 'DIP_CPU= "%d %d %d"\nDIP_ROLEs= "k c v"\n' ${d[1]} ${d[0]} ${d[2]}
  printf 'X_and_IO_CPU= "%d 1 %d %d 1"\nX_and_IO_ROLEs= "q g k c v"\n' ${x[2]} ${x[1]} ${x[0]}
}
par_bs () {   # BS lines of the reference BSE
  [ "$NP" -gt 1 ] || return 0
  local t b; t=$(( NC * VB - (VB - NV + 1) + 1 ))
  b=($(fit $NP $NK $((NV * NC)) $t)) || b=($(fit $NP $NK $NP $t))
  printf 'BS_CPU= "%d %d %d"\nBS_ROLEs= "k eh t"\n' ${b[0]} ${b[1]} ${b[2]}
}
for l in "$(par_gw $GW_BANDS 2>&1 >/dev/null)" "$(par_w 2>&1 >/dev/null)"; do
  [ -z "$l" ] || { echo "$l"; echo "!!! nothing was run (change the number of tasks)"; exit 1; }
done

# --- runs (in prod/) ---
launch () {   # job jobdirs done-test [one] : yambo on prod/<job>.in; "one" = one task, NT1 threads
  local job=$1 js=$2 done=$3 run="$RUNNER" yf="$YFLAGS" nt=$OMP_NUM_THREADS e try P=${RUNDIR:-$P}
  [ "$4" = one ] && { run=""; yf=$NOMPI; nt=$NT1; }
  for try in 1 2 3; do
    ( cd $P && OMP_NUM_THREADS=$nt $run yambo $yf -F $job.in -J "$js" > $job.out 2>&1 )
    ( cd $P && eval "$done" ) && return 0
    # Yambo race (fixed in the fork): the master writes ndb.cutoff while a slower task reads it
    grep -qs "Reading File .*ndb.cutoff" $P/LOG/l-${job}_* $P/l-${job}_* || break
    [ $try -lt 3 ] || break
    echo "  $job: ndb.cutoff read while being written (MPI race): retrying"
    rm -rf $P/$job/ndb.cutoff* $P/[rl]-${job}_* $P/LOG/l-${job}_*
  done
  echo "!!! $job failed: see prod/$job.out and prod/LOG/l-${job}_* (or prod/l-${job}_*)"
  e=$(grep -h "ERROR" $P/LOG/l-${job}_* $P/l-${job}_* 2>/dev/null | sed 's/.*\[ERROR\]/  [ERROR]/' | sort -u | head -5)
  if [ -n "$e" ]; then echo "$e"; else tail -5 $P/$job.out; fi
  return 1
}
fresh () { local P=${RUNDIR:-$P}; rm -rf $P/$1 $P/o-$1.* $P/[rl]-$1_* $P/LOG/l-$1_*; }
say () { echo "  $* ($(date +%H:%M))"; }

gw_in () {   # file nbands exx [rim lines]
  local par rw; par=$(par_gw $2) || return 1
  rw=$'rim_w\nRandGvecW= '$RIMW_G' RL'; [ -n "$GTERM" ] && rw="$rw"$'\nGTermKind= "'$GTERM'"'
  cat > $1 <<EOF
$par
$rw
HF_and_locXC
gw0
ppa
el_el_corr
dyson
rim_cut
em1d
ElecTemp= $TEL eV
X_Threads= $OMP_NUM_THREADS
DIP_Threads= $OMP_NUM_THREADS
SE_Threads= $OMP_NUM_THREADS
$CUT
${4:-$RIM}
$FFTGL
EXXRLvcs= $3 Ry
VXCRLvcs= $3 Ry
Chimod= "HARTREE"
% BndsRnXp
 1 | $2 |
%
NGsBlkXp= $GW_BLOCK Ry
% LongDrXp
 1.0 | 1.0 | 0.0 |
%
$PPA
% GbndRnge
 1 | $2 |
%
DysSolver= "n"
%QPkrange
 1|$GNK|$BLO|$BHI|
%
$EXTRA_GW
EOF
}

w_in () {
  local par; par=$(par_w) || return 1
  cat > $1 <<EOF
em1s
rim_cut
ElecTemp= $TEL eV
X_Threads= $OMP_NUM_THREADS
DIP_Threads= $OMP_NUM_THREADS
$par
$CUT
$RIM
$FFTGL
Chimod= "hartree"
% DipBands
 1 | $WB |
%
% BndsRnXs
 1 | $WB |
%
NGsBlkXs= $XBLK Ry
% LongDrXs
 1.0 | 0.0 | 0.0 |
%
EOF
}

bse_in () {   # file kind(ref|kx|cas|bcp|cas0|alda) q1 q2 [extra lines...]; XLO XHI XNS XDM override the grid
  local f=$1 kind=$2 q1=$3 q2=$4 lines par="" lo hi ns dm; shift 4
  case $kind in
    ref) par=$(par_w | grep DIP; par_bs)
         lines=$'rim_w\nRandGvecW= '$RIMW_G$' RL\nBSKmod= "SEX"\nBSEmod= "resonant"\nBSENGexx= '$EXX_REF$' Ry\nBSENGBlk= '$WBLK' Ry'
         lo=$(python3 -c "print(f'{max(0.05, $GDIR - 1.5):.3f}')"); hi=$(python3 -c "print(f'{$GDIR + 0.5:.3f}')")
         ns=$(python3 -c "print(int(round(($hi - $lo) / $DE)) + 1)"); dm=$ETA ;;
    kx)  lines=$'rim_w\nRandGvecW= '$RIMW_G$' RL\nBSKmod= "SEX"\nBSEmod= "coupling"\nBSENGexx= '$NG_X$'\nBSENGfxc= '$NG_X$'\nBSENGBlk= '$WBLK$' Ry\nBSEChiOut= "exc"\nBSEGinplane'
         lo=$WLO; hi=$WHI; ns=$NW; dm=0.0 ;;
    cas) lines=$'BSKmod= "CHI"\nBSEmod= "coupling"\nBSENGexx= '$NG_X$'\nBSENGfxc= '$NG_X$'\nBSEChiDyn\nBSEGinplane'
         lo=$WLO; hi=$WHI; ns=$NW; dm=0.0 ;;
    bcp) lines=$'rim_w\nRandGvecW= '$RIMW_G$' RL\nBSKmod= "SEX"\nBSEmod= "coupling"\nBSENGexx= '$NG_X$'\nBSENGBlk= '$WBLK$' Ry\nBSEGinplane'
         lo=0; hi=$WHI; ns=$NW; dm=$ETA ;;           # the export's BSE, broadened, no export
    cas0) lines=$'BSKmod= "CHI"\nBSEmod= "coupling"\nBSENGexx= '$NG_X$'\nBSENGfxc= '$NG_X$'\nBSEGinplane'
         lo=0; hi=$WHI; ns=$NW; dm=$ETA ;;           # Casida with the static fxc(0) of the kernel
    alda) lines=$'BSKmod= "ALDA"\nBSEmod= "coupling"\nBSENGexx= '$NG_X$'\nBSENGfxc= '$NG_X$'\nBSEGinplane\nFxcMode= "'${ALDA_MODE:-R-def}$'"'
         lo=0; hi=$WHI; ns=$NW; dm=$ETA ;;           # TDDFT-ALDA in transition space (exchange + ALDA)
  esac
  lo=${XLO:-$lo}; hi=${XHI:-$hi}; ns=${XNS:-$ns}; dm=${XDM:-$dm}
  cat > $f <<EOF
optics
bse
bss
rim_cut
ElecTemp= $TEL eV
$lines
BSSmod= "d"
K_Threads= $([ $kind = ref ] && echo $OMP_NUM_THREADS || echo $NT1)
DIP_Threads= $([ $kind = ref ] && echo $OMP_NUM_THREADS || echo $NT1)
$par
$CUT
$RIM
$FFTGL
% BSEQptR
 $q1 | $q2 |
%
% DipBands
 1 | $WB |
%
% BSEBands
 $BLO | $BHI |
%
% BEnRange
 $lo | $hi | eV
%
% BDmRange
 $dm | $dm | eV
%
BEnSteps= $ns
% BLongDir
 1.0 | 0.0 | 0.0 |
%
BSEprop= "abs"
KfnQPdb= "E < $QPDB"
$KOL
$EXTRA_BSE
EOF
  for l in "$@"; do printf '%s\n' "$l" >> $f; done
}
chi_in () {   # file Chimod lo hi ns eta [extra lines...]: G-space Dyson equation at q1, one task
  local f=$1 k=$2 lo=$3 hi=$4 ns=$5 dm=$6; shift 6
  cat > $f <<EOF
optics
chi
tddft
dipoles
rim_cut
ElecTemp= $TEL eV
Chimod= "$k"
X_Threads= $NT1
DIP_Threads= $NT1
NGsBlkXd= ${LRC_NG:-$NG_X}
$CUT
$RIM
$FFTGL
% QpntsRXd
 1 | 1 |
%
% BndsRnXd
 $BLO | $BHI |
%
% EnRngeXd
 $lo | $hi | eV
%
% DmRngeXd
 $dm | $dm | eV
%
ETStpsXd= $ns
% LongDrXd
 1.0 | 0.0 | 0.0 |
%
XfnQPdb= "E < $QPDB"
EOF
  for l in "$@"; do printf '%s\n' "$l" >> $f; done
}

# report lines of a BSE run: rep <job> <iq> <pattern> -> last field (per momentum block)
rep () { awk -v q=$2 -v p="$3" '/BSE momentum index/{i=$NF} (i==q || i=="") && index($0,p){print $NF}' $P/r-$1_* 2>/dev/null | tail -1; }
rep_low () { awk -v q=$2 '/BSE momentum index/{i=$NF} (i==q || i=="") && /lowest excitation energies/{print $6}' $P/r-$1_* 2>/dev/null | tail -1; }
qp_gaps () {  # -> direct and indirect QP gap (eV) between VB and CB on the GW grid, and the smallest
  python3 - $GP/o-gw.qp $VB $CB <<'PY'   # opening of a gap, min dE(CB) - max dE(VB) (bounds the gaps of an interpolated grid)
import sys
f, vb, cb = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
E = {}
for l in open(f):
    if l.lstrip().startswith('#') or not l.strip():
        continue
    x = l.split()
    E[(int(float(x[0])), int(float(x[1])))] = float(x[2]) + float(x[3])
ks = sorted({k for k, b in E})
v = {k: E[(k, vb)] for k in ks if (k, vb) in E}; c = {k: E[(k, cb)] for k in ks if (k, cb) in E}
d = {}
for l in open(f):
    x = l.split()
    if x and not l.lstrip().startswith('#'): d[(int(float(x[0])), int(float(x[1])))] = float(x[3])
dmin = min(d[(k, cb)] for k in ks if (k, cb) in d) - max(d[(k, vb)] for k in ks if (k, vb) in d)
print(f'{min(c[k] - v[k] for k in v if k in c):.4f} {min(c.values()) - max(v.values()):.4f} {dmin:.4f}')
PY
}
grid () {     # WLO WHI NW of the export: below the indirect QP gap, down to WMARGIN under the exciton
  python3 -c "
import math
lo, hi = $1 - $WMARGIN, $2 - 2 * $DW
lo = math.floor(lo / $DW) * $DW
print(f'{lo:.3f} {hi:.3f} {int(round((hi - lo) / $DW)) + 1}')"
}

# --------------------------------------------------------------------------------------------
case $STAGE in setup) echo "=== setup done: nothing else run"; exit 0 ;; esac

# ---------- GW ----------
case $STAGE in gw|all)
  RUNDIR=$GP
  if [ -s $GP/gw/ndb.QP ] && [ -s $GP/o-gw.qp ]; then echo "=== GW done${GWDIR:+ (in $GP)}"
  else
    echo "=== GW${GWDIR:+ in $GP} ($(date +%H:%M)) ==="
    if [ "$CHECK" = 1 ]; then   # cheap GW with the same MPI layout, block and RIM-W: catches an abort in
      ref=$(par_gw $GW_BANDS); nbs=$GW_BANDS     # the self-energy step before hours of screening
      for ((t = BHI + 1; t < GW_BANDS; t++)); do [ "$(par_gw $t 2>/dev/null)" = "$ref" ] && { nbs=$t; break; }; done
      fresh gw_check
      gw_in $GP/gw_check.in $nbs 5 $'RandQpts= 1000\nRandGvec= 1 RL' || exit 1
      say "check: cheap GW, $nbs bands, same MPI layout, block and RIM-W"
      launch gw_check gw_check "ls o-gw_check.qp >/dev/null 2>&1" || {
        grep -qs "for RIM-W is higher" $GP/LOG/l-gw_check_* $GP/l-gw_check_* &&
          echo "!!! RIM-W needs more G-vectors than the $GW_BLOCK Ry block has: raise GW_BLOCK or lower RIMW_G"
        echo "!!! the check failed: nothing else was run"; exit 1; }
      fresh gw_check; rm -f $GP/gw_check.*
      say "check OK"
    fi
    fresh gw; gw_in $GP/gw.in $GW_BANDS $GW_EXX || exit 1
    say "gw: $GW_BANDS bands, QP bands $BLO-$BHI at $GNK k"
    launch gw gw "ls o-gw.qp >/dev/null 2>&1 && ls gw/ndb.QP >/dev/null 2>&1" || exit 1
  fi
  unset RUNDIR
  read GDIR GIND DMIN <<< $(qp_gaps)
  echo "  QP gap${GWDIR:+ on the GW grid}: direct $GDIR eV, indirect $GIND eV" ;; esac
[ -s $GP/o-gw.qp ] || { echo "!!! $GP/o-gw.qp missing: run STAGE=gw first"; exit 1; }
read GDIR GIND DMIN <<< $(qp_gaps)
# lowest gap of any q on this grid = the QP indirect gap of this grid: Yambo prints it once it has
# applied (and with GWDIR interpolated) the corrections, "[K+QP] Indirect Gap" in the BSE report;
# before the reference BSE, a lower bound (KS indirect gap + smallest gap opening of the GW)
KQP=$(awk -F: '/\[K\+QP\] Indirect Gap  /{print $2+0; exit}' $P/r-bse_ref_* 2>/dev/null)
if [ -n "$KQP" ]; then GIND=$KQP
elif [ -n "$GWDIR" ]; then GIND=$(python3 -c "print(f'{min($GIND, $KSIND + $DMIN):.4f}')"); fi

# ---------- occupations of the BSE (doped SAVE; see the header) ----------
case $STAGE in occ)
  echo "=== occupations of the BSE: reference (kept) against the refill of the QP levels ($(date +%H:%M)) ==="
  fresh occ
  cat > $P/occ.in <<EOF
optics
bse
ElecTemp= $TEL eV
BSKmod= "IP"
% BSEBands
 $BLO | $BHI |
%
% DipBands
 $BLO | $BHI |
%
% BEnRange
 0.0 | 1.0 | eV
%
BEnSteps= 2
KfnQPdb= "E < $QPDB"
KfnQP_KeepOcc
EOF
  launch occ occ "grep -qs 'KfnQP_KeepOcc: occupations of the reference levels kept' r-occ_*" one || {
    echo "!!! no KfnQP_KeepOcc lines in the report: is this yambo built from the current fork?"; exit 1; }
  grep -h "\[K+QP\]" $P/r-occ_* | grep -v "===\|Temperature\|El. density" | sed 's/^ */  /'
  echo "  (full: y = no room for an electron, the BSE drops the transitions into that state; report: $PROD/r-occ_*)"
  exit 0 ;; esac

# ---------- static screening ----------
case $STAGE in w|ref|export|all)
  if ls $P/w/ndb.em1s >/dev/null 2>&1; then echo "=== screening done"
  else
    echo "=== static screening ($(date +%H:%M)) ==="
    fresh w; w_in $P/w.in || exit 1
    say "w: $WB bands, block $XBLK Ry"
    launch w w "ls w/ndb.em1s >/dev/null 2>&1" || exit 1
  fi ;; esac

# ---------- reference BSE ----------
case $STAGE in ref|export|all)
  if [ -n "$(rep bse_ref 1 'binding energy, gap - lowest bright')" ]; then echo "=== reference BSE done"
  else
    echo "=== reference BSE ($(date +%H:%M)) ==="
    fresh bse_ref; bse_in $P/bse_ref.in ref 1 1 || exit 1
    say "bse_ref: TDA, bands $BLO-$BHI, exchange $EXX_REF Ry, W block $WBLK Ry, RIM-W"
    launch bse_ref "bse_ref,w" "ls r-bse_ref_* >/dev/null 2>&1 && grep -q 'binding energy, gap' r-bse_ref_*" || exit 1
    if [ "$KEEPOCC" = 1 ] && ! grep -qs "KfnQP_KeepOcc: occupations of the reference levels kept" $P/r-bse_ref_*; then
      echo "!!! KEEPOCC=1 but the reference BSE refilled the occupations: this yambo does not know KfnQP_KeepOcc (make yambo)"; exit 1
    fi
    grep -qs "break level degeneracy" $P/LOG/l-bse_ref_* $P/l-bse_ref_* &&
      echo "  note: BSE bands $BLO-$BHI split a degenerate pair at some k (Yambo warning): consider another BANDS window"
  fi
  echo "  reference BSE: lowest $(rep_low bse_ref 1) eV, A $(rep bse_ref 1 'lowest bright excitation (strength') eV, Eb $(rep bse_ref 1 'binding energy, gap - lowest bright') eV"
  KQP=$(awk -F: '/\[K\+QP\] Indirect Gap  /{print $2+0; exit}' $P/r-bse_ref_* 2>/dev/null)
  [ -n "$KQP" ] && GIND=$KQP && echo "  QP indirect gap of this grid: $GIND eV" ;; esac

# ---------- doped SAVE (see the header): q1 only, grid anchored on A, Eb against the interband gap ----------
# With partly filled bands the fork's BSE report adds the interband gap (lowest transition out of a
# full band that is in the BSE, i.e. not Pauli-blocked) and the lowest bright interband excitation
# (> 50% weight on full-band transitions): A and its gap. Without those lines (older yambo): the QP
# direct gap of the GW and the lowest bright state, which must then lie within EBMAX of the gap.
EA=$(rep bse_ref 1 'lowest bright excitation (strength'); EL=$(rep_low bse_ref 1)
PFB=$(grep -hs "partly filled bands, first and last" $P/r-bse_ref_* | tail -1)
GI=$(rep bse_ref 1 'interband gap, lowest transition from a full band')
EAI=$(rep bse_ref 1 'lowest bright interband excitation (strength')
if [ "$DOPED" = auto ]; then
  DOPED=0
  if [ -n "$PFB" ]; then DOPED=1
  elif [ -n "$EL" ] && [ -n "$EA" ] &&
    awk -v l=$EL -v a=$EA -v g=$GDIR -v m=$EBMAX 'BEGIN{exit !(a - l > 0.3 || g - l > m)}'; then DOPED=1; fi
fi
NQX=$NQ; GAPX=""; ABAD=""; INTER=""
if [ "$DOPED" = 1 ]; then
  NQX=1
  [ "$QS" = 1 ] || echo "  doped: the kernel is exported at q1 only, scan QS=1 (not \"$QS\")"; QS=1
  if [ -n "$GI" ]; then INTER=1; GSRC="interband gap of the reference BSE, lowest unblocked transition VB -> CB"
  else GSRC="QP direct gap VB $VB -> CB $CB, GW grid (no interband lines in the report: rebuild yambo)"; fi
  GAPX=${WTOP:-${GI:-$GDIR}}; [ -n "$WTOP" ] && GSRC="WTOP"; GIND=$GAPX
  ASRC="lowest bright state"; [ -n "$INTER" ] && { EA=$EAI; ASRC="lowest bright interband excitation"; }
  [ -n "$XA" ] && { EA=$XA; ASRC="XA"; }
  echo "=== doped (${PFB:+partly filled bands $(echo $PFB | awk '{print $(NF-1)"-"$NF}'); }lowest BSE state ${EL:-?} eV): kernel at q1 only"
  echo "    gap $GAPX eV ($GSRC); A ${EA:-none} eV ($ASRC)"
  [ -n "$INTER" ] && grep -hs "lowest interband excitations\|interband excitations, relative" $P/r-bse_ref_* | sed 's/^ *\[BSE\] /    reference BSE, /'
  if [ -z "$EA" ] || awk -v a=$EA -v g=$GAPX -v m=$EBMAX 'BEGIN{exit !(a <= 0 || g - a > m)}'; then
    ABAD=1
    if [ -z "$EA" ]; then echo "!!! no bright interband excitation in the reference BSE: no A exciton to follow (screened out at this doping?)"
    else echo "!!! A ($EA eV) is more than $EBMAX eV below the gap $GAPX eV: a transition out of the partly filled band, not the A exciton"; fi
    echo "    Peaks of the reference BSE spectrum (Im, broadening $ETA eV) near the gap:"
    python3 - $GAPX $EBMAX $(ls $P/o-bse_ref.alpha_q1_* $P/o-bse_ref.eps_q1_* 2>/dev/null | head -1) <<'PY'
import sys
import numpy as np
g, m = float(sys.argv[1]), float(sys.argv[2])
try:
    x = np.loadtxt(sys.argv[3], comments='#', ndmin=2)
except Exception as e:
    sys.exit(f'      (no spectrum: {e})')
w, s = x[:, 0], x[:, 1]
i = [j for j in range(1, len(w) - 1) if s[j] >= s[j - 1] and s[j] > s[j + 1] and g - m <= w[j] <= g + 0.3]
top = max((s[j] for j in i), default=1.0)
for j in i:
    print(f'      {w[j]:.4f} eV   height {s[j] / top:.3f}{"   (above the gap)" if w[j] >= g else ""}')
if not i:
    print('      none')
PY
    echo "    XA=<eV> anchors the grid on a peak below the gap; with none there, the exact kernel at A has nothing to reproduce."
  else
    echo "    reference BSE: Eb = $GAPX - $EA = $(python3 -c "print(f'{$GAPX - $EA:.4f}')") eV"
    echo "    (Yambo's \"[K+QP] Indirect Gap\" and the report's plain gap and Eb count the transitions out of the partly filled band: ignore them)"
  fi
  EL=$EA
fi

# the A exciton in the reports: the lowest bright state, or the lowest bright interband one (doped)
BRK='lowest bright excitation (strength'; [ -n "$INTER" ] && BRK='lowest bright interband excitation (strength'
FB=""; [ "$DOPED" = 1 ] && FB="--full-bands $VB"    # Casida tools: A among the interband states

# frequency grid of the kernel (fixed once the export has run and passed its checks: read back from
# its input; an export that failed its checks, e.g. on a grid from before the doped mode, is redone)
if [ -s $P/kx_bse.in ] && [ -s $P/kx/ndb.Chi ] && [ -f $P/kx/ok ]; then
  read WLO WHI <<< $(awk '/BEnRange/{getline; print $1, $3}' $P/kx_bse.in); NW=$(awk -F= '/BEnSteps/{print $2+0}' $P/kx_bse.in)
else
  case $STAGE in export|scan|summary|all|basis|wscan|static0)
    [ -n "$EL" ] || { echo "!!! no reference BSE: run STAGE=ref first"; exit 1; }
    [ -z "$ABAD" ] || { echo "!!! no A exciton to anchor the kernel grid: nothing else run"; exit 1; } ;; esac
  [ -n "$EL" ] && read WLO WHI NW <<< $(grid $EL $GIND)
fi
case $STAGE in export|scan|summary|all|basis|wscan|static0)   # e.g. an "exciton" above the gap: Yambo would crash
  [ "${NW:-0}" -ge 10 ] || { echo "!!! kernel grid $WLO..$WHI eV ($NW frequencies) from the exciton ${EL:-?} eV and the gap $GIND eV: not usable, nothing else run"; exit 1; } ;; esac

# ---------- kernel export ----------
case $STAGE in export|all)
  if [ -s $P/kx/ndb.Chi ] && [ -f $P/kx/ok ]; then echo "=== kernel export done ($NW frequencies $WLO..$WHI eV)"
  else
    echo "=== kernel export: q = 1..$NQX, $NW undamped frequencies $WLO..$WHI eV ($([ "$DOPED" = 1 ] && echo "doped, below the gap" || echo "indirect QP gap") $GIND eV), $NT1 threads ($(date +%H:%M)) ==="
    fresh kx_bse; rm -rf $P/kx
    bse_in $P/kx_bse.in kx 1 $NQX || exit 1
    kx_done () { ls kx_bse/ndb.Chi >/dev/null 2>&1 && [ "$(awk '/BSE momentum index/{n=$NF} END{print n}' r-kx_bse_* 2>/dev/null)" = $NQX ] &&
                 [ "$(grep -c 'lowest excitation energies' r-kx_bse_* 2>/dev/null | awk -F: '{s+=$NF} END{print s}')" -ge $NQX ]; }
    launch kx_bse "kx_bse,w" kx_done one || exit 1
    mkdir -p $P/kx; cp $P/kx_bse/ndb.Chi* $P/kx/
    # every q: exported response = BSE response, in-plane G reached, excitons inside the grid
    python3 - $P $NQX $WLO $WHI $DWIN $DOPED "$INTER" <<'PY' || exit 1
import glob, sys
p, nq, wlo, whi, dwin = sys.argv[1], int(sys.argv[2]), *map(float, sys.argv[3:6])
doped = sys.argv[6] == '1'     # the lowest states and the "gap" are transitions out of the partly filled band
inter = sys.argv[7] == '1'     # the report has the interband gap and A: check against those
q, d, bad, ns = None, {}, [], 0
for f in glob.glob(f'{p}/r-kx_bse_*'):
    for l in open(f, errors='ignore'):
        if 'in-plane G of the basis' in l: ns = int(l.split()[-2])     # printed just before the q line
        if 'BSE momentum index' in l: q = int(l.split()[-1]); d.setdefault(q, {})['ns'] = ns
        if q is None: continue
        if 'head of the exported response' in l: d[q]['head'] = [float(x) for x in l.split(':')[-1].split()]
        if 'minimum rcond' in l: d[q]['rcond'] = [float(x) for x in l.split(':')[-1].split()]
        if 'lowest excitation energies' in l: d[q]['low'] = float(l.split(':')[-1].split()[0])
        if 'lowest bright excitation (strength' in l: d[q]['br'] = float(l.split()[-1])
        if 'lowest transition energy of the window' in l: d[q]['gap'] = float(l.split()[-1])
        if inter and 'lowest bright interband excitation (strength' in l: d[q]['bi'] = float(l.split()[-1])
        if inter and 'interband gap, lowest transition from a full band' in l: d[q]['gi'] = float(l.split()[-1])
if inter:      # the interband A and gap replace the plain ones (missing A: 0, flagged below)
    for r in d.values(): r['br'], r['gap'] = r.get('bi', 0), r.get('gi', 0)
print('    q   head residual  |scale/c|   in-plane G   rcond          lowest   bright    gap')
for iq in range(1, nq + 1):
    r = d.get(iq, {})
    h, ns, rc = r.get('head', [9, 0, 0]), r.get('ns', 0), r.get('rcond', [0, 0])
    lo, br, gap = r.get('low', 0), r.get('br', 0), r.get('gap', 0)
    print(f'  {iq:3d}   {h[0]:11.2e}  {h[1]:9.6f}   {ns:5d}      {min(rc):9.2e}   {lo:8.4f} {br:8.4f} {gap:8.4f}')
    if not r: bad.append(f'q{iq}: no report')
    if h[0] > 1e-4 or abs(h[1] - 1) > 1e-3: bad.append(f'q{iq}: exported response differs from the BSE response')
    if ns < 7: bad.append(f'q{iq}: only {ns} in-plane G (need G=0 + the first star, 7): raise NG_X')
    ex = br if doped else min(lo, br)
    if ex - dwin < wlo: bad.append(f'q{iq}: exciton {ex:.4f} eV below the grid ({wlo} eV): raise WMARGIN')
    if br > whi - 0.002: bad.append(f'q{iq}: bright exciton {br:.4f} eV above the grid (top {whi} eV)')
    if whi >= gap and (inter or not doped): bad.append(f'q{iq}: grid reaches the gap {gap:.4f} eV')
if doped: print('  (doped: "lowest" is out of the partly filled band;' + (' "bright" and "gap" are the interband ones)' if inter else ' so is "gap"; the scan lists the transitions in the grid)'))
for b in bad: print('  !!!', b)
sys.exit(1 if bad else 0)
PY
    touch $P/kx/ok
    rm -f $P/kx_bse/ndb.BS_*        # the BSE kernel (large, not needed by the Casida runs)
  fi ;; esac

# ---------- Casida with the kernel at every q ----------
case $STAGE in scan|all)
  [ -f $P/kx/ok ] || { echo "!!! no checked kernel in prod/kx: run STAGE=export"; exit 1; }
  for q in $QS; do
    [ -s $P/sc_q$q.dat ] && [ -s $P/static_q$q.log ] && continue
    lo=$(rep_low kx_bse $q); br=$(rep kx_bse $q "$BRK")
    [ -n "$lo" ] && [ -n "$br" ] || { echo "!!! q$q: no BSE excitons in prod/r-kx_bse_*"; exit 1; }
    [ "$DOPED" = 1 ] && lo=$br       # doped: the lowest states are out of the partly filled band, below the grid
    read W1 W2 <<< $(python3 -c "print(f'{max(min($lo,$br)-$DWIN,$WLO):.4f} {min(max($lo,$br)+$DWIN,$WHI):.4f}')")
    say "q$q: BSE lowest $lo, bright $br eV: static Casida, and self-consistent on $W1..$W2 eV"
    fresh xs_q$q; bse_in $P/xs_q$q.in cas $q $q '% BSEChiKoutW' ' 0.0 | 0.0 | eV' '%'
    launch xs_q$q "xs_q$q,kx,w" "ls o-xs_q$q.Ktt_q${q}_w1 >/dev/null 2>&1" one || exit 1
    # doped: the transitions inside the grid (poles of chi0 there) and the lowest one out of the full bands
    [ "$DOPED" = 1 ] && python3 - $P/o-xs_q$q.Ktt_q${q}_transitions $WLO $WHI $VB <<'PY' | tee $P/doped_transitions_q$q.txt
import sys
import numpy as np
t = np.loadtxt(sys.argv[1], comments='#', ndmin=2)
lo, hi, vb = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
v, c, E, f = t[:, 7].astype(int), t[:, 8].astype(int), t[:, 9], t[:, 10]
full = v <= vb
print(f'    transitions: lowest {E.min():.4f} eV; lowest out of the full bands (v <= {vb}) {E[full].min():.4f} eV, grid {lo}..{hi} eV')
w = (E >= lo) & (E <= hi)
for vv, cc in sorted(set(zip(v[w], c[w]))):
    m = w & (v == vv) & (c == cc)
    print(f'    inside the grid: {vv} -> {cc}: {m.sum()} transitions, {E[m].min():.4f}..{E[m].max():.4f} eV, f {f[m].min():.3f}..{f[m].max():.3f}')
if not w.any():
    print('    no transition inside the grid')
if E[full].min() <= hi:
    print(f'    !!! the grid reaches the transitions out of the full bands ({E[full].min():.4f} eV): rerun the export with WTOP below it')
PY
    ( cd $P && python3 $T/ktt_casida.py o-xs_q$q.Ktt_q${q}_transitions o-xs_q$q.Ktt_q${q}_w1 $FB > static_q$q.log ) || exit 1
    rm -f $P/o-xs_q$q.Ktt_q${q}_w*
    fresh xw_q$q; bse_in $P/xw_q$q.in cas $q $q '% BSEChiKoutW' " $W1 | $W2 | eV" '%'
    launch xw_q$q "xw_q$q,kx,w" "ls o-xw_q$q.Ktt_q${q}_w[0-9]* >/dev/null 2>&1" one || exit 1
    ( cd $P && python3 $T/sc_scan.py o-xw_q$q.Ktt_q${q}_transitions o-xw_q$q.Ktt_q${q}_w* \
                --out sc_q$q.dat --exciton $br --delete $FB > sc_q$q.log 2>&1 ) || { tail -5 $P/sc_q$q.log; exit 1; }
    grep "= w at\|BSE = \|no crossing\|!!!" $P/sc_q$q.log | sed 's/^/    /'
    rm -rf $P/xs_q$q $P/xw_q$q
  done ;; esac

# ---------- checks of the kernel ----------
casida_static () {   # job kerneldir q -> static Casida (matrix at z = 0) -> prod/static_<job>.log
  local j=$1 kd=$2 q=$3
  fresh $j; bse_in $P/$j.in cas $q $q '% BSEChiKoutW' ' 0.0 | 0.0 | eV' '%'
  launch $j "$j,$kd,w" "ls o-$j.Ktt_q${q}_w1 >/dev/null 2>&1" one || return 1
  ( cd $P && python3 $T/ktt_casida.py o-$j.Ktt_q${q}_transitions o-$j.Ktt_q${q}_w1 $FB > static_$j.log ) || return 1
  rm -rf $P/o-$j.Ktt_q${q}_w* $P/$j
}
case $STAGE in basis)
  echo "=== kernel basis scan at q1: NG = $NG_LIST Ry ($(date +%H:%M)) ==="
  for g in $NG_LIST; do
    t=${g/./p}; j=kxb_$t
    if [ ! -s $P/static_xs$j.log ]; then
      if [ ! -s $P/${j}k/ndb.Chi ]; then
        fresh $j; ( NG_X="$g Ry"; bse_in $P/$j.in kx 1 1 )
        say "$j: export at q1, exchange/kernel $g Ry"
        launch $j "$j,w" "ls $j/ndb.Chi >/dev/null 2>&1" one || { echo "  $g Ry: export failed (ill-conditioned basis?), next"; continue; }
        mkdir -p $P/${j}k; cp $P/$j/ndb.Chi* $P/${j}k/; rm -f $P/$j/ndb.BS_*
      fi
      ( NG_X="$g Ry"; casida_static xs$j ${j}k 1 ) || { echo "  $g Ry: static Casida failed, next"; continue; }
    fi
  done
  python3 - $P "$NG_LIST" "$GAPX" "$BRK" <<'PY' | tee $P/basis_scan.dat
import glob, sys
p, gl, gapx, brk = sys.argv[1], sys.argv[2].split(), sys.argv[3], sys.argv[4]   # gapx: the gap of a doped SAVE
print('# kernel basis scan, q1: binding of the export BSE and of static Casida with fxc(w = 0)')
print('#  NG[Ry]  in-plane G  all G   rcond(P)   E_A(BSE)  gap      Eb(BSE)  Eb(static)  ratio')
for g in gl:
    j = 'kxb_' + g.replace('.', 'p'); d = {}
    for f in glob.glob(f'{p}/r-{j}_*'):
        for l in open(f, errors='ignore'):
            if 'in-plane G of the basis' in l: d['ns'], d['ng'] = map(int, l.split()[-2:])
            if 'minimum rcond' in l: d['rc'] = min(float(x) for x in l.split(':')[-1].split())
            if brk in l: d['ea'] = float(l.split()[-1])
            if 'lowest transition energy of the window' in l: d['gap'] = float(l.split()[-1])
    try:
        st = [l for l in open(f'{p}/static_xs{j}.log') if 'lowest bright' in l][-1]   # interband line last
        d['es'] = float(st.split(':')[1].split()[0])
    except Exception:
        pass
    if 'ea' not in d:
        print(f'  {g:>6s}  (no export: failed or ill-conditioned)'); continue
    if gapx: d['gap'] = float(gapx)
    eb = d['gap'] - d['ea']; ebs = d['gap'] - d.get('es', float('nan'))
    print(f'  {g:>6s}  {d.get("ns", 0):9d}  {d.get("ng", 0):6d}  {d.get("rc", 0):9.2e}  {d["ea"]:8.4f}  {d["gap"]:7.4f}  {eb:7.4f}  {ebs:9.4f}  {ebs / eb:6.1%}')
PY
;; esac

case $STAGE in wscan)
  j=kxw_q$QW; NWS=$(python3 -c "print(int(round(($WHI - $WSTEP) / $WSTEP)) + 1)")
  echo "=== kernel frozen at w = 0, $WSTEP..$WHI eV ($NWS + 1 values) at q$QW ($(date +%H:%M)) ==="
  if [ ! -s $P/${j}k/ndb.Chi ]; then
    fresh $j; ( XLO=$WSTEP XHI=$WHI XNS=$NWS; bse_in $P/$j.in kx $QW $QW )
    say "$j: export at q$QW on $NWS undamped frequencies"
    launch $j "$j,w" "ls $j/ndb.Chi >/dev/null 2>&1" one || exit 1
    mkdir -p $P/${j}k; cp $P/$j/ndb.Chi* $P/${j}k/; rm -f $P/$j/ndb.BS_*
  fi
  EX=$(rep $j $QW "$BRK"); GQ=${GAPX:-$(rep $j $QW 'lowest transition energy of the window')}
  if [ ! -s $P/wscan_q$QW.dat ]; then
    c=xw$j; fresh $c; ( XLO=$WSTEP XHI=$WHI XNS=$NWS; bse_in $P/$c.in cas $QW $QW '% BSEChiKoutW' " 0.0 | $WHI | eV" '%' )
    say "$c: Casida matrices with fxc(w) at every w"
    launch $c "$c,${j}k,w" "ls o-$c.Ktt_q${QW}_w1 >/dev/null 2>&1" one || exit 1
    ( cd $P && python3 $T/sc_scan.py o-$c.Ktt_q${QW}_transitions o-$c.Ktt_q${QW}_w* --out wscan_q$QW.dat \
                --exciton $EX --delete $FB > wscan_q$QW.log 2>&1 ) || { tail $P/wscan_q$QW.log; exit 1; }
    rm -rf $P/$c
  fi
  grep "= w at\|BSE = \|jumps" $P/wscan_q$QW.log | sed 's/^/  /'
  python3 - $P/wscan_q$QW.dat $EX $GQ $QW <<'PY'
import sys
import numpy as np
f, ex, gap, q = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
x = np.loadtxt(f, ndmin=2); w, lb, ll = x[:, 0], x[:, 1], x[:, 3]
i0 = np.argmin(abs(w)); ie = np.argmin(abs(w - ex))
print(f'  kernel frozen at w = 0      : lowest bright {lb[i0]:.4f} eV, binding {gap - lb[i0]:.4f} eV ({(gap - lb[i0]) / (gap - ex):.0%} of the BSE {gap - ex:.4f} eV)')
print(f'  kernel frozen at w = {w[ie]:.3f} : lowest bright {lb[ie]:.4f} eV, binding {gap - lb[ie]:.4f} eV (BSE exciton {ex:.4f} eV)')
try:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    lo, hi = min(lb.min(), ex) - 0.15, gap + 0.15
    ok = (lb > lo) & (lb < hi)
    ax.plot(w[ok], lb[ok], 'o', ms=3, color='#2a78d6', label='lowest bright eigenvalue, kernel frozen at ω')
    ax.plot(w, w, '-', color='#888888', lw=1, label='λ = ω')
    ax.axhline(ex, color='#eb6834', lw=1.2, ls='--', label=f'BSE exciton {ex:.3f} eV')
    ax.axhline(gap, color='#1baf7a', lw=1.2, ls=':', label=f'gap of the window {gap:.3f} eV')
    ax.set_xlim(0, w.max()); ax.set_ylim(lo, hi)
    ax.set_xlabel('ω at which f_xc(q, ω) is frozen (eV)'); ax.set_ylabel('static Casida eigenvalue λ (eV)')
    ax.set_title(f'q{q}: static Casida with the exact kernel at each ω')
    ax.legend(fontsize=8, loc='lower left'); fig.tight_layout()
    out = f.replace('.dat', '.png'); fig.savefig(out, dpi=150); print('  wrote', out)
except Exception as e:
    print('  no plot:', e)
PY
;; esac

case $STAGE in static0)
  [ -f $P/kx/ok ] || { echo "!!! no checked kernel in prod/kx: run STAGE=export"; exit 1; }
  ETA0=${ETA0:-0.01}
  echo "=== static response: BSE vs Casida with fxc(0), q1, broadening $ETA0 eV ($(date +%H:%M)) ==="
  for j in bcp cas0; do
    ls $P/o-$j.*_q1_* >/dev/null 2>&1 && continue
    fresh $j; ( XDM=$ETA0; bse_in $P/$j.in $j 1 1 )
    if [ $j = bcp ]; then launch $j "$j,w" "ls o-$j.*_q1_* >/dev/null 2>&1" one || exit 1
    else launch $j "$j,kx,w" "ls o-$j.*_q1_* >/dev/null 2>&1" one || exit 1; fi
    rm -rf $P/$j
  done
  python3 - $P <<'PY' | tee $P/static0.dat
import glob, sys
import numpy as np
p = sys.argv[1]
def spec(j):
    f = sorted(glob.glob(f'{p}/o-{j}.*_q1_*'))[0]
    return np.loadtxt(f)[:, :3]
b, c = spec('bcp'), spec('cas0')
print('# BSE (coupled, the export model) vs static Casida with fxc(0), q1: Re and Im of the response')
print('#   w[eV]   Re BSE      Re Casida    rel.diff   Im BSE      Im Casida')
for w0 in (0.0, 0.5, 1.0, 1.5):
    i = np.argmin(abs(b[:, 0] - w0))
    print(f'  {b[i, 0]:6.3f}  {b[i, 2]:10.5f}  {c[i, 2]:10.5f}  {abs(c[i, 2] - b[i, 2]) / abs(b[i, 2]):9.2e}  {b[i, 1]:10.5f}  {c[i, 1]:10.5f}')
ib, ic = np.argmax(b[:, 1]), np.argmax(c[:, 1])
print(f'# strongest peak: BSE {b[ib, 0]:.3f} eV, static Casida {c[ic, 0]:.3f} eV')
print('# expected: equal at w = 0 (fxc(0) reproduces the static response by construction), different peaks')
try:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.plot(b[:, 0], b[:, 1], color='#2a78d6', label='BSE')
    ax.plot(c[:, 0], c[:, 1], color='#eb6834', label='Casida, static f_xc(ω = 0)')
    ax.set_xlabel('ω (eV)'); ax.set_ylabel('Im α (q1)'); ax.legend(fontsize=8); fig.tight_layout()
    fig.savefig(f'{p}/static0.png', dpi=150); print('# wrote', f'{p}/static0.png')
except Exception as e:
    print('# no plot:', e)
PY
;; esac

case $STAGE in spectra)   # absorption at q1: BSE, chi0, chi and Casida with fxc frozen at 0 and at E_A
  [ -f $P/kx/ok ] || { echo "!!! no checked kernel in prod/kx: run STAGE=export"; exit 1; }
  ETAS=${ETAS:-0.03}; GQ=${GAPX:-$GDIR}
  EX=$(rep kx_bse 1 "$BRK"); [ -n "$EX" ] || { echo "!!! no A exciton in prod/r-kx_bse_*"; exit 1; }
  SHI=$(python3 -c "print(f'{$GQ + 0.8:.3f}')"); SNS=$(python3 -c "print(int(round($SHI / 0.005)) + 1)")
  echo "=== absorption at q1: BSE, chi0, chi, exact fxc frozen at 0 and at E_A = $EX eV, broadening $ETAS eV ($(date +%H:%M)) ==="
  if ! ls $P/o-bsp.*_q1_* >/dev/null 2>&1; then    # the export's BSE, broadened, 0..gap + 0.8 eV
    fresh bsp; ( XLO=0 XHI=$SHI XNS=$SNS XDM=$ETAS; bse_in $P/bsp.in bcp 1 1 )
    say "bsp: BSE spectrum"
    launch bsp "bsp,w" "ls o-bsp.*_q1_* >/dev/null 2>&1" one || exit 1
    rm -rf $P/bsp
  fi
  # the same BSE on DFT (KS) energies: its independent-particle column is chi0 without the GW corrections
  if ! ls $P/o-bks.*_q1_* >/dev/null 2>&1; then
    fresh bks; ( XLO=0 XHI=$SHI XNS=$SNS XDM=$ETAS; bse_in $P/bks.in bcp 1 1 ); sed -i '/^KfnQPdb/d' $P/bks.in
    say "bks: BSE spectrum on KS energies (for chi0 with DFT energies)"
    launch bks "bks,w" "ls o-bks.*_q1_* >/dev/null 2>&1" one || exit 1
    rm -rf $P/bks
  fi
  # the exact kernel on the broadened grid of that spectrum (w + i ETAS), then Casida with fxc(w) at each w
  # of it (BSEChiDyn): the full frequency dependence, which must lie on the BSE
  if [ ! -s $P/kxs/ndb.Chi ]; then
    fresh kxsp; ( XLO=0 XHI=$SHI XNS=$SNS XDM=$ETAS; bse_in $P/kxsp.in kx 1 1 )
    say "kxsp: export on the broadened grid, $SNS frequencies"
    launch kxsp "kxsp,w" "ls kxsp/ndb.Chi >/dev/null 2>&1" one || exit 1
    mkdir -p $P/kxs; cp $P/kxsp/ndb.Chi* $P/kxs/; rm -rf $P/kxsp
  fi
  if ! ls $P/o-xdyn.*_q1_* >/dev/null 2>&1; then
    fresh xdyn; ( XLO=0 XHI=$SHI XNS=$SNS XDM=$ETAS; bse_in $P/xdyn.in cas 1 1 )
    say "xdyn: Casida with fxc(w) at every w"
    launch xdyn "xdyn,kxs,w" "ls o-xdyn.*_q1_* >/dev/null 2>&1" one || exit 1
    rm -rf $P/xdyn
  fi
  for j in xsp0 xspA; do       # Casida matrices at z = 0 and at the kernel frequencies within DW of E_A
    ls $P/o-$j.Ktt_q1_w* >/dev/null 2>&1 && continue
    win=' 0.0 | 0.0 | eV'
    [ $j = xspA ] && win=$(python3 -c "print(f' {$EX - $DW:.4f} | {$EX + $DW:.4f} | eV')")
    fresh $j; bse_in $P/$j.in cas 1 1 '% BSEChiKoutW' "$win" '%'
    say "$j: Casida matrix at w =$win"
    launch $j "$j,kx,w" "ls o-$j.Ktt_q1_w* >/dev/null 2>&1" one || exit 1
    rm -rf $P/$j
  done
  FA=$(cd $P && python3 -c "
import glob, sys
best = None
for f in glob.glob('o-xspA.Ktt_q1_w*'):
    for l in open(f):
        if 'z =' in l:
            d = abs(float(l.split('z =')[1].split()[0]) - $EX); best = min(best or (d, f), (d, f)); break
        if not l.startswith('#'): break
print(best[1] if best else '')")
  [ -n "$FA" ] || { echo "!!! no Casida matrix near E_A in prod/o-xspA.Ktt_q1_w*"; exit 1; }
  ( cd $P && python3 $T/casida_spectra.py o-xsp0.Ktt_q1_transitions o-xsp0.Ktt_q1_w1 $FA \
      --bse $(ls o-bsp.alpha_q1_* o-bsp.eps_q1_* 2>/dev/null | head -1) --eta $ETAS \
      --dyn $(ls o-xdyn.alpha_q1_* o-xdyn.eps_q1_* 2>/dev/null | head -1) \
      --ks $(ls o-bks.alpha_q1_* o-bks.eps_q1_* 2>/dev/null | head -1) --exciton $EX --gap $GQ \
      --label "${LABEL:-}" --out casida_spectra ) || exit 1
;; esac

# ---------- summary ----------
case $STAGE in tddft)   # Yambo's ALDA and LRC at q1, on the grid of STAGE=spectra
  [ -s $P/kxs/ndb.Chi ] && [ -s $P/bsp.in ] && ls $P/o-bsp.*_q1_* >/dev/null 2>&1 \
    || { echo "!!! run STAGE=spectra first (BSE spectrum prod/o-bsp.* and kernel prod/kxs)"; exit 1; }
  EX=$(rep kx_bse 1 "$BRK"); [ -n "$EX" ] || { echo "!!! no A exciton in prod/r-kx_bse_*"; exit 1; }
  # the same frequency grid and broadening as the BSE spectrum of STAGE=spectra
  read SLO SHI <<< $(awk '/BEnRange/{getline; print $1, $3}' $P/bsp.in)
  read SDM <<< $(awk '/BDmRange/{getline; print $1}' $P/bsp.in); SNS=$(awk -F= '/BEnSteps/{print $2+0}' $P/bsp.in)
  echo "=== TDDFT kernels at q1 (ALDA, LRC) on the BSE grid $SLO..$SHI eV, $SNS points, broadening $SDM eV ($(date +%H:%M)) ==="
  if ! ls $P/o-tal.*_q1_* >/dev/null 2>&1; then
    fresh tal; ( XLO=$SLO XHI=$SHI XNS=$SNS XDM=$SDM; bse_in $P/tal.in alda 1 1 )
    say "tal: ALDA in transition space"
    launch tal "tal" "ls o-tal.*_q1_* >/dev/null 2>&1" one || exit 1
    rm -rf $P/tal
  fi
  # alpha of the exact kernel: fxc_00(q1, w) = -alpha/|q1|^2 at w = 0 and at E_A (kernel of prod/kxs,
  # on w + i eta; the real part). Yambo's LRC is fxc_00 = +LRC_alpha/|q|^2, so LRC_alpha = -alpha
  read A0 AX <<< $(cd $P && python3 - $EX <<'PY'
import sys, numpy as np, netCDF4
d = netCDF4.Dataset('kxs/ndb.Chi_fragment_1')
w = d.variables['CHI_FREQ_Q_1'][:][:, 0] * 27.211386
f00 = d.variables['FXC_Q_1'][:][:, 0, 0, 0]
qpg = netCDF4.Dataset('kxs/ndb.Chi').variables['CHI_QPG'][:]
q = abs(complex(qpg[0, 0, 0], qpg[0, 0, 1]))
a = -f00 * q ** 2
ex = float(sys.argv[1])
print(f'{a[0]:.4f}', f'{np.interp(ex, w, a):.4f}' if w.min() <= ex <= w.max() else 'nan')
PY
)
  echo "  exact kernel head: alpha(0) = $A0, alpha(E_A = $EX eV) = $AX"
  # alpha = -fxc_00 q^2 is the LRC form (fxc ~ 1/q^2) of a bulk kernel; with a Coulomb cutoff the 2D head
  # does not scale like 1/q^2 and this number depends on the optical q0 (WS2 slab: ~1e4). Such values
  # are not run: the LRC scan LRC_ALPHAS stands alone then
  AH=""
  for v in $A0 $AX; do
    [ "$v" = nan ] && continue
    if python3 -c "import sys; sys.exit(0 if 0 < $v < 10 else 1)"; then AH="$AH $v"
    else echo "  !!! alpha = $v from the exact head: not a bulk-like 1/q^2 head (Coulomb cutoff?), not used for LRC"; fi
  done
  if ! ls $P/o-trpa.*_q1_* >/dev/null 2>&1; then    # the LRC baseline: RPA (Hartree) in G space
    fresh trpa; chi_in $P/trpa.in Hartree $SLO $SHI $SNS $SDM
    say "trpa: RPA in G space (LRC with alpha = 0)"
    launch trpa "trpa" "ls o-trpa.*_q1_* >/dev/null 2>&1" one && rm -rf $P/trpa
  fi
  for a in $AH ${LRC_ALPHAS:-1 1.5 2 2.5 3}; do
    ls $P/o-tlr$a.*_q1_* >/dev/null 2>&1 && continue
    fresh tlr$a; chi_in $P/tlr$a.in LRC $SLO $SHI $SNS $SDM "LRC_alpha= $(python3 -c "print(-($a))")"
    say "tlr$a: LRC, alpha = $a"
    launch tlr$a "tlr$a" "ls o-tlr$a.*_q1_* >/dev/null 2>&1" one || continue
    rm -rf $P/tlr$a
  done
  # every run must have read the QP energies (a missing or unreadable gwqp/ndb.QP only warns in Yambo)
  bad=$(grep -l "I/O problems in reading QP database" $P/r-tal_* $P/r-tlr*_* $P/r-trpa_* 2>/dev/null)
  if [ -n "$bad" ]; then
    echo "!!! QP database not read (DFT energies used) in: $(echo $bad | xargs -n1 basename | tr '\n' ' ')"
    echo "    check prod/gwqp -> $(readlink $P/gwqp 2>/dev/null) and its ndb.QP; delete those runs (rm prod/[ro]-tal* ...) and rerun"
    exit 1
  fi
  # the A peak of each spectrum: the lowest maximum above 20% of the largest, below the gap + 0.3 eV
  ( cd $P && python3 - $EX ${GAPX:-$GDIR} $A0 $AX <<'PY'
import glob, sys, numpy as np
ex, gap, a0, ax = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3], sys.argv[4]
def spec(job):
    f = sorted(glob.glob(f'o-{job}.alpha_q1_*') or glob.glob(f'o-{job}.eps_q1_*'))
    return (f[0], np.loadtxt(f[0], comments='#', ndmin=2)) if f else (None, None)
def peak(x):
    w, y = x[:, 0], x[:, 1]; m = w <= gap + 0.3
    w, y = w[m], y[m]; thr = 0.2 * y.max()
    for i in range(1, len(y) - 1):
        if y[i] >= thr and y[i] >= y[i - 1] and y[i] >= y[i + 1]:
            return w[i], y[i]
    return w[np.argmax(y)], y.max()
import re
rows = [('bsp', 'BSE (coupled)'), ('tal', 'ALDA (transition space)'), ('trpa', 'RPA, G space (LRC alpha = 0)')]
lrc = sorted({m.group(1) for m in (re.match(r'o-tlr([-\d.]+)\.(alpha|eps)_q1', f) for f in glob.glob('o-tlr*'))
              if m}, key=float)
for a in lrc:
    tag = ' (exact head, w = 0)' if a == a0 else (' (exact head, w = E_A)' if a == ax else '')
    rows.append((f'tlr{a}', f'LRC alpha = {a}{tag}'))
out = open('tddft_compare.dat', 'w')
out.write(f'# q1, A exciton of the BSE export {ex} eV, QP gap {gap} eV\n# kernel  A peak (eV)  binding (eV)  file\n')
print(f'  {"kernel":40s} {"A peak":>8s} {"binding":>8s}')
for job, name in rows:
    f, x = spec(job)
    if x is None: continue
    w, y = peak(x)
    out.write(f'{name:40s} {w:9.4f} {gap - w:9.4f}  {f}\n')
    print(f'  {name:40s} {w:8.4f} {gap - w:8.4f}   {f}')
PY
  ) || exit 1
  echo "  -> prod/tddft_compare.dat; plot in prod/ with plot_tddft_kernels.py (edit its SETTINGS block)"
;; esac

case $STAGE in summary|all)
  [ -f $P/kx/ok ] || { echo "!!! no checked kernel: run STAGE=export"; exit 1; }
  cd $P
  python3 $T/fxc_export.py kx --out fxc_GGq_static --static --sym --inplane > fxc_static.out || { tail fxc_static.out; exit 1; }
  python3 $T/fxc_export.py kx --out fxc_GGq_allw --sym --inplane > fxc_allw.out || { tail fxc_allw.out; exit 1; }
  if ls sc_q*.dat >/dev/null 2>&1; then
    python3 $T/xq_summary.py --bse r-kx_bse_* --npz fxc_GGq_static.npz --out xq_dispersion ${GAPX:+--gap $GAPX} ${INTER:+--interband} > xq_summary.out || { tail xq_summary.out; exit 1; }
    [ -s xq_dispersion_omega.dat ] && python3 $T/fxc_export.py kx --at xq_dispersion_omega.dat --sym --inplane --out fxc_GGq_scw > fxc_scw.out
  fi
  python3 - "$P" "$(basename "$TOP")${GWDIR:+ (GW on the ${GGRID}x$GGRID grid of $GWDIR, corrections interpolated: $QPINTERP)}" "$GDIR" "$GIND" "$SF" "$NGRID" "$BLO-$BHI" \
    "$(awk -F= '/BSENGexx/{print $2; exit}' bse_ref.in 2>/dev/null)" "$(awk -F= '/BSENGexx/{print $2; exit}' kx_bse.in 2>/dev/null)" \
    "$GP/o-gw.qp" "$VB" "$CB" "$GW_BANDS${GTERM:+ + $GTERM}" "${GGRID}x$GGRID" "$GAPX" "$BRK" > $SUMF <<'PY'
import glob, sys
import numpy as np
p, name, gdir, gind, sf, ngrid, bands, exx, ngx, gwqp, vb, cb, gwb, ggrid, gapx, brk = sys.argv[1:]
vb, cb = int(vb), int(cb)
def rep(job, key, q=1):
    i, v = None, None
    for f in glob.glob(f'{p}/r-{job}_*'):
        for l in open(f, errors='ignore'):
            if 'BSE momentum index' in l: i = int(l.split()[-1])
            if (i in (None, q)) and key in l: v = l
    return v
num = lambda l, k=-1: float(l.split()[k]) if l else float('nan')
print(f'{name}: {ngrid}x{ngrid} k grid, {"spinors (SOC)" if sf == "2" else "no SOC"}, BSE bands {bands}')
if gapx:
    print(f'QP gap (G0W0, RIM-W) of the GW grid: direct {gdir} eV. DOPED: partly filled conduction band; kernel at q1 only;'
          f' every gap and Eb below are against {gapx} eV (VB -> CB); no intraband (Drude) part in the kernel')
else:
    print(f'QP gap (G0W0, RIM-W) of the GW grid: direct {gdir} eV; QP indirect gap of this grid {gind} eV')
# G0W0 at the k of the smallest direct gap of the GW grid: KS and QP energies, corrections
try:
    E0, dE = {}, {}
    for l in open(gwqp):
        if l.lstrip().startswith('#') or not l.strip(): continue
        x = l.split(); k, b = int(float(x[0])), int(float(x[1])); E0[(k, b)] = float(x[2]); dE[(k, b)] = float(x[3])
    ks = sorted({k for k, b in E0 if (k, vb) in E0 and (k, cb) in E0})
    kg = min(ks, key=lambda k: E0[(k, cb)] + dE[(k, cb)] - E0[(k, vb)] - dE[(k, vb)])
    gks = E0[(kg, cb)] - E0[(kg, vb)]; gqp = gks + dE[(kg, cb)] - dE[(kg, vb)]
    print(f'G0W0 (PPA, {gwb} bands, {ggrid} grid), at k{kg} of that grid (the direct gap):')
    print(f'    KS gap {gks:.4f} eV -> QP gap {gqp:.4f} eV (opening {gqp - gks:.4f} eV); '
          f'dE(VB {vb}) {dE[(kg, vb)]:+.4f} eV, dE(CB {cb}) {dE[(kg, cb)]:+.4f} eV')
    dv = [dE[(k, vb)] for k in ks]; dc = [dE[(k, cb)] for k in ks]
    print(f'    corrections over the {len(ks)} k of the GW grid: dE(VB) {min(dv):+.4f}..{max(dv):+.4f} eV, '
          f'dE(CB) {min(dc):+.4f}..{max(dc):+.4f} eV')
except Exception as e:
    print('G0W0 table not read:', e)
for job, what in (('bse_ref', f'reference BSE (TDA, exchange{exx} on all G)'),
                  ('kx_bse', f'export BSE (coupling, exchange{ngx} on in-plane G), q1')):
    a = num(rep(job, brk)); g = float(gapx) if gapx else num(rep(job, 'lowest transition energy of the window'))
    lo = rep(job, 'lowest excitation energies'); lo = float(lo.split(':')[-1].split()[0]) if lo else float('nan')
    print(f'{what}:\n    lowest {lo:.4f} eV, A (lowest bright) {a:.4f} eV, gap {g:.4f} eV, Eb(A) {g - a:.4f} eV')
# Casida with fxc(q, w) against the BSE, per q: every BSE state of the export report (its six lowest)
# inside the scanned window and visible in the density response (strength >= 1e-4 of the brightest)
# must be a self-consistent solution lambda(w) = w. States with strength < 1e-6 (spin-forbidden dark
# excitons with SOC) have no pole in P, so no density kernel reproduces them: listed, not checked.
bse, q = {}, None
for f in glob.glob(f'{p}/r-kx_bse_*'):
    for l in open(f, errors='ignore'):
        if 'BSE momentum index' in l: q = int(l.split()[-1])
        if q and 'lowest excitation energies' in l: bse.setdefault(q, {})['E'] = [float(v) for v in l.split(':')[-1].split()]
        if q and 'their relative optical strength' in l: bse.setdefault(q, {})['S'] = [float(v) for v in l.split(':')[-1].split()]
        if q and brk in l: bse.setdefault(q, {})['B'] = float(l.split()[-1])
rows, worst, dark = [], 0.0, []
for f in sorted(glob.glob(f'{p}/sc_q*.log'), key=lambda x: int(x.split('sc_q')[-1][:-4])):
    iq = int(f.split('sc_q')[-1][:-4])
    xs = []
    for l in open(f):
        if l.startswith('lambda_') and '= w at' in l:
            xs += [float(v) for v in l.split('= w at')[1].split('eV')[0].split(',')]
    try:
        w = np.loadtxt(f'{p}/sc_q{iq}.dat', ndmin=2)[:, 0]
    except Exception:
        continue
    # the scan follows the lowest eigenvalue and the lowest bright one (> 1%): check the BSE lowest
    # visible state and the BSE lowest bright state
    ES = list(zip(bse.get(iq, {}).get('E', []), bse.get(iq, {}).get('S', [])))
    dark += [(iq, E) for E, S in ES if S < 1e-6 and w.min() <= E <= w.max()]
    want = [next(((E, S) for E, S in ES if S >= 1e-4), None), next(((E, S) for E, S in ES if S > 1e-2), None)]
    # the lowest bright state itself: not among the six lowest when they are transitions out of a
    # partly filled band (doped SAVE)
    B = bse.get(iq, {}).get('B')
    if B is not None and not any(x and abs(x[0] - B) < 1e-5 for x in want):
        want.append((B, float('nan')))
    for E, S in {x for x in want if x and w.min() <= x[0] <= w.max()}:
        d = min((abs(x - E) for x in xs), default=np.inf) * 1000
        worst = max(worst, d); rows.append((iq, E, S, d))
if rows:
    print(f'Casida with fxc(q, w) vs BSE (lowest visible and lowest bright state of each q): {len(rows)} states at {len({r[0] for r in rows})} q,'
          f' max |self-consistent - BSE| = {worst:.2f} meV (should be ~1 meV or less)')
    for iq, E, S, d in rows:
        if d > 1:
            print(f'    q{iq}: BSE state {E:.4f} eV (strength {S:.1e}) found only to {d:.1f} meV: near a pole of fxc(w)?'
                  ' a finer DW (re-export) resolves it')
    if dark:
        print(f'  BSE states with no density vertex at that q (strength < 1e-6), not poles of P(q), so not in Casida at that q: '
              + ', '.join(f'q{i} {E:.4f}' for i, E in dark[:8]) + (' ...' if len(dark) > 8 else ''))
        print('    (at q1: the partner of a degenerate pair polarized across the field direction, or spin-forbidden with SOC)')
    try:
        x = np.loadtxt(f'{p}/xq_dispersion.dat', ndmin=2)
        print(f'q1, A exciton (lowest bright), energies and binding (gap of the window {x[0, 2]:.4f} eV):')
        print(f'    BSE (export)                     {x[0, 4]:.4f} eV   Eb {x[0, 8]:.4f} eV')
        print(f'    TDDFT, exact fxc(w), self-cons.  {x[0, 6]:.4f} eV   Eb {x[0, 9]:.4f} eV')
        print(f'    TDDFT, static fxc(q1, 0)         {x[0, 7]:.4f} eV   Eb {x[0, 10]:.4f} eV ({x[0, 10] / x[0, 8]:.1%} of the BSE)')
        ok = np.isfinite(x[:, 6])
        if ok.sum() > 1:
            i = np.nanargmin(x[:, 3])
            print(f'all {len(x)} q: lowest exciton {x[i, 3]:.4f} eV at q{int(x[i, 0])} (|q| = {x[i, 1]:.4f} bohr^-1); '
                  f'static fxc(q, 0) binds {np.nanmin(x[:, 10]):.4f}..{np.nanmax(x[:, 10]):.4f} eV '
                  f'(BSE {np.nanmin(x[:, 8]):.4f}..{np.nanmax(x[:, 8]):.4f} eV)')
    except Exception:
        pass
else:
    print('no self-consistent Casida results yet (STAGE=scan)')
print('kernel files (prod/): fxc_GGq_static.*, fxc_GGq_allw.*' + (', fxc_GGq_scw.*' if glob.glob(f'{p}/fxc_GGq_scw*') else ''))
PY
  cat $SUMF
  ls -lh $P/fxc_GGq_* $P/xq_dispersion* 2>/dev/null | awk '{n = split($NF, a, "/"); print "  " $5 "  prod/" a[n]}' ;; esac
