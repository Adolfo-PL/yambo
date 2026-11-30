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
# Per mode (res: "nqs-res" with BSEmod= "resonant"; cpl: "nqs" with BSEmod= "coupling") and basis
# NG (RL), in prod/ (the basis is in the job names, so another NG makes new runs):
#   nq<m><NG>_ref : the BSE of bcp.in in the 3D basis (no BSEGinplane, BSENGexx= NG RL)
#   nq<m><NG>_kx  : the export of kx_bse.in at q1 with the NQS mode, BSENGexx = BSENGfxc = NG RL,
#                   no BSEGinplane, BEnSteps= NSTEP (the static Casida uses w = 0 only)
#   nq<m><NG>_cas : the static Casida of cas0.in in the same basis, reading nq<m><NG>_kx/ndb.Chi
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
TOP=$PWD; P=$TOP/prod
SUM=$P/nqs_exact_summary.txt

# --- the fork: the NQS kernel, and a binary built after it ---
grep -q "TDDFT_Chi_static_nq_kernel" $YSRC/src/tddft/TDDFT_Chi_dynamic.F 2>/dev/null || {
  echo "!!! $YSRC lacks BSEChiOut= \"nqs\": git pull there (branch claude/nbd-file-generation-path-yidcr2)"; exit 1; }
for f in src/bse/K_Chi_export.F src/tddft/TDDFT_Chi_dynamic.F src/bse/K_kernel.F; do
  [ "$(which yambo)" -nt $YSRC/$f ] || { echo "!!! $(which yambo) is older than $YSRC/$f: make yambo"; exit 1; }
done
python3 -c "import numpy" 2>/dev/null || { echo "!!! python3 lacks numpy (spectrum comparison)"; exit 1; }

# --- the BSE folder ---
for f in kx_bse.in bcp.in cas0.in; do
  [ -f $P/$f ] || { echo "!!! prod/$f not found: run exact_kernel.sh STAGE=export and STAGE=static0 here first"; exit 1; }
done
ls $P/w/ndb.em1s >/dev/null 2>&1 || { echo "!!! prod/w/ndb.em1s not found: the screening of this folder"; exit 1; }
[ -f $TOP/r_setup ] || { echo "!!! r_setup not found in $TOP"; exit 1; }
NKBZ=$(awk -F: '/BZ +K-points/ && !/IBZ/{print $2+0; exit}' $TOP/r_setup)
VB=$(awk -F: '/Filled Bands/{print $2+0; exit}' $TOP/r_setup)
read BLO BHI <<< $(awk '/% *BSEBands/{getline; gsub(/\|/," "); print $1, $2; exit}' $P/kx_bse.in)
[ -n "$NKBZ" ] && [ -n "$VB" ] && [ -n "$BLO" ] && [ -n "$BHI" ] || {
  echo "!!! cannot read BZ k, VB (r_setup) or BSEBands (prod/kx_bse.in)"; exit 1; }
NT=$(( NKBZ * (VB - BLO + 1) * (BHI - VB) ))   # resonant transitions of the window (upper bound)
# exactness needs NG >= transitions (rows); a scan or FORCE=1 may use fewer
msg=""
if [ "$STAGE" != scan ] && [ "$FORCE" != 1 ]; then
  [ "$STAGE" = cpl ] || [ "$NG_RES" -ge "$NT" ] || msg="$msg\n!!! NG_RES=$NG_RES < $NT resonant transitions: the kernel cannot be exact (FORCE=1 runs the projection)"
  [ "$STAGE" = res ] || [ "$NG_CPL" -ge $((2 * NT)) ] || msg="$msg\n!!! NG_CPL=$NG_CPL < $((2 * NT)) coupled rows (FORCE=1 runs the projection)"
fi
# memory of the export's frequency loop: 8 NG x NG complex(DP) matrices per OpenMP thread
memchk () {   # NG (RL; the G count is a little larger after the shell closure)
  local need mem=${SLURM_MEM_PER_NODE:-0}
  need=$(awk -v n=$1 -v t=$OMP_NUM_THREADS 'BEGIN{printf "%d", 8*16*(1.05*n)^2*t/1048576}')
  [ "$mem" -gt 0 ] && [ "$need" -gt $((mem * 8 / 10)) ] &&
    echo "!!! the export with $1 RL needs about $((need / 1024)) GB ($OMP_NUM_THREADS threads) > 80% of the job's $((mem / 1024)) GB: fewer threads (--cpus-per-task) or a smaller NG"
}
NGS=""
case $STAGE in res) NGS=$NG_RES;; cpl) NGS=$NG_CPL;; all) NGS="$NG_RES $NG_CPL";; scan) NGS=$SCAN;; esac
for ng in $NGS; do msg="$msg$(m=$(memchk $ng); [ -n "$m" ] && echo "\n$m")"; done
[ -z "$msg" ] || { echo -e "${msg#\\n}"; exit 1; }

# --- an input from an exact_kernel.sh one; every edited line must occur exactly once ---
mkin () {   # src dst edits... : "SET key value", "DEL key", "Q1"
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

mvars () {  # res | cpl : TAG, OUT (BSEChiOut), BSEMOD
  if [ $1 = res ]; then TAG=r; OUT='"nqs-res"'; BSEMOD='"resonant"'
  else TAG=c; OUT='"nqs"'; BSEMOD='"coupling"'; fi
}
export_run () {   # m NG : the export nq<m><NG>_kx (kept if done); sets KX ROWS NGK RANK SV RES RESP REDO KMIN
  local t0=$SECONDS
  mvars $1; KX=nq$TAG$2_kx; REDO=0; KMIN=kept
  if [ -s $P/$KX/ndb.Chi ] && [ -n "$(nqs_line $KX 'NQS: transitions (rows), G vectors, rank')" ]; then
    echo "  $KX exists: kept"
  else
    fresh $KX; REDO=1
    mkin $P/kx_bse.in $P/$KX.in SET BSEChiOut "$OUT" Q1 DEL BSEGinplane SET BSENGexx "$2 RL" \
         SET BSENGfxc "$2 RL" SET BEnSteps "$NSTEP" || return 1
    run $KX "$KX,w" "ls $KX/ndb.Chi >/dev/null 2>&1" || return 1
    KMIN=$(( (SECONDS - t0) / 60 ))
  fi
  read ROWS NGK RANK <<< "$(nqs_line $KX 'NQS: transitions (rows), G vectors, rank')"
  read SV RES <<< "$(nqs_line $KX 'NQS: smallest kept/largest singular value, residual')"
  RESP=$(nqs_line $KX 'NQS: response of E + Kf vs')
  [ -n "$RANK" ] && [ -n "$RES" ] || { echo "!!! $KX: no NQS lines in prod/r-${KX}_*"; return 1; }
  echo "  $KX: transitions $ROWS, G $NGK, rank $RANK, smallest kept/largest singular value $SV, residual $RES,"\
       "response check $RESP"
}

mode () {   # res | cpl : the three runs and the checks; 0 if the Casida spectrum is the BSE one (FORCE: if it ran)
  local m=$1 ng ref cas exact=1
  [ $m = res ] && ng=$NG_RES || ng=$NG_CPL
  mvars $m; ref=nq$TAG${ng}_ref; cas=nq$TAG${ng}_cas
  echo "=== $m: BSEChiOut= $OUT, BSEmod= $BSEMOD, $ng RL 3D G, $NT resonant transitions (bands $BLO-$BHI, $NKBZ k) ==="
  # 1. the export (first: a kernel that is not exact stops before the BSE)
  export_run $m $ng || return 1
  { echo "=== $m ($(date)): BSEChiOut= $OUT, $ng RL"
    echo "  export: transitions $ROWS, G $NGK, rank $RANK, singular value ratio $SV, residual $RES, response check $RESP"
  } >> $SUM
  if [ "$RANK" != "$ROWS" ] || ! awk -v r="$RES" 'BEGIN{exit !(r <= 1e-6)}'; then
    exact=0
    if [ "$FORCE" != 1 ]; then
      echo "!!! $m: the kernel is not exact (rank $RANK of $ROWS, residual $RES): Casida skipped; raise"\
           "NG_$(echo $m | tr a-z A-Z) (more 3D G), or FORCE=1 to run it with the projected kernel" | tee -a $SUM
      return 1
    fi
    echo "  FORCE=1: the Casida with the projected kernel (rank $RANK of $ROWS, residual $RES); its spectrum is"\
         "not expected to match the BSE" | tee -a $SUM
  fi
  # 2. the BSE in the 3D basis
  if ls $P/o-$ref.*_q1_* >/dev/null 2>&1; then echo "  $ref exists: kept"
  else
    fresh $ref
    mkin $P/bcp.in $P/$ref.in SET BSEmod "$BSEMOD" DEL BSEGinplane SET BSENGexx "$ng RL" || return 1
    run $ref "$ref,w" "ls o-$ref.*_q1_* >/dev/null 2>&1" || return 1
  fi
  # 3. the static Casida with it
  [ $REDO = 1 ] && fresh $cas
  if ls $P/o-$cas.*_q1_* >/dev/null 2>&1; then echo "  $cas exists: kept"
  else
    fresh $cas
    mkin $P/cas0.in $P/$cas.in SET BSEmod "$BSEMOD" DEL BSEGinplane SET BSENGexx "$ng RL" \
         SET BSENGfxc "$ng RL" || return 1
    run $cas "$cas,$KX,w" "ls o-$cas.*_q1_* >/dev/null 2>&1" || return 1
  fi
  # 4. the spectra
  python3 - $P $ref $cas $TOL $exact <<'PY' | tee -a $SUM
import glob, sys
import numpy as np
p, ref, cas, tol, exact = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5] == '1'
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
    print('  PROJECTED kernel (FORCE=1): no pass/fail; the difference above is the effect of the projection')
    sys.exit(0)
print('  PASS: the static Casida with the NQS kernel gives the BSE spectrum' if dev <= tol else
      '  FAIL: the static Casida with the NQS kernel differs from the BSE')
sys.exit(0 if dev <= tol else 1)
PY
  local ok=${PIPESTATUS[0]}
  echo "  lowest excitations [eV]: BSE $(low $ref) | Casida $(low $cas)" | tee -a $SUM
  return $ok
}

scan () {   # the exports of SCAN_MODE for each NG of SCAN: rank and residual vs basis
  local ng out=$P/nqs_scan.txt
  mvars $SCAN_MODE
  { echo "# nqs scan ($(date)): BSEChiOut= $OUT, $NT resonant transitions (bands $BLO-$BHI, $NKBZ k)"
    echo "# exact needs rank = rows and residual <= 1e-6; sv = smallest kept/largest singular value (cut 1e-6)"
    printf '# %7s %7s %7s %7s %12s %12s %12s %6s\n' NG_RL G rows rank sv residual response min
  } | tee -a $out
  for ng in $SCAN; do
    echo "=== scan: $ng RL ($(date +%H:%M)) ==="
    export_run $SCAN_MODE $ng || { echo "!!! $ng RL failed: next basis" | tee -a $out; continue; }
    printf '  %7s %7s %7s %7s %12s %12s %12s %6s\n' $ng $NGK $ROWS $RANK $SV $RES "${RESP:--}" $KMIN | tee -a $out
  done
}

echo "=== nqs_exact: $(basename $TOP), STAGE=$STAGE, FORCE=$FORCE, 1 task x $OMP_NUM_THREADS threads ($(date +%H:%M)) ==="
case $STAGE in
  res)  mode res; exit $? ;;
  cpl)  mode cpl; exit $? ;;
  all)  mode res || [ "$FORCE" = 1 ] || { echo "!!! resonant-only check failed: coupling not run"; exit 1; }
        mode cpl; exit $? ;;
  scan) scan; exit 0 ;;
esac
