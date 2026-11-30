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
# Per mode (res: "nqs-res" with BSEmod= "resonant"; cpl: "nqs" with BSEmod= "coupling"), in prod/:
#   nq<m>_ref : the BSE of bcp.in in the 3D basis (no BSEGinplane, BSENGexx= NG RL)
#   nq<m>_kx  : the export of kx_bse.in at q1 with the NQS mode, BSENGexx = BSENGfxc = NG RL,
#               no BSEGinplane, BEnSteps= NSTEP (the static Casida uses w = 0 only)
#   nq<m>_cas : the static Casida of cas0.in in the same basis, reading nq<m>_kx/ndb.Chi
# The Casida run starts only if the export reports rank = transitions and residual <= 1e-6.
# Then the two spectra are compared (max relative difference of Re and Im, tolerance TOL).
# Finished runs are kept and skipped; the summary goes to prod/nqs_exact_summary.txt.
# All runs are one MPI task with OpenMP threads (the export is MPI-serial).

STAGE=${STAGE:-res}                  # res | cpl | all (cpl only if res passed)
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

case $STAGE in res|cpl|all) ;; *) echo "!!! STAGE=$STAGE: use res, cpl or all"; exit 1;; esac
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
msg=""
[ "$NG_RES" -ge "$NT" ] || msg="$msg\n!!! NG_RES=$NG_RES < $NT resonant transitions: the kernel cannot be exact"
[ "$STAGE" = res ] || [ "$NG_CPL" -ge $((2 * NT)) ] || msg="$msg\n!!! NG_CPL=$NG_CPL < $((2 * NT)) coupled rows"
[ -z "$msg" ] || { echo -e "$msg"; exit 1; }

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
nqs_line () { awk -F: -v p="$2" 'index($0,p){v=$NF} END{print v}' $P/r-$1_* 2>/dev/null; }
low () { awk '/lowest excitation energies/{v=$0} END{sub(/.*: */,"",v); print v}' $P/r-$1_* 2>/dev/null; }

mode () {   # res | cpl : the three runs and the checks; returns 0 if the Casida spectrum is the BSE one
  local m=$1 tag ng out bsemod ref kx cas redo=0 rows ngk rank sv res resp
  if [ $m = res ]; then tag=r; ng=$NG_RES; out='"nqs-res"'; bsemod='"resonant"'
  else tag=c; ng=$NG_CPL; out='"nqs"'; bsemod='"coupling"'; fi
  ref=nq${tag}_ref; kx=nq${tag}_kx; cas=nq${tag}_cas
  echo "=== $m: BSEChiOut= $out, BSEmod= $bsemod, $ng RL 3D G, $NT resonant transitions (bands $BLO-$BHI, $NKBZ k) ==="
  # 1. the BSE in the 3D basis
  if ls $P/o-$ref.*_q1_* >/dev/null 2>&1; then echo "  $ref exists: kept"
  else
    fresh $ref
    mkin $P/bcp.in $P/$ref.in SET BSEmod "$bsemod" DEL BSEGinplane SET BSENGexx "$ng RL" || return 1
    run $ref "$ref,w" "ls o-$ref.*_q1_* >/dev/null 2>&1" || return 1
  fi
  # 2. the export
  if [ -s $P/$kx/ndb.Chi ] && [ -n "$(nqs_line $kx 'NQS: transitions')" ]; then echo "  $kx exists: kept"
  else
    fresh $kx; redo=1
    mkin $P/kx_bse.in $P/$kx.in SET BSEChiOut "$out" Q1 DEL BSEGinplane SET BSENGexx "$ng RL" \
         SET BSENGfxc "$ng RL" SET BEnSteps "$NSTEP" || return 1
    run $kx "$kx,w" "ls $kx/ndb.Chi >/dev/null 2>&1" || return 1
  fi
  read rows ngk rank <<< "$(nqs_line $kx 'NQS: transitions')"
  read sv res <<< "$(nqs_line $kx 'NQS: smallest kept')"
  resp=$(nqs_line $kx 'NQS: response of E')
  echo "  $kx: transitions $rows, G $ngk, rank $rank, smallest kept/largest singular value $sv, residual $res,"\
       "response check $resp"
  { echo "=== $m ($(date)): BSEChiOut= $out, $ng RL"
    echo "  export: transitions $rows, G $ngk, rank $rank, singular value ratio $sv, residual $res, response check $resp"
  } >> $SUM
  if [ -z "$rank" ] || [ "$rank" != "$rows" ] || ! awk -v r="$res" 'BEGIN{exit !(r <= 1e-6)}'; then
    echo "!!! $m: the kernel is not exact (rank $rank of $rows, residual $res): Casida skipped; raise"\
         "NG_$(echo $m | tr a-z A-Z) (more 3D G) and rerun" | tee -a $SUM
    return 1
  fi
  # 3. the static Casida with it
  [ $redo = 1 ] && fresh $cas
  if ls $P/o-$cas.*_q1_* >/dev/null 2>&1; then echo "  $cas exists: kept"
  else
    fresh $cas
    mkin $P/cas0.in $P/$cas.in SET BSEmod "$bsemod" DEL BSEGinplane SET BSENGexx "$ng RL" \
         SET BSENGfxc "$ng RL" || return 1
    run $cas "$cas,$kx,w" "ls o-$cas.*_q1_* >/dev/null 2>&1" || return 1
  fi
  # 4. the spectra
  python3 - $P $ref $cas $TOL <<'PY' | tee -a $SUM
import glob, sys
import numpy as np
p, ref, cas, tol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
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
print('  PASS: the static Casida with the NQS kernel gives the BSE spectrum' if dev <= tol else
      '  FAIL: the static Casida with the NQS kernel differs from the BSE')
sys.exit(0 if dev <= tol else 1)
PY
  local ok=${PIPESTATUS[0]}
  echo "  lowest excitations [eV]: BSE $(low $ref) | Casida $(low $cas)" | tee -a $SUM
  return $ok
}

echo "=== nqs_exact: $(basename $TOP), STAGE=$STAGE, 1 task x $OMP_NUM_THREADS threads ($(date +%H:%M)) ==="
case $STAGE in
  res) mode res; exit $? ;;
  cpl) mode cpl; exit $? ;;
  all) mode res || { echo "!!! resonant-only check failed: coupling not run"; exit 1; }
       mode cpl; exit $? ;;
esac
