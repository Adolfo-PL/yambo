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
#SBATCH --job-name=wwind
#SBATCH --output=log/wwind.o%A
#SBATCH --error=log/wwind.e%A
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=ad531114@ucf.edu

# Window model of W (BSEWWind) against the full reference BSE of exact_kernel.sh.
#
# BSEWWind= D eV keeps W inside the window (transitions within D of the lowest one), between the window
# and the rest, and on the diagonal; W between two transitions outside the window is zero and is not
# computed (sbin/chi_tools/proto/README.md). This job reruns the reference BSE of exact_kernel.sh
# (prod/bse_ref.in: TDA, QP energies, RIM-W, the same MPI layout) once per D in WINDOWS, with that one
# line added, and compares each with the full reference:
#   - the 6 lowest excitations and their relative strengths (the [BSE] report lines),
#   - below the gap (minus 0.1 eV): the peaks of the broadened spectrum (A and the next bright peaks, shift
#     and height ratio) and max|dIm alpha|/max|Im alpha| (the continuum is not what the window aims at),
#   - the time of the W part (T_space CORR Osc., X T_space Kernel sum, X T_space Kernel; first MPI task)
#     and the wall time.
# -> prod/wwind.dat, one block per D; the inputs, outputs and reports are prod/ww<D>.* (0.75 -> ww0p75).
#
# Run from the production directory, after exact_kernel.sh STAGE=ref (it needs prod/bse_ref.in,
# its report and prod/w/ndb.em1s), with the same number of MPI tasks as that run:
#   cd WS2/k24 && sbatch ~/yambo-cpu/sbin/chi_tools/jobs/wwind.sh
#   WINDOWS="0.3 0.5" sbatch ~/yambo-cpu/sbin/chi_tools/jobs/wwind.sh
# A run already done is skipped, so a stopped job is resubmitted with the same command.
#
# FULL=1 also reruns the full reference in this job (prod/wwfull.*), so the times compare runs on the
# same node; otherwise the times of the reference are those of its own job.
# Not for doped SAVEs: there the window would start at a transition inside the partly filled band
# (the job stops if the reference report lists partly filled bands).

WINDOWS=${WINDOWS:-"0.5 0.75 1.0"}   # eV
FULL=${FULL:-0}
REF=${REF:-bse_ref}                  # job name of the reference BSE in prod/
YSRC=${YSRC:-$HOME/yambo-cpu}        # the fork's source
FORKCHECK=${FORKCHECK:-1}
RUNNER=${RUNNER:-""}

if type module >/dev/null 2>&1 && [ -n "$SLURM_JOB_ID" ]; then
  module purge
  module use "$HOME/modulefiles"
  module load cuda_hpc_sdk/24.5
  module load hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0
  module load yambo/5.3-cpu
  source "$NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh" && hpcx_load
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-${OMP_NUM_THREADS:-1}}
NP=${NP:-${SLURM_NTASKS:-1}}
YFLAGS=""
if [ "$NP" -gt 1 ]; then
  [ -n "$RUNNER" ] || RUNNER="srun -n $NP --cpus-per-task=$OMP_NUM_THREADS"
else
  yambo -h 2>&1 | grep -q nompi && YFLAGS=-nompi
fi
TOP="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$TOP"; mkdir -p log
P=$TOP/prod
OUT=$P/wwind.dat

# --- checks: everything before the first BSE ---
msg=""
command -v yambo >/dev/null || msg="$msg\n!!! yambo not found"
[ -f $P/$REF.in ] || msg="$msg\n!!! $P/$REF.in not found: run exact_kernel.sh STAGE=ref first (or set REF)"
RREF=$(ls $P/r-${REF}_* 2>/dev/null | head -1)
[ -n "$RREF" ] && grep -q "binding energy, gap - lowest bright" $RREF ||
  msg="$msg\n!!! no finished report of $REF in $P (r-${REF}_*): run exact_kernel.sh STAGE=ref first"
ls $P/w/ndb.em1s >/dev/null 2>&1 || msg="$msg\n!!! $P/w/ndb.em1s not found (static screening)"
[ -e $P/SAVE ] || msg="$msg\n!!! $P/SAVE not found"
if [ -f $P/$REF.in ]; then
  QPF=$(awk -F'"' '/^ *KfnQPdb/{print $2}' $P/$REF.in | awk '{print $3}')
  [ -z "$QPF" ] || [ -e "$P/$QPF" ] || msg="$msg\n!!! QP database $P/$QPF of $REF.in not found"
  grep -q '^ *BSEChiOut\|^ *BSKmod= *"CHI"' $P/$REF.in && msg="$msg\n!!! $REF.in is an export or Casida run, not a plain BSE"
  # every *_CPU product of the reference input must equal the tasks of this job
  while read -r key val; do
    n=$(python3 -c "import math; print(math.prod(int(x) for x in '$val'.split()))")
    [ "$n" = "$NP" ] || msg="$msg\n!!! $REF.in has $key \"$val\" ($n tasks), this job has $NP: use the same number of tasks"
  done < <(sed -n 's/^ *\([A-Za-z_]*_CPU\)= *"\([0-9 ]*\)".*/\1 \2/p' $P/$REF.in)
  grep -q '_CPU=' $P/$REF.in || [ "$NP" = 1 ] || msg="$msg\n!!! $REF.in has no MPI layout (serial run), this job has $NP tasks: NP=1 or sbatch --ntasks-per-node=1"
fi
[ -n "$RREF" ] && grep -qs "partly filled bands, first and last" $RREF &&
  msg="$msg\n!!! the reference has partly filled bands (doped): BSEWWind is not ready for doped runs"
for D in $WINDOWS; do
  python3 -c "import sys; sys.exit(not float('$D') > 0)" 2>/dev/null || msg="$msg\n!!! window '$D' is not a positive number (eV)"
done
if [ "$FORKCHECK" = 1 ] && command -v yambo >/dev/null; then
  grep -q "BSEWWind" $YSRC/src/interface/INIT_load.F 2>/dev/null ||
    msg="$msg\n!!! $YSRC has no BSEWWind: git pull there (branch with BSEWWind) and make yambo (FORKCHECK=0 skips this test)"
  grep -aq "BSEWWind" "$(command -v yambo)" ||
    msg="$msg\n!!! $(command -v yambo) does not know BSEWWind: make yambo in $YSRC"
fi
[ -z "$msg" ] || { printf "${msg#\\n}\n"; echo "!!! nothing was run"; exit 1; }

say () { echo "  $* ($(date +%H:%M))"; }
fresh () { rm -rf $P/$1 $P/o-$1.* $P/[rl]-$1_* $P/LOG/l-$1_*; }
done_ok () { ls $P/r-$1_* >/dev/null 2>&1 && grep -q "binding energy, gap - lowest bright" $P/r-$1_*; }
run () {     # job [window eV]: the reference input, BSEWWind line replaced
  local j=$1 D=$2
  if done_ok $j; then echo "=== $j done"; return 0; fi
  fresh $j
  grep -v '^ *BSEWWind' $P/$REF.in > $P/$j.in
  [ -n "$D" ] && echo "BSEWWind= $D eV" >> $P/$j.in
  local lab="full W"; [ -n "$D" ] && lab="BSEWWind $D eV"
  say "$j: $lab, $NP tasks x $OMP_NUM_THREADS threads"
  ( cd $P && $RUNNER yambo $YFLAGS -F $j.in -J "$j,w" > $j.out 2>&1 )
  done_ok $j && return 0
  echo "!!! $j failed: see prod/$j.out and prod/LOG/l-${j}_* (or prod/l-${j}_*)"
  grep -h "ERROR" $P/LOG/l-${j}_* $P/l-${j}_* 2>/dev/null | sort -u | head -5
  return 1
}
name () { echo ww$(echo $1 | tr . p); }

echo "=== wwind: $(basename $TOP), windows $WINDOWS eV, reference $REF, $NP tasks x $OMP_NUM_THREADS threads ($(date +%H:%M)) ==="
[ "$FULL" = 1 ] && { run wwfull || exit 1; }
for D in $WINDOWS; do run $(name $D) $D || exit 1; done

# --- comparison ---
JOBS="$REF"; [ "$FULL" = 1 ] && JOBS="$JOBS wwfull"
for D in $WINDOWS; do JOBS="$JOBS $(name $D)"; done
set -o pipefail
python3 - $P $REF $JOBS <<'EOF' | tee $OUT || { echo "!!! comparison failed"; exit 1; }
import sys, glob
P, ref, jobs = sys.argv[1], sys.argv[2], sys.argv[3:]
def rfile(j): return sorted(glob.glob(f"{P}/r-{j}_*"))[0]
def line(j, key):
    v = None
    for l in open(rfile(j)):
        if key in l: v = l
    return v
def nums(j, key):
    l = line(j, key)
    return [float(x) for x in l.rsplit(':', 1)[1].split()] if l else []
def timing(j, key):
    l = line(j, key)
    return l.split(':', 1)[1].split()[0] if l else '-'     # first task (the slowest one with MPI)
def wall(j):
    l = line(j, 'Timing   [Min/Max/Average]')
    return l.split(':', 1)[1].split('/')[1].strip() if l else '-'
def spectrum(j):
    f = sorted(glob.glob(f"{P}/o-{j}.alpha_q1_diago_bse"))
    if not f: return None
    rows = [list(map(float, l.split()[:2])) for l in open(f[0]) if l.strip() and not l.startswith('#')]
    return [r[0] for r in rows], [r[1] for r in rows]
def peaks(s):
    E, I = s; m = max(I)
    return [(E[i], I[i]) for i in range(1, len(I) - 1) if I[i] > I[i-1] and I[i] >= I[i+1] and I[i] > 0.05 * m]
gap = nums(ref, 'lowest transition energy of the window (gap)')[0]
def below(s): # the excitons: below the gap minus 0.1 eV (the continuum is not what the window model aims at)
    if not s: return None
    k = [i for i, e in enumerate(s[0]) if e < gap - 0.1]
    return [s[0][i] for i in k], [s[1][i] for i in k]
sr = below(spectrum(ref)); pr = peaks(sr) if sr else []
Er = nums(ref, 'lowest excitation energies'); Sr = nums(ref, 'their relative optical strength')
Ar = nums(ref, 'lowest bright excitation (strength')
print(f"# BSEWWind against the full reference BSE ({ref}); energies in eV, shifts in meV")
print(f"# reference: lowest excitations {' '.join(f'{e:.4f}' for e in Er)}")
print(f"#            relative strengths {' '.join(f'{s:.3g}' for s in Sr)}")
print(f"#            gap {gap:.4f}; spectrum peaks below gap - 0.1 eV (E, Im alpha) {'  '.join(f'{e:.3f} {h:.4g}' for e, h in pr[:4])}")
for j in jobs:
    w = line(j, 'BSEWWind: W inside the window')
    win = ' '.join(f'{x:.4f}' for x in nums(j, 'BSEWWind: W inside the window')) if w else 'full W'
    print(f"\n== {j}: {'lowest transition, top of the window ' + win if w else win}")
    E = nums(j, 'lowest excitation energies'); S = nums(j, 'their relative optical strength')
    A = nums(j, 'lowest bright excitation (strength')
    Eb = nums(j, 'binding energy, gap - lowest bright')
    print(f"   lowest bright {A[0]:.4f} eV, shift {1000*(A[0]-Ar[0]):+.1f} meV; binding {Eb[0]:.4f} eV")
    print(f"   6 lowest, shifts [meV]   {' '.join(f'{1000*(e-r):+.1f}' for e, r in zip(E, Er))}")
    print(f"   6 lowest, strengths      {' '.join(f'{s:.3g}' for s in S)}")
    s = below(spectrum(j))
    if s and sr and len(s[0]) == len(sr[0]):
        d = max(abs(a - b) for a, b in zip(s[1], sr[1])) / max(sr[1])
        p = peaks(s)
        print(f"   spectrum below gap - 0.1 eV: max|dIm|/max|Im| {d:.3g}; peaks (shift meV, height ratio) " +
              '  '.join(f'{1000*(e-er):+.1f} {h/hr:.3f}' for (e, h), (er, hr) in zip(p[:4], pr[:4])) +
              ('' if len(p) == len(pr) else f"  ({len(p)} peaks, reference {len(pr)})"))
    else:
        print("   spectrum: not comparable (missing or different grid)")
    print(f"   time: CORR Osc. {timing(j, 'T_space CORR Osc.')}, kernel sum {timing(j, 'X T_space Kernel sum')}, "
          f"X T_space Kernel {timing(j, ' X T_space Kernel :')}, RIM-W {timing(j, ' RIM-W :')}, wall {wall(j)}")
EOF
echo "=== wwind done ($(date +%H:%M)): $OUT"
