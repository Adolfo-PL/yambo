<!-- License-Identifier: GPL. Copyright (C) 2026 Adolfo Partida. Authors: Adolfo Partida, with AI assistance (Claude Code). -->

# Porting the published features to `main`

The plan for building `main`, and the context a new session needs to carry it out. Read `CLAUDE.md` first
(the working rules still apply: no model names, attribution lines, copyright headers, no pull request unless
the user asks, plans before code).

## Branches (December 2026)

| Branch / tag | What it is |
|---|---|
| `dev/adolfo` | All the work, experiments included (default branch). Day-to-day work continues here. |
| `main` | Upstream Yambo **5.3** (tip of upstream branch `5.3`, `b10d8db85b86986781c62e60d9fd593f04561020`, 9 Apr 2026, "Version 5.3.0, Revision 23936") plus only the published features, ported in three steps (below). Port 1 is in (`93057870c`). |
| `archive/numerics-reading`, `archive/numerics-reading-build`, `archive/kfnqp-keepocc` | Tags of retired branches (reading copies of the numerics; KfnQP_KeepOcc, doped BSE with QP energies). |
| `master`, `codex/greens-function-fxc`, `numerics-reading`, `numerics-reading-build`, `claude/wizardly-hamilton-avwxzl`, `claude/great-brahmagupta-nztd71` | To be deleted by the user once `main` is set up (all merged into `dev/adolfo` or archived as tags). |

Base commits:
- `dev/adolfo` was developed on upstream `19c12410fd9f70aee9bcab61221567433566510d` (7 Oct 2025, upstream
  development line, labelled "5.3.0, Revision 23959"). It is not on the upstream `5.3` branch.
- `main` starts at the upstream `5.3` branch tip `b10d8db85` (the 5.3.0 release plus its bug fixes). It
  differs from the dev base in 16 files; the only one the fork changes is `src/bse/K_kernel.F` (upstream frees
  the `tddft_wf` work arrays when `l_tddft_rsum`; about 23 lines). Diff the fork's changes against `19c12410f`
  (`git diff 19c12410f dev/adolfo -- <file>`) and apply them on `main`'s version of each file.
- Upstream 5.4 is not released yet (tag `5.4-beta`, 7 Mar 2026; branches `5.4` and `master`). The group may
  move `main` to 5.4 later; 25 of the fork's files are also changed upstream between `19c12410f` and
  upstream `master`, including `K_kernel.F`, `K_solvers.F`, `K_driver_init.F`, `INIT_load.F`, `mod_BS.F`.

## What goes into `main` (decided with the user)

Only what is needed to run the features like any other Yambo runlevel: Fortran, the unit tests of these
features, and the input reference. **No job scripts, no plotting or analysis scripts, no theory or Casida
docs** (those stay on dev; better versions will be written later).

### Port 1: fixes to Yambo's own behaviour (branch e.g. `port/fixes`)

**Done (8 Dec 2026):** `port/fixes` (`93057870c`, 7 commits on `b10d8db85`) fast-forwarded into `main`.
Differences from the table below: the two `K_diago_driver` call lines of `K_solvers.F` came with port 1
(new `Ken` argument); the finite-q coupling rule of `K_driver_init.F` (`83dbcc2a9`) was ported too, without
its `l_BS_ares_from_res=.TRUE.` reset line (see `doc/PARKED.md`, "Code"). Checked on WS2 48x48 (`bse.in`
of `inputs/exciton_wf`, optical q, resonant SEX, 1 task x 48 threads): lowest bright 1.336487 eV, gap
1.830521 eV, binding 0.494034 eV, as dev; `o-*.alpha_q1_diago_bse` identical to a stock `b10d8db85` build
(same configure line); no NaN; ypp reads the RIM database and writes `exc_qpt1_E_sorted`. Not exercised by
that run: finite q / Lkind, the `ndb.cutoff` barriers (MPI), the `RIM_W` free (GW and BSE in one job).
Builds: `~/yambo-fixes` (port 1) and `~/yambo-stock` (stock 5.3), worktrees of `~/yambo-cpu`.

| File | Change |
|---|---|
| `src/bse/K_correlation_collisions_std.F`, `..._dir.F` | `fill_indexes`: `j_k`, `j_p` are `intent(in)` (upstream 81d6a687d). As `intent(out)`, gfortran 13+ clobbers them before each call; likely cause of the -O3 SEX BSE crash/NaN. Not on the upstream 5.3 branch. |
| `src/bse/K_driver_init.F` (Lkind part only) | Lkind "default" is full at q>1, Lbar at q/=0 warns, "tilde" passes the check (upstream ecd4a9667, 1fceec807, d71faa3d3). The BSEChiOut part of this file belongs to port 2. |
| `src/coulomb/cutoff_driver.F` | `PP_wait` barriers around the write of `ndb.cutoff` (a slow task could read it while it is written). |
| `src/qp/QP_interpolate_W.F` | Free `RIM_W`, `RIM_W_E` left allocated by an earlier runlevel of the same job (GW then BSE). |
| `ypp/interface/INIT_load_ypp.F` | `RandQpts`, `RandGvec` inputs for ypp (they must match the BSE's `ndb.BS_diago`). |
| `ypp/excitons/excitons_driver.F` | `excitons_sort_and_report` also in amplitude mode (`l_sort.or.l_amplitude`). |
| `src/bse/K_diago_driver.F` | Report lines: lowest excitation energies, their strength, lowest bright excitation, lowest transition (gap), binding energies. Check whether any part depends on BSEChiOut; if so it moves to port 2. |

Origin: commit `96ee6484b` ("Port two upstream 5.4 BSE fixes; Lkind checks for the export") and the later
fixes; `git log 19c12410f..dev/adolfo -- <file>` gives each file's history.

### Port 2: kernel export and TDDFT with the exported kernel, with tests (branch e.g. `port/kernel-export`)

Features: `BSEChiOut` = `"exc"`, `"full"`, `"nqs"`, `"nqs-res"` (exact kernel from a BSE; static Nanoquanta
kernel, coupled or TDA; all q via `BSEQptR`), the `ndb.Chi` database (per-q fragments), `BSKmod= "CHI"`
(static Casida with the exported kernel), `BSEChiDyn` (frequency-dependent kernel), `BSEChiSolver`,
`BSENGfxc`, `BSEGinplane`.

Whole files: `src/io/io_Chi.F`, `src/modules/mod_Chi.F`, `src/tddft/TDDFT_Chi_Fourier.F`,
`src/bse/K_Chi_dynamic.F` (without the `K_Chi_Kdump` call), `src/Yio/io_fragment.F` and
`io_fragment_disconnect.F` (the `"Chi"` fragment case; not the `"W"` case).

Files with dev-only parts removed:
- `src/bse/K_Chi_export.F`: keep `exc`, `full`, `nqs`, `nqs-res`. **Remove** methods a and b (`nqsa-res`,
  `nqsg-res`: residuals 1e19-1e23 on the 24x24 test, never usable), `mdr` and `nq`, and the prototype dump
  (`YAMBO_CHI_PROTO_DUMP`).
- `src/tddft/TDDFT_Chi_dynamic.F`: remove the per-G and element-wise inverse routines used only by methods a
  and b (`TDDFT_Chi_perG_inverse`, `TDDFT_Chi_elementwise_inverse`), and the MDR routines
  (`TDDFT_Chi_mdr_response`, `TDDFT_Chi_kernel_mdr`, `TDDFT_Chi_first_order_kernel`). Keep
  `TDDFT_Chi_static_nq_kernel`, `TDDFT_Chi_static_nq_contract` (called by `static_nq_kernel`), and
  `TDDFT_Chi_exchange_free_split`: it sits with the MDR routines but `"nqs"`/`"nqs-res"` call it (its `"nq"`
  split); on `main` it loses the `mode` argument and the `"mdr"` branch. Keep also what the exact export and
  `BSEChiDyn` use, and `TDDFT_Chi_pair_response`/`TDDFT_Chi_pair_bubble` (no caller on `main` but the
  tests, which check the exact chain with them).
- `src/modules/mod_drivers.F`: the `l_chi_bs_fxc` line only (`BSKmod= "CHI"`; `INIT.F`, `K_driver_init.F`
  and `TDDFT_do_X_W_typs.F` need it). Not `l_Wpot`.
- `src/bse/K_kernel.F`, `K_solvers.F`, `K_driver_init.F` (BSEChiOut part), `K_dipoles.F`,
  `K_exchange_collisions.F` (`BSEGinplane`), `src/tddft/TDDFT_ALDA_eh_space_G_collisions_L.F` and `_R.F`
  (transition vertices), `TDDFT_do_X_W_typs.F`, `src/output/K_OUTPUT.F`, `X_OUTPUT_driver.F`,
  `src/modules/mod_BS.F`, `SET_defaults.F`, `src/interface/INIT.F`, `INIT_activate.F`, `INIT_load.F`,
  `src/bse/.objects`, `src/io/.objects`, `src/modules/.objects`, `src/tddft/.objects`: the export and Casida
  parts only. **Remove** the Green's-function, `ChiFxc` and `ndb.W` hooks (`l_Chi_fxc`, `Chi_KS_levels`,
  `l_Wpot`, `Chi_G_*` bubble fields used only by `Chi_fxc.F`/`Chi_G_bubble.F`), `BSEChiKoutW`/`BSEChiKoutB`
  and everything listed under "Stays on dev". `mod_Chi.F` and `io_Chi.F` carry fields for both the Green's-
  function route and the export (e.g. `Chi_G_mode` = `LEVELS` for the Green's-function route, `BSE-EXC`,
  `BSE-KS` for the export): keep the export modes, and check every remaining field is used.

Tests: `tests/chi_dynamic/` and `tests/chi_fxc_fourier/` (standalone Fortran, `run_tests.py`). Remove from
them any test of a removed routine (methods a/b, MDR). `tests/chi_green/` stays on dev.

### Port 3: BSEWWind and the input reference (branch e.g. `port/wwind`)

- `BSEWWind` (window model of W, merged from the theory branch in `10dd9c809`; feature commit `7dfb99bb7`):
  its parts of `src/bse/K_kernel.F`, `K_Transitions_setup.F` (`BS_E_min`), `src/modules/mod_BS.F`
  (`BS_W_window`, `BS_E_min`), `src/interface/INIT_load.F`, `INIT_activate.F`.
- `doc/yambo_input_reference.html`, trimmed to what `main` has: remove MDR, methods a/b, `BSEChiKoutW/B`,
  the Green's-function/`ChiFxc`/`ndb.W` route and any job script. Keep the cheat sheet, the BSE/GW/TDDFT
  variables, the kernel export, `CHI` Casida, `BSEChiDyn`, `BSEWWind` and the example workflow.

### Stays on dev only

- Green's-function / Dyson / `ndb.W` route: `src/modules/mod_Chi_Green.F`, `src/pol_function/Chi_G_bubble.F`,
  `Chi_fxc.F`, `W_potential.F`, `X_pre_setup.F` and `X_dielectric_matrix.F` (their ChiFxc hooks),
  `src/io/io_W.F`, `src/modules/mod_Wpot.F`, `src/qp/W_Sigma_check.F`, `QP_Green_Function.F`, `QP_driver.F`,
  `QP_ppa_cohsex.F`, `QP_newton.F`, `QP_descriptions.F`, `src/qp_control/QP_load_GFs.F`,
  `src/io/io_QP_and_GF.F`, `src/modules/mod_QP.F`, `src/interface/INIT_barriers.F`, the `-W` option in
  `driver/yambo.F`, `src/driver/options_yambo.c`, `src/interface/INIT_read_command_line.F`,
  `l_Wpot` in `src/modules/mod_drivers.F`; `tests/chi_green/`.
- `src/bse/K_Chi_cross_pairs.F` (method b), `src/bse/K_Chi_Kdump.F` (text dump of the Casida matrix, used to
  compare with Volodymyr's program; the user decided it stays on dev).
- Methods a and b, MDR, `nq`, the prototype dump; all of `sbin/chi_tools/` (job, analysis and plotting
  scripts, `proto/`, inputs); `doc/` except the input reference; `CLAUDE.md`.

## How each port is checked

1. Build on the cluster (UCF Stokes): modules as in `CLAUDE.md`, `make yambo && make ypp`. Confirm the binary
   is new and has the feature (`strings bin/yambo | grep -c <input variable>`). The cluster builds use
   nvfortran at Yambo's default `-O1 -gopt` (`config/m4/acx_fortran_flags.m4`; `[ FC ]` line of
   `config/report`); the -O3 miscompile of `doc/HANDOFF_code.md` was with gfortran 13, so the -O3 check
   applies only to gfortran builds. On the cluster, check the SEX BSE report for NaN (`grep -i -w nan`:
   a plain `grep -i nan` matches "resonant").
   A new tree builds its bundled libraries in the shell it is started from: load the modules and
   `hpcx_load` first (and `conda deactivate`). BLACS and ScaLAPACK built without `mpicc` fail silently
   (Yambo writes their stamps anyway) and the link fails later; then delete `lib/blacs/*.stamp lib/blacs/blacs`
   or `lib/scalapack/*.stamp lib/scalapack/scalapack-2.2.1` and run `make yambo` again. A missing download
   (seen with FFTW) is fixed by copying the tarball from `~/yambo-cpu/lib/archive/` and deleting the
   library's stamps and package folder in the same way.
2. Plain BSE on `main` = plain BSE on unmodified upstream 5.3 (`b10d8db85`), same input: identical report
   energies. This shows the port did not change Yambo.
3. Feature runs on the WS2 48x48 folder (`~/wse2ws2/WS2/1L/02_test/k_48x48/GW`, screening in `prod/w`, inputs
   from `sbin/chi_tools/inputs/exciton_wf/` of dev) must reproduce the dev results:

   | Run (dev job) | Dev result |
   |---|---|
   | BSE (`bse_wf.sh`) | lowest bright 1.336487 eV, binding 0.494034 eV (gap 1.830521 eV) |
   | Static Nanoquanta export (`nqs_wf.sh`, `nqs.in`) | 2304 transitions, 1211 G, rank 175; residual 0.853308; smallest kept singular value 0.111943E-5 |
   | Casida with it (`nqcas.in`) | lowest bright 1.378597 eV, binding 0.451925 eV (91.5%) |
   | Window BSE (`wwind_k.sh`) | 0.5 eV: 1s 1.3442 eV (98.4%); 0.75 eV: 1.3391 eV (99.5%); 1.0 eV: 1.3373 eV (99.8%) |

   Small differences can come only from the different upstream base (`K_kernel.F`); any difference has to be
   explained, not accepted. Use the dev job scripts with a `main` build (`YSRC` / the `yambo` in `PATH`).
4. Unit tests: `python3 tests/chi_dynamic/run_tests.py` and `tests/chi_fxc_fourier/run_tests.py` (gfortran),
   in the session or on the cluster.

## Practical notes

- Cloud sessions can push only to their own working branch (tags, other branches and GitHub API writes are
  refused). Start each port in a session whose working branch is the port branch (created from `main` by the
  user), and let the user create tags, rename or delete branches. The user's cluster checkout
  (`~/yambo-cpu`, branch `dev/adolfo`) pushes over SSH and fetches all branches.
- The export and the Casida with the exported kernel are MPI-serial (`K_Chi_export.F`, `K_kernel.F`: they stop
  on more than one MPI task); run them with 1 task x 48 OpenMP threads, as the dev job scripts do.
- Open research items (pole form, finite q, doping, SOC, trion code) are in `doc/PARKED.md` and are not part
  of the port.
