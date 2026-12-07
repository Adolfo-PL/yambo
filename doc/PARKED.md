<!-- License-Identifier: GPL. Copyright (C) 2026 Adolfo Partida. Authors: Adolfo Partida, with AI assistance (Claude Code). -->

# Parked items

Ideas and checks set aside on purpose, to come back to. Each line says what, why, and what exists.

## Kernels

- **Exact kernel from a window BSE, then the pole form** (pinned Dec 2026). The kernel export with
  `BSEWWind` (e.g. 0.75 eV) gives the exact kernel of the window BSE: 99.5% of the 1s binding and the 2s
  kept on WS2 48x48, W part about 7x cheaper. The pole form built from it would combine cost (window) and
  accuracy (poles). Consistency of window BSE -> `exc` -> Casida with fxc(w) checked to 2e-5 on the
  theory branch's test system. Not yet run: an `exc` export on 48x48 at all (coupled BSE, 4608 rows,
  one solve per frequency). First step: q = 0 export with and without the window, plus the Casida check.
- **Pole form: next steps** (result, WS2 48x48, q = 0, TDA, DFT energies, Python prototype on the
  exported BSE matrix: f_xc on 19 in-plane G with 16 poles, the exchange v on all 1211 G, background
  frequency self-consistent, reproduces the full BSE's 1s within 0.7 meV and the 2s and next two bright
  states within 3 meV; `proto_spectra.py --ngp=19 --npoles=16,32 --xfull --w0sc`). Found on the way: the
  exchange needs hundreds of 3D G (1s: -31 meV with 21 G, -6 with 181, -0.8 with 609; `--g3d`), more than
  an exact kernel can hold (rank 175), hence v on all G and f_xc on few G; f_xc on 7 G leaves the 1s
  15 meV high, 13 G 2.5 meV, 19 G 0.7 meV; 31 G needs 32 poles and turns erratic. Open:
  - finite q (the trion code needs f_xc(q)), and QP energies (`k_48x48/QP`);
  - above about 1.8 eV the pole form leaves the BSE (the poles describe the bound excitons);
  - an export of the pole form in Yambo (f_bg plus the poles per q) instead of the Python prototype;
  - poles built from a window BSE (item above).
- **Static Nanoquanta: closed** (Dec 2026, WS2 48x48, `proto_kernels.py static`). Share of each BSE
  bright state inside the row space of the pair densities (rank 175 of 2304), the only part a static
  two-point kernel acts on: 1s 0.83, 2s 0.10, the next two 0.08 and 0.07. The rest of the 2s feels no
  attraction and stays at the gap: no static two-point kernel can make it. Energy-weighted fits (weights
  ((E_t - w)/(gap - w))^-p) tune the 1s (w = 0, p = 4: 1.3367 eV vs 1.3365) but put a false bright state
  at 1.786 eV (height 0.47, the 2s has 0.15); w = E_1s overbinds; w near the gap breaks down (states at
  -21 to -1558 eV). Nothing left to try in this direction; the pole form replaces it.
- **Kernel export with MPI.** `K_Chi_export.F` stops on more than one MPI task: it needs the whole BSE
  matrix and all pair functions on one task. Possible via `K_stored_in_a_big_matrix` plus a reduction of
  the vertices; for now q ranges are split over one-node jobs (`nqs_allq.sh`, `J=`).
- **Window model with several windows** (around the transitions of each target exciton). Counted on
  WS2 48x48: the 2 eV excitons are made of about 900 transitions 0.75-1.2 eV above the gap, so a second
  window brings back about two thirds of W: little saving. Only worth it for sparse transition regions.

## Code

- **`l_BS_ares_from_res` reset in `K_driver_init.F` (found Dec 2026, from reading the code, not run).**
  Commit `83dbcc2a9` added `l_BS_ares_from_res=.TRUE.` at the start of the "Is ARES derivable from RES?"
  block (`src/bse/K_driver_init.F:202`). `K_driver` calls `K_driver_init` once with `"init"` (q = 1) and
  then once per q with `"loop-init"` (`src/bse/K_driver.F:60`, `:137`). The `"loop-init"` calls return at
  line 229, before the SLEPc block, where SLEPc with `BSS_slepc_matrix_format= "shell"` and coupling sets
  `l_BS_ares_from_res=.FALSE.` (unless `ImposeSymm`) and `BSS_slepc_double_grp` (lines 318-326). Stock
  5.3 keeps that `.FALSE.` through the q loop (no reset; `main` `K_driver_init.F:143-160`, `:254`). With
  the reset, each `"loop-init"` call sets it back to `.TRUE.`, so that case gets `BS_n_eh_spaces=1`
  instead of 2 while `BSS_slepc_double_grp` stays `.FALSE.`. Affects only SLEPc shell runs with coupling
  (the fork's runs use `BSSmod= "d"`). The reset is not needed by the finite-q rule (q only increases in
  the loop). `port/fixes` (commit `285ffcdae`) ports the finite-q rule without the reset line; to do on
  dev: delete line 202 and check one coupled SLEPc shell BSE at q = 1 against stock 5.3.

## Calculations

- **QP extras on WS2 48x48** (`k_48x48/QP`, GW 18x18 interpolated): BSE done (1s 2.3404 eV, binding
  0.488 eV) and static Nanoquanta (90.6%). Window table, prototypes and k-space profiles not collected.
- **MDR (METHOD=m) summary** of `nqs_exact.sh` (24x24, N-0/BSE): submitted long ago, never reviewed.
- **Reviewer findings on MDR** (cost of the export, doped gap, basis dependence, CUT=0 file): deferred.

## Physics decisions (with the group)

- **Doped occupations:** DFT vs QP-refilled filling in the doped BSE, the 0.05/0.1 e/cell anomaly
  (`doc/HANDOFF_doped_occupations.md`); metallic screening of W at small q; static Nanoquanta with
  Pauli-blocked transitions; `BSEWWind` anchor for doped bands.
- **SOC for WSe2** (bright/dark ordering, doping into spin-split bands): FR pseudopotentials needed.
