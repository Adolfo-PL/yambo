<!-- License-Identifier: GPL. Copyright (C) 2026 Adolfo Partida. Authors: Adolfo Partida, with AI assistance (Claude Code). -->

# Frequency-dependent Casida numerics

`BSKmod="CHI"` with `BSEChiDyn` solves the Casida response once per BSE
frequency with the kernel fxc(G,G';z) of a real-axis `ndb.Chi`
(`src/tddft/TDDFT_Chi_dynamic.F`, driven by `src/bse/K_Chi_dynamic.F`):

    Resp(w) = -Co B^T [z - H0 - Kf(z)]^-1 A
    Kf_xy(z) = c diag(sqrt f) V_x^H fxc(z) V_y diag(sqrt f)

H0 holds the KS transition energies and the static (exchange) kernel in
Yambo's BS_mat convention (coupling blocks carry the factor i), V_x are the
excitation (x=res) and de-excitation (x=cpl) vertices of the static CHI
projection, and A, B are the residual vectors of the diagonalization solver.

`test_dynamic.f90` checks:

1. the exact pair-space identity: with coupling, the response equals the head
   of [chi0^-1 - fxc]^-1 computed in G space from the same transitions, for an
   arbitrary complex, non-Hermitian fxc(z); in TDA, the block-diagonal version;
2. the static limit: for a Hermitian fxc that is real in real space, the
   projected blocks have the symmetries `K_stored_in_a_big_matrix` assumes, and
   the response equals the Lorentzian sums of `K_diago_response_functions`
   (TDA with its anti-resonant mirror, and coupling with left/right
   eigenvectors and their overlap);
3. error codes for inconsistent sizes;
4. a frequency loop run from OpenMP threads against the serial loop.
5. the `BSEChiOut= "exc"`/`"full"` chain (`TDDFT_Chi_pair_response`, `TDDFT_Chi_pair_bubble`,
   `TDDFT_Chi_kernel_from_response`): a BSE-like matrix with exchange and a W-like part, its
   G-resolved response chib, fxc = chi_ref^-1 - chib^-1 - vbar; Casida with the reference
   energies, the exchange and this fxc returns chib, for the QP and the KS reference. The
   whole-transition-space routines (`TDDFT_Chi_full_*`): with derived anti-resonant rows they are
   the pair routines; with explicit ones (finite q: own vertices, energies, f < 0) Casida with the
   exported kernel returns the BSE response, G-resolved.
6. `BSEChiOut= "nqs"`/`"nqs-res"` (`TDDFT_Chi_exchange_free_split`, `TDDFT_Chi_static_nq_kernel`), for derived and explicit
   anti-resonant rows: with more G than transitions the Casida matrix of the kernel is the
   W part of the BSE, the kernel is Hermitian and exchange + kernel gives the BSE response;
   with fewer G it is the projection S P H P S (reference with an explicit inverse) and the
   residual is reported; the resonant rows alone give the TDA BSE; error codes.
7. `BSEChiSolver= "diago"`: `TDDFT_Chi_spectral_setup` and `TDDFT_Chi_spectral_response` against
   `TDDFT_Chi_full_response` (the default "solve"), G-resolved, at z = 0 and on the real axis with a
   broadening: on a stable coupled matrix in yambo's storage (anti-resonant rows derived from the
   resonant ones, real +-E pairs) and on a general non-Hermitian matrix with complex eigenvalues and
   negative occupations. Error codes for sizes and for z on an eigenvalue. A control that must fail:
   the coupling block's factor i dropped.

Run with `python run_tests.py --fc gfortran` and, for the threaded loop,
`python run_tests.py --fc gfortran --openmp`. LAPACK and BLAS are linked with
`-llapack -lblas` unless `--lapack` says otherwise.
