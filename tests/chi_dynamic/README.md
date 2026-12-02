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
5. the Marini-Del Sole-Rubio kernel (`BSEChiOut= "mdr"`): exact for a diagonal W,
   second-order error in the off-diagonal W, and Casida with it returns its P.
6. `BSEChiOut= "nq"` and `"mdr"` through the routines `K_Chi_export` calls
   (`TDDFT_Chi_exchange_free_split`, `TDDFT_Chi_first_order_kernel`), on a coupled BSE
   matrix assembled with the rules of `K_stored_in_a_big_matrix`, for anti-resonant rows
   derived from the resonant ones and for explicit ones, with the exchange on a G subset and
   an imaginary Coulomb factor on one +-G pair. Against references built term by term from
   the W blocks: the split (W-part diagonal, Koff, Ed of both modes), the "nq" kernel
   chi0^-1 T2 chi0^-1 with
   T2(G,G') = c sum_AB s_A v(G,A) W_AB s_B conj(v(G',B))/((E_A - z)(E_B - z)), and the "mdr"
   kernel with Ed = E + W_AA. Without a W diagonal the two modes give the same kernel; with
   it the "mdr" kernel fails the "nq" comparison; the exact kernel of the BSE with eps W
   differs from the "nq" one at second order in eps. The remaining lines of `K_Chi_export`
   (frequency loop, G set, I/O) are not covered.
8. `BSEChiOut= "nqs"`/`"nqs-res"` (`TDDFT_Chi_static_nq_kernel`), for derived and explicit
   anti-resonant rows: with more G than transitions the Casida matrix of the kernel is the
   W part of the BSE, the kernel is Hermitian and exchange + kernel gives the BSE response;
   with fewer G it is the projection S P H P S (reference with an explicit inverse) and the
   residual is reported; the resonant rows alone give the TDA BSE; error codes.
9. `BSEChiOut= "nqsg-res"` (`TDDFT_Chi_perG_inverse`, `TDDFT_Chi_static_nq_contract`): the per-G
   inverse is the entry Y(ic(t), iv(t)) of each X(:,:,G)^-1 (one band each and two bands each,
   against zgetri per G); with no cross-k pairs (diagonal X) it is 1/v element by element; the
   reported ||vp v - 1||; the contraction gives Kf = S P^H H P S with P = vp v and its residual,
   and with the pseudo-inverse of a full-rank v it is the "nqs" kernel; error codes for a
   singular X(:,:,G) and an index outside X. Mutations (indices of the inverse swapped, no
   conjugate in the contraction, identity not subtracted in the deviation) each fail 1 to 23
   checks. The cross-k pair functions themselves (`K_Chi_cross_pairs`, wavefunctions and FFT)
   are not covered here: on a material, K_Chi_export compares their k1 = k2 entries with the
   Chi vertices and stops above 1e-5.
7. `BSEChiSolver= "diago"`: `TDDFT_Chi_spectral_setup` and `TDDFT_Chi_spectral_response` against
   `TDDFT_Chi_full_response` (the default "solve"), G-resolved, at z = 0 and on the real axis with a
   broadening: on a stable coupled matrix in yambo's storage (anti-resonant rows derived from the
   resonant ones, real +-E pairs) and on a general non-Hermitian matrix with complex eigenvalues and
   negative occupations. Error codes for sizes and for z on an eigenvalue. A control that must fail:
   the coupling block's factor i dropped.

Run with `python run_tests.py --fc gfortran` and, for the threaded loop,
`python run_tests.py --fc gfortran --openmp`. LAPACK and BLAS are linked with
`-llapack -lblas` unless `--lapack` says otherwise.

The end-to-end validation on bulk silicon is described in
`doc/greens_function_fxc.md`.
