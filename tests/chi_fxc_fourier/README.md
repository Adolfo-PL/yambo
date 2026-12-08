<!-- License-Identifier: GPL. Copyright (C) 2026 Adolfo Partida. Authors: Adolfo Partida, with AI assistance (Claude Code). -->

# `ndb.Chi` to transition-space kernel

`BSKmod="CHI"` reads the zero-frequency, unsymmetrized `FXC_Q_iq` of an `ndb.Chi`
exported from a BSE (`BSEChiOut`) and adds its projection to the exchange part of
Yambo's transition-space matrix (`TDDFT_Chi_pair_G`, called from `K_kernel`). The number
of G components resolved from `BSENGfxc` must equal the stored G-basis size, and the
stored G vectors and |q+G| must match the current run. The transition energies, the
occupations and the exchange must be those of the exporting BSE: QP energies for a kernel
exported with `"exc"`, `"nqs"` or `"nqs-res"` when that BSE had them, KS energies for `"full"`.

For a transition Fourier column `d_t(G)` built from Yambo's native density
vertex (including ultrasoft augmentation when present), the added matrix element is

    spin_occ / (cell_volume * Nk) * d_i^† fxc(q, 0) d_j .

This is the double real-space contraction with the inverse Fourier kernel

    f_q(r,r') = (1/cell_volume) sum_G,G'
                 exp(i(q+G)r) fxc_GG'(q,0) exp(-i(q+G')r') .

The production path uses Yambo's Fourier transition densities and contracts
the G coefficients without allocating an `Nr × Nr` array. The test below also
applies the inverse transform explicitly, one transition at a time, and checks
it against both reciprocal projection and direct double-grid quadrature.

For optical q=0, the transition-density head is built from Yambo's position
dipoles and the same numerical q0 vector used to export `ndb.Chi`. The
database records that vector; a BSE run with a different field direction or
normalization is rejected. Current limits: scalar or spinor states without spin
polarization, serial (MPI) CPU runs; matrix BSE solver. The static Casida takes the first
frequency, which must be exactly zero, and needs a Hermitian kernel there (`BSEChiDyn`, the
frequency-dependent solve, is covered by `tests/chi_dynamic`).

Run the isolated numerical check with `python run_tests.py --fc <gfortran>`.
It checks complex off-diagonal finite-q kernels at two frequencies.
