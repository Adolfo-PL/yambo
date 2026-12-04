<!-- License-Identifier: GPL. Copyright (C) 2026 Adolfo Partida. Authors: Adolfo Partida, with AI assistance (Claude Code). -->

# Kernel prototypes

Python tests of kernel approximations, run outside Yambo on a dump of the BSE matrix and the pair
functions. They decide which approximation is worth coding in Fortran. Nothing here is used by the
production chain.

## How to run

1. Dump: a static-kernel export (`BSEChiOut= "nqs-res"`, `BSEmod= "resonant"`, 3D G, a new job name)
   with the environment variable `YAMBO_CHI_PROTO_DUMP=<file>` set. `K_Chi_export.F` then writes the
   transitions, pair functions, BSE matrix and its W part (16 N_t^2 bytes per matrix: 5v+5c on 24x24 is
   3.3 GB each, do not dump that without the memory for it).
2. `python3 proto_kernels.py <file> [window] [static] [swin] [poles] [wpoles]`

Each line of the output lists the lowest bright states as `E (gap - E, strength)`, the strength
relative to the lowest bright state of the reference BSE.

## Models

- `window`: W kept only where it matters. S = transitions with E_t < gap + D.
  - `bare`: W_SS only, the rest independent.
  - `diag`: also each W_tt of the rest (in its energy, as MDR does).
  - `cross`: also W between S and the rest; only W inside the rest, off the diagonal, is dropped.
- `static`: static two-point kernel, least-squares fit of W with weights ((E_t - w)/(gap - w))^-p.
  p = 0 is `nqs-res` (METHOD=c of `nqs_exact.sh`).
- `swin`: static two-point kernel fitted on S only, f = (v_S^+)^H W_SS v_S^+ / c.
- `poles`: the exact kernel f(w) = chi0^-1 - P^-1 on 7 in-plane G written as f(w0) plus rank-1 poles at
  the zeros of P, w0 = the lowest bright exciton. With C_n = sqrt(c/|mu_n'|) (D B)^H x_n (x_n the null
  vector of P at the zero wbar_n, mu_n' the slope of its eigenvalue), the kernel part of the Casida
  matrix is Kbg + sum_n C_n C_n^H / (w - wbar_n), and Casida is the static Hermitian eigenproblem
  [[E + X + Kbg, C], [C^H, wbar]]: one extra row per pole.
- `wpoles`: `poles` built from a window model instead of the full BSE.

## Results

Local test system, not the production one: monolayer WS2, 24x24, no SOC, DFT energies, TDA, 50 Ry,
slab cutoff, RIM-W, screening with 50 bands and a 3 Ry block (not converged), 1211 3D G. Bands 13-14
(576 transitions) unless noted. It reproduces the production behaviour: `nqs-res` residual 0.736 and
rank 161 (production: 0.73, 167); second bright peak at binding 0.291 eV with 0.34 of the A strength.

Reference BSE: 1s at 1.3376/1.3377 eV (binding 0.491 eV, strengths 1.00 + 5.28); second bright pair at
1.5373/1.5374 eV (binding 0.291 eV, strengths 0.25 + 1.88).

Window models (error of the energy; strength = sum of the pair over the BSE's):

| model | N_S | W elements | 1s error | 1s strength | 2nd peak error | 2nd peak strength |
| --- | --- | --- | --- | --- | --- | --- |
| bare, D = 0.75 eV | 38 | 0.4% | 4.8 meV | 74% | 4.5 meV | 69% |
| bare, D = 1.0 eV | 146 | 6.4% | 1.1 meV | 84% | 1.3 meV | 78% |
| cross, D = 0.2 eV | 14 | 4.8% | 8.5 meV | 81% | 9.2 meV | 77% |
| cross, D = 0.75 eV | 38 | 12.8% | 1.5 meV | 96% | 1.4 meV | 95% |
| cross, D = 1.0 eV | 146 | 44.3% | 0.4 meV | 98% | 0.4 meV | 96% |

With bands 13-15 (1152 transitions) the `cross` model at D = 0.75 eV has the same 38 transitions (6.5% of
the W elements): errors 2.1 and 1.8 meV, strengths 98% and 98%.

Pole form of the exact kernel (reference: the BSE with its exchange on the same 7 G; 1s at 1.3100 eV,
strengths 1.00 + 6.30; second pair at 1.5267 eV, 0.30 + 1.78):

| extra rows | 1s energy | 1s strength | 2nd peak error | 2nd peak strength |
| --- | --- | --- | --- | --- |
| 0 (kernel frozen at E_1s) | exact | 283% | no peak | - |
| 4 | exact | 102% | 5.5 meV | 119% |
| 8 | exact | 99% | 0.8 meV | 102% |

Window and poles together (`wpoles`, `cross` model at D = 0.75 eV, 8 extra rows), against the full BSE
with the same exchange: 1s 4.9 meV and 88%, second peak 8.6 meV and 84%. Against its own window model
the pole form has the 1s energy exact (strength 106%) and the second peak 5.4 meV off (110%).

What failed:

- `static` with weights: no stable setting. 5v+5c on 12x12 (3600 transitions; BSE binding 0.627 eV):
  p = 0 keeps 0.252 eV, mild weights 0.30-0.43 eV, stronger ones overbind (0.99, 1.19 eV and far worse).
  The pair functions span 16-22% of the 1s exciton there.
- `swin` used outside its window: |Kf| outside S is 1e4 to 1e7 times |W| and the spectrum collapses.
  Inside a window small enough for full rank (38 transitions, residual 0.00) it reproduces the `bare`
  window model without the rest: 1s binding 0.484 eV, second peak 0.286 eV, strengths 86% and 85%.
- A background linear in frequency for `poles`: the metric of the generalized eigenproblem is not
  positive in most cases.

Not tested: the coupled (non-TDA) BSE, GW energies, 5v+5c on 24x24, the production matrices.
