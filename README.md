## Yambo
This is the distribution of the Yambo code.
Yambo doesn't stand for anything like "Yet Another Many-Body cOde", for instance.  Unless you really want it to. 

## yambo-fxc: what this version adds to Yambo 5.3
This is Yambo 5.3 (upstream tip b10d8db85) with the additions below. Without the new inputs,
optical (q=0) results are those of stock 5.3, and the BSE report (r- file) gets a few more lines.
BSE results at finite q change: the Lkind default and, with coupling, the anti-resonant block
(both below).

### Fixes to the BSE and RIM
- **BSE crash/NaN with gfortran 13 at -O3** (SEX kernel): `fill_indexes` declared an input as
  `intent(out)`. Same fix as upstream 81d6a687d.
- **Lkind per q** (as on the upstream development line): `"default"` is `bar` at q=1 and `full`
  at q/=1, and `"tilde"` runs.
- **Finite q with coupling:** the anti-resonant block is built explicitly. Deriving it from the
  resonant one is exact only at q=0 (3-7% off for monolayer hBN at q=(0,1/6,0)). At the optical q
  nothing changes.
- **Coulomb cutoff with MPI:** barriers around the `ndb.cutoff` write, so no task reads the file
  while it is being written.
- **RIM-W:** a GW and a BSE in the same job no longer fail on the second allocation.

### BSE report and ypp
- **BSE report:** the r- file lists the lowest excitation energies and their relative optical
  strengths, the lowest bright excitation (strength > 1%), the gap of the BSE window, and the
  binding energies. With partly filled bands it adds the interband gap and excitations.
- **ypp with a RIM BSE:** `RandQpts`/`RandGvec` are ypp inputs (use the values of the BSE report),
  so ypp can read an `ndb.BS_diago` built with RIM. The exciton amplitude run also writes the
  energies and strengths sorted (`o-*.exc_qpt1_E_sorted`, `_I_sorted`).

### Exchange-correlation kernel from the BSE
A BSE run can export the kernel fxc(G,G') that reproduces its response in TDDFT, and a TDDFT
(Casida) run can use it. New inputs, in the BSE input file:

| Input | Run | What it does |
|---|---|---|
| `BSEChiOut` | BSE (`BSKmod= "SEX"` or `"Hartree"`) | Writes `ndb.Chi`: `"exc"` exact kernel (QP reference bubble), `"full"` exact kernel (KS reference bubble), `"nqs"`/`"nqs-res"` static Nanoquanta kernel (coupled or TDA). Default `"none"`. |
| `BSEChiSolver` | BSE with `BSEChiOut` | BSE response by one solve per frequency (`"solve"`, default) or one diagonalization (`"diago"`). |
| `ChiRcondMin` | BSE with `BSEChiOut` | Smallest reciprocal condition number accepted for the inverted responses. |
| `BSKmod= "CHI"` | TDDFT/Casida | Projects the static kernel of `ndb.Chi` on the BSE transitions. Reads only a kernel exported with `BSEChiOut`. |
| `BSEChiDyn` | with `BSKmod= "CHI"` | Frequency-dependent fxc(w) from a real-axis `ndb.Chi`, one solve per BSE frequency. |
| `BSEGinplane` | both | Exchange and fxc on the in-plane G (G_z=0) only, for layers in the xy plane. |
| `BSENGfxc` | both | Number of G vectors of fxc (upstream input, used here). |

Requirements, checked at the start of the run:
- the export needs a coupled BSE (`BSEmod= "coupling"`; `"nqs-res"` also works in TDA), the
  exchange (`Lkind= "bar"` or `"full"`, not `"tilde"`) and `BSSmod= "d"`;
- `"full"` stops with QP corrections on partly filled bands (use `"exc"`);
- export, `BSKmod= "CHI"` and `BSEChiDyn` run on CPU only, with one MPI task: use OpenMP threads.

The static Nanoquanta kernel reproduces the W part of the BSE exactly only if `BSENGfxc` has at
least as many G vectors as there are transitions. The r- file reports the rank and the residual,
and gives a warning when the residual is large.

Unit tests of the numerics, standalone Fortran with LAPACK/BLAS (no Yambo build needed):
`tests/chi_dynamic` (`python run_tests.py --fc gfortran`, add `--openmp` for the threaded loop)
and `tests/chi_fxc_fourier` (`python run_tests.py --fc gfortran`). Each folder has a README.

## Installation
Quick installation instructions for the impatient:
`./configure [options]`
` make all`
"make" alone prints a list of acceptable targets. Binaries go in bin/.

## Want to know more?
For more information, see the Yambo [main web-site](https://www.yambo-code.eu/)
Yambo is also a flagship code of the MaX Centre of Excellence [MaX web-site](https://www.max-centre.eu)

For specific documentation visit the [educational web-site](https://www.yambo-code.eu/wiki/) and related subsections
* [Getting started](https://www.yambo-code.eu/wiki/index.php?title=Tutorials)
* [Download](https://www.yambo-code.eu/wiki/index.php?title=Download)
* [Install](https://www.yambo-code.eu/wiki/index.php?title=Installation)

For support please refer to the Yambo [forum web-site](https://www.yambo-code.eu/forum) 

## License
All the material included in this distribution is free software; you can redistribute it and/or modify it under the terms of the GNU General Public License as
published by the Free Software Foundation; either version 2 of the License, or (at your option) any later version.

These programs are distributed in the hope that they will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License  for more details (see COPYING file).

## AUTHORS
Please refer to the AUTHORS file

## Known Issues
Please refer to the ISSUES file
