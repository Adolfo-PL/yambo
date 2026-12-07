# CLAUDE.md

Yambo 5.3.0 fork (`Adolfo-PL/yambo`) that builds the exact TDDFT kernel f_xc = χ₀⁻¹ − P⁻¹ from GW/BSE,
so that TDDFT (Casida) reproduces the BSE. Physics goal: excitons, and later trions, in n-doped monolayer
WS2 (also WSe2). The advisor's TDDFT trion code will consume these kernels.

## Read first

- `doc/HANDOFF_code.md`: theory in one page, the code map, and the working rules of the Fortran work.
- `doc/greens_function_fxc.md`: the full reference (GW → G → χ → f_xc).
- `doc/casida_solvers.md`: the Casida solvers' equations mapped to code lines.
- `doc/NUMERICS_PROVENANCE.md`: where every numerical piece comes from, and every source file of the fork.
- `doc/casida_comparison.md`: our Casida solver vs Volodymyr's k-space program, with the math.
- `doc/HANDOFF_doped_occupations.md`: the open doped-occupations problem.

Fork code: `src/bse/K_Chi_*.F`, `src/tddft/TDDFT_Chi_dynamic.F`, `src/modules/mod_Chi.F`, `src/io/io_Chi.F`.
Analysis scripts: `sbin/chi_tools/*.py`. Cluster job scripts: `sbin/chi_tools/jobs/*.sh` (the main
chain is `exact_kernel.sh`, with `STAGE=` options; GW: `gw_converge.sh`, `gw_run.sh`).

## Git

- Branches: `dev/adolfo` holds all the work (experiments included); `main` holds only the published features
  (kernel export, TDDFT with the exported kernel, BSEWWind, their tests and the input reference), built on
  upstream Yambo and fed from `dev/adolfo` by one pull request per feature. Old branches are kept as
  `archive/*` tags.
- Work and push only on `dev/adolfo`: `git push -u origin dev/adolfo`,
  retrying network failures after 2, 4, 8 and 16 s. If the push is rejected as divergent (another session
  pushes to the same branch), `git pull --no-rebase --no-edit` and push again.
- No pull requests unless the user asks.
- No model names or identifiers in commits, code or documents.
- End commit messages with the attribution lines the session's system reminder gives.
- Run `rm -rf sbin/chi_tools/__pycache__ sbin/chi_tools/jobs/__pycache__` before every commit; never commit them.

## Code rules

- New source files carry `Copyright (C) 2026 Adolfo Partida` and
  `Authors: Adolfo Partida, with AI assistance (Claude Code)`. Upstream files keep their own authors.
- Fortran: match the surrounding Yambo style (the `!` spacer lines, `ONLY:` lists, short comments).
- Never modify Volodymyr's program (`eigenvalues_SPN.f90`, outside this repo). Changed versions are
  separate copies; the comparison is made by converting our data to his input (`ktt_to_kq.py`).
- Every SBATCH script header includes
  ```
  #SBATCH --mail-type=ALL,TIME_LIMIT_80
  #SBATCH --mail-user=ad531114@ucf.edu
  ```
- Cluster time is expensive: job scripts must check their inputs and fail fast before the expensive step.
- Plotting scripts are written for the user to edit by hand: a SETTINGS block at the top (title, axis range,
  output name) and one plain line per curve (file, column, label, colour, line style, width; a `#` in front
  leaves it out), then a short plotting loop. No command-line options, file searching or branching logic
  (see `sbin/chi_tools/plot_tddft_kernels.py`). Analysis tools that job scripts call keep their arguments;
  their figures go in a separate script of this kind that reads the tool's .dat file.

## Cluster (UCF Stokes)

- The fork lives at `~/yambo-cpu` there; modules `cuda_hpc_sdk/24.5`, `hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0`,
  `yambo/5.3-cpu`, then `hpcx_load` (see `jobs/gw_run.sh`).
- Typical node: 24 MPI tasks × 2 OpenMP threads, 150G, partition `normal`. In Yambo inputs every
  `*_CPU` product must equal the total number of MPI tasks.
- Pseudopotentials: from Nov 2026 new runs use PseudoDojo NC **scalar-relativistic v0.5** PBE (`nc-sr-05_pbe_standard`;
  W 5s5p5d6s, S 3s3p: 13 occupied bands). The earlier WS2 production (GW, BSE, kernels) used PseudoDojo NC
  **fully relativistic v0.4** (`nc-fr-04`, SOC off; identical in the standard and stringent sets): its K gap is
  ~12 meV larger (1.832 vs 1.820 eV PBE at a = 3.1842 A). SR files cannot do SOC: SOC runs need FR files.
  Both: 100/400 Ry, slab cutoff, RIM-W, PPA.
  Bands are numbered from 1 with the VBM at 13 (20 with SG15, whose W includes 4f).

## Working with the user

- PhD student, new to this formalism. Explain plainly, with the math when asked.
- Back claims with sources (a Yambo source line, a paper); do not guess. Be exact: the user corrects
  overstatements.
- When the user asks for a file, send the file.
- Two sessions share this branch: one handles cluster runs, results and explanations; the other the theory,
  Fortran, tests and new features. Pull before editing.
