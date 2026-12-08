# Handoff: the "runs, results and explanations" chat

Written 2026-12-08, to restart this work in a new project. It covers everything this chat did with
Adolfo since the fork started: the physics, the results, the scripts, what is open, and how Adolfo
likes to work. The theory and the Fortran are documented in the repository (list in section 2); this
file points to them and adds what lives only in the conversation.

---

## 0. Who, what, and how to work together

- **Adolfo Partida**, PhD student at UCF, new to this formalism. Advisor's group: Ignacio (postdoc,
  comparisons with exciting), Volodymyr (TDDFT trion code, k-space Casida program), the PI.
- **Goal:** build the exact TDDFT kernel f_xc = χ₀⁻¹ − P⁻¹ from GW/BSE (Yambo 5.3.0 fork), so that TDDFT
  (Casida) reproduces the BSE. Physics target: excitons, then trions, in n-doped monolayer WS2 (also
  WSe2); now starting the **WS2/WSe2 heterobilayer**. The advisor's trion code will consume the kernels.
- **Two chats share the repository.** This one: cluster runs, job scripts, analysis/plot scripts,
  results, explanations. The other ("technical chat"): theory, Fortran, tests, new features. Pull before
  editing; anything in `src/` is normally the technical chat's.
- **Working style Adolfo wants:**
  - Plain, simplified explanations; the math when asked ("show me the equations"). Define every symbol.
  - Back claims with a source (Yambo source file:line, a paper, the QE manual). Be exact; Adolfo
    corrects overstatements, and several of my claims had to be retracted (section 9).
  - When a file is asked for, send the file. When told "don't update the repo, just give me the code",
    give paste-able code only.
  - Give concrete, copy-paste commands with real paths, never `<placeholders>` (Adolfo once typed
    `<prod>` and `<i>` literally).
  - Plotting scripts in the SETTINGS style (section 6). Adolfo edits them by hand.
  - Short answers to short questions.
- **Repository rules** are in `CLAUDE.md` (copyright header, Fortran style, SBATCH mail lines, fail-fast
  job scripts, no model names, `rm -rf sbin/chi_tools/__pycache__ sbin/chi_tools/jobs/__pycache__`
  before every commit, never modify Volodymyr's `eigenvalues_SPN.f90`).
- **Git status at handoff:** the old working branch `claude/nbd-file-generation-path-yidcr2` no longer
  exists on GitHub; all its commits (including the last ones, `28a2165` and `e93f372`) are in
  `dev/adolfo`. Ask Adolfo which branch to push to before the first push (CLAUDE.md still names the old
  branch). Other remote branches: `main`, `numerics-reading`, `numerics-reading-build`,
  `port/kernel-export`.

---

## 1. Cluster (UCF Stokes) essentials

- Fork at `~/yambo-cpu`; scripts called as `~/yambo-cpu/sbin/chi_tools/...`.
- Modules: `cuda_hpc_sdk/24.5`, `hdf5/hdf5-1.14.3-cuda_hpc_sdk_24.5.0`, `yambo/5.3-cpu`, then
  `source $NVHPC_ROOT/comm_libs/12.4/hpcx/latest/hpcx-init.sh && hpcx_load` (see `jobs/gw_run.sh`).
- Typical node: 48 cores; jobs use 24 MPI × 2 OpenMP, 150G, partition `normal`. Every `*_CPU` product
  in a Yambo input must equal the total MPI tasks. Large GW: 4 nodes, `--exclusive`, 96 tasks
  (e.g. `SE_CPU= "1 32 3"`).
- **Login node pitfalls:** `yambo` there may be a conda 5.2.3; the MPI build hangs on login nodes. Use
  the module with `-nompi`, or a compute node, to generate inputs (`yambo -nompi -F x.in -gw0 p ...`).
- `ypp` must come from the fork build (`~/yambo-cpu/bin/ypp`); it was not in PATH at first.
- `p2y` on large SAVEs: `jobs/p2y.sh` (serial, `-nompi`, HDF5 locking off), submitted from inside the
  QE `.save` folder: `DEST=/path/to/k48 sbatch --time=48:00:00 --mem=120G ~/yambo-cpu/sbin/chi_tools/jobs/p2y.sh`.
- Adolfo shares results as tarballs (`tar czf x.tgz files`; works on the Mac too).

---

## 2. Documents in the repository (read these first in the new project)

| file | what |
|---|---|
| `CLAUDE.md` | rules, cluster, pseudopotentials, plotting style |
| `doc/HANDOFF_code.md` | theory in one page, code map, Fortran working rules |
| `doc/greens_function_fxc.md` | full reference GW → G → χ → f_xc, the kernel modes (exc, full, nq, mdr, nqs...) |
| `doc/casida_solvers.md` | Casida solver equations mapped to code lines |
| `doc/casida_comparison.md` | our Casida solver vs Volodymyr's k-space program, with the math (written in this chat) |
| `doc/NUMERICS_PROVENANCE.md` | where each numerical piece comes from; every fork source file |
| `doc/HANDOFF_doped_occupations.md` | the open doped-occupations problem (written in this chat) |
| `doc/PARKED.md`, `doc/PORTING.md` | parked ideas; porting notes (technical chat) |

Also a private guide page made in this chat: "Exact Kernel Workflow",
https://claude.ai/artifact/Aa9N6pED6MRTr6Sm8y3dLW (all `exact_kernel.sh` stages, options and example lines).

---

## 3. Physics in brief (what Adolfo has had explained)

- **Exact kernel:** f_xc(ω) = χ₀⁻¹(ω) − P⁻¹(ω), with χ₀ the QP bubble and P the coupled BSE response
  without the long-range exchange (in-plane G, 2 Ry = 7 G). Production mode `BSEChiOut= "exc"`.
  With the full f_xc(ω) the Casida/Dyson spectrum equals the BSE (verified, deviation 0.00%).
- **Static (frozen) kernel:** f_xc frozen at one ω = z gives the exact exciton energy only at z = E_A,
  and its peak weight is too large by 1/(1 − dλ/dω) ≈ 5 (WS2 slope dλ/dω ≈ −4). f_xc(0) binds only
  a fraction (the "static share", 7–19% depending on the G basis; not converged, see section 5).
  Adolfo understands that the trion code can only take a static kernel, hence the question of what the
  frozen kernel is worth.
- **Casida matrix:** M = [[A, B], [−B*, −A*]], 2304 × 2304 for WS2 (1152 transitions = 576 k × 1 v × 2 c).
  A = diag(E) + X^rr + F^rr (resonant), B coupling, −A* anti-resonant. TDA = A only. X = Hartree/local
  fields (v̄), F = f_xc projected onto transitions. Eigenvalues in ± pairs; eigenvectors X (excitation)
  and Y (de-excitation). Coupled oscillator strengths use the metric X†X − Y†Y = 1; coupled A is brighter
  than TDA (TDA peak 0.57 of coupled).
- **BSE:** H = ΔE + X − W (static W = ε⁻¹v, RPA). RPA response: χ = χ₀ + χ₀ v χ.
- **TDDFT kernels in Yambo:** ALDA (`FxcMode R-def`) ≈ IP for this system (peak 3.119 eV, ~7%
  difference); LRC (−α/q²) is weak per unit α and acts only at α ~ 10⁴ (section 5).
- **Spectra:** Yambo `o-*.alpha_*` give Im α, the 2D polarizability in bohr: α = (L/4π)(ε − 1), L = cell
  height (written with the slab cutoff). Emission = ω⁴ × absorption × occupation.
- **GW (G₀W₀@PBE):** Newton linearized solver, E = ε + Z[Σ(ε) − V_xc], Z = [1 − dΣ/dω]⁻¹ by finite
  differences (2 steps, 0.1 eV); not iterative, not Z = 1 (Z ≈ 0.77). Frequency treatments: PPA
  (ω = 0 and i·27.2 eV), MPA (n poles from 2n complex frequencies), real axis (`ETStpsXd` frequencies).
  RIM: random-point average of v in small-q cells; RIM-W: the same for W (2D, slab cutoff). BG
  terminator (Bruneval–Gonze PRB 78, 085125) corrects for missing empty bands, PPA only in 5.3.
  What each method supports in this build: PPA — RIM-W yes, BG yes; MPA — RIM-W yes (`QP_mpa.F`),
  BG no; real axis — neither (`W_potential.F:102`).
- **QP databases:** `GfnQPdb` (QP energies into G), `XfnQPdb` (into χ), `KfnQPdb` (into the BSE).
- **NLCC:** Yambo recomputes V_xc from the density (`XCo_local.F`) and includes the pseudopotential's
  core correction only with `UseNLCC` (`XC_nlcc_setup.F`, default off); the GGA gradient part of NLCC is
  not implemented (warning in `el_density_and_current.F:109`). Σx uses the cutoff Coulomb
  (`scatter_Gamp` via `bare_qpg`); V_xc has no Coulomb term, so no cutoff. Fixing NLCC needs no new
  GW: ΔE_QP = −Z ΔV_xc (V_xc per state is `lXC=` in the r-file).
- **Doping:** QE `tot_charge` < 0 adds electrons (into the layer); the compensating jellium is spread
  over the whole cell including vacuum. 2D density n = N/A, A = (√3/2)a². At high doping a vacuum NFE
  state drops below the CB (Brumme et al. PRB 89, 245406); the fix is `gate` + `block` (+ `dipfield`):
  `gate`, `tefield`, `dipfield` in &CONTROL; `zgate`, `block*`, `edir`, `emaxpos`, `eopreg`, `eamp` in &SYSTEM.

---

## 4. Systems, pseudopotentials, geometry

- **WS2 monolayer, new setup (from Nov 2026):** a = 3.1842 Å, c = 20 Å, PseudoDojo NC
  **scalar-relativistic v0.5** PBE standard, 100/400 Ry, 13 occupied bands (VBM = band 13).
  Cell volume 1185.12 bohr³, area 8.781 Å². Positions (crystal):
  ```
  W 1/3 2/3 0.16222832230 ; S 2/3 1/3 0.08366340410 ; S 2/3 1/3 0.24079375650
  CELL_PARAMETERS angstrom: (1.59211033085590, ∓2.75761469855897, 0), c = 20.00000081803333
  ```
- **Earlier production (GW, BSE, kernels, doping):** a = 3.1765 Å (old cell, S–S 3.1495 Å), PseudoDojo
  NC **fully relativistic v0.4** with SOC off. Its K gap is ~12 meV larger than SR.
- SR files cannot do SOC; SOC needs FR files. SG15: W includes 4f (VBM = band 20); SG15 FR files only
  run with SOC (`noncolin`, `lspinorb`).
- k-grids must be multiples of 3 to contain K (|K| = 2/3 in 2π/alat).

---

## 5. Results (numbers to keep)

### DFT gaps, WS2, a = 3.1842, 15×15 (eV)

| pseudopotential | W 4f | SOC | direct (K) | indirect (K→Q) |
|---|---|---|---|---|
| PseudoDojo SR v0.5 | core | off | 1.8204 | 2.0480 |
| PseudoDojo FR v0.4 | core | off | 1.8320 | 2.0493 |
| SG15 SR | valence | off | 1.8316 | 2.0579 |
| SG15 FR | valence | on | 1.5744 | 1.6870 |
| exciting (Ignacio) | all-electron | off | 1.7948 | 2.0147 |

The earlier 70 meV DFT difference with exciting came from Adolfo using the old cell (3.1765).

### GW, WS2

- **18×18 GW (new setup) vs exciting:** K direct 2.817 vs 2.828 eV. Q relative to K: +0.077 (Yambo)
  vs −0.099 (exciting; indirect 2.728). DFT bands agree (Q−K 0.204 vs 0.221). The Q-valley difference is
  not explained by PPA (real axis pushes Q up, not down).
- **9×9 frequency tests (old cell, 400 bands, 12 Ry response, 40 Ry Σx, QP bands 7–20):**

  | run | method | RIM-W | terminator | direct K | indirect K→Q |
  |---|---|---|---|---|---|
  | DFT | – | – | – | 1.8189 | 2.0982 |
  | gw | PPA | yes | BG | 2.9318 | 3.0979 |
  | ppa_nt | PPA | yes | none | 2.9622 | 3.0971 |
  | mpa | MPA (16 freq, 8 poles) | yes | none | 3.4561 | 3.5614 |
  | ppa_nr | PPA | no | none | 3.6836 | 3.8100 |
  | ra | real axis (100 freq, 0.1 eV) | no | none | 3.6092 | 3.7868 |

  Differences (direct/indirect, meV): real axis − PPA −74/−23 (believable); BG −30/+1; RIM-W −722/−713
  (large because 9×9 is coarse); **MPA − PPA +494/+464: suspicious** (MPA lands between PPA with and
  without RIM-W, as if it got only part of RIM-W). Test pending: `mpa_nr` (MPA without RIM-W). LaTeX
  tables of these were given in Adolfo's document style (threeparttable, `\codeB`, `$\bk$`, "T" for the
  CB valley). Correction scheme: E_g ≈ E_g(PPA production) + Δ(method − PPA at cheap settings).
- Input fixes needed for MPA/RA: `DmRngeXm 0.1|2.72` (Damping 0 error), `X_and_IO_nCPU_LinAlg_INV=16`
  for RA ("too many clocks", nclockx = 200), `NGsBlkX* 12 Ry` not RL, `EXXRLvcs 40 Ry` not every G,
  `GTermKind "none"` (BG only acts in PPA, `QP_driver.F:208`).

### BSE and exact kernel, WS2 production (old setup, no SOC)

- Parameters: BSE 24×24×1 (61 IBZ / 576 BZ k); transitions 13 → 14, 15; coupled; static W from 100
  bands, ε⁻¹ on 299 G, first 111 G used (3 Ry); exchange 299 G (6 Ry) in the reference BSE, 7 in-plane G
  (2 Ry) in the export/spectra; GW 12×12 (19 IBZ q), 400 bands + BG, response 863 G (12 Ry), Σx 4997 G
  (40 Ry); QP bands 7–20 interpolated to 24×24; broadening 0.03 eV; q → 0 in-plane.
  (These were sent to the PI for a Nanoquanta-kernel comparison.)
- **A exciton 2.3774 eV, QP gap 2.9238 eV, binding 0.547 eV.**
- Frozen kernel at z = 2.3795: TDA 2.5785 (ours = Volodymyr's exactly), coupled 2.3689, BSE 2.3774.
- Static share of the binding vs kernel basis: 7.4 → 11.8 → 13.1 → 18.6% (2/5/6–8/10 Ry): **not
  converged**; the abstract's "7% static" must be fixed; extend the basis scan (up to 20 Ry, watch rcond).
- `casida_spectra.py`: χ₀ matches Yambo IP to 0.1%; full-ω f_xc vs BSE 0.00%. DFT χ₀ shifted by
  +1.07 eV matches the QP χ₀ near the onset.
- **TDDFT comparison (QP energies):** ALDA ≈ IP (3.119 eV). LRC α scan:

  | α | A peak (eV) | height (bohr) |
  |---|---|---|
  | 3 | 2.924 | ~5 (no effect) |
  | 14 403 | 2.899 | |
  | 22 898 | 2.739 | |
  | 30 000 | 2.409 | 380 (BSE ~50) |
  | 40 000 | 1.680 | 624 |
  | 50 000, 70 000 | collapsed | 2–5 |

  LRC can match the A energy (α ≈ 3×10⁴) but with ~7× the strength and close to the instability.
  Adolfo's figure "our exact kernel looks like the LR kernel": the frozen exact kernel and the tuned LRC
  both overweight the peak.

### WSe2 monolayer (old setup)

- GW convergence: EXX 140 Ry, 400 bands + BG, block 8–12 Ry; QP gap 2.5185 (1/N extrapolation 2.5154).
- BSE: A 2.0582, Eb 0.4603; export Eb 0.4880; static share 0.0398 (8.2%). All 61 q exact (0.03 meV).
  Lowest exciton at q13, 1.9234 eV: a K–Q (momentum-indirect) exciton (|q13| = 0.582 vs |K| = 0.668 bohr⁻¹).

### Doped WS2 (old setup, jellium)

| doping (e/cell) | n (cm⁻², new cell) | interband gap | A | Eb |
|---|---|---|---|---|
| 0.01 | 1.139e13 | 2.6720 | 2.5009 | 0.171 |
| 0.05 | 5.694e13 | 2.6445 | 2.4353 | 0.209 |
| 0.1 | 1.139e14 | 2.1847 | 2.1590 | 0.026 |
| 0.2 | 2.278e14 | dropped (vacuum NFE state; gate scf did not converge) | | |

At 0.05 the K transition is dropped because Yambo refills occupations with QP energies: the open
problem in `doc/HANDOFF_doped_occupations.md` (technical chat).

### Casida solver comparison (ours vs Volodymyr)

- His program: TDA, ZHEEV; "dipole" d_n = Σ|U|²w = 1/N (equal weights, verified to 5e-14); absorption
  Σ d/((ω − W)² + 0.01); emission 4π|ω⁴A/(e^{(ω−W₁)/T} − 1)| × 0.8/1600, T = 0.01 eV; grid 0.02 eV.
- With Yambo dipoles in a **separate modified copy** of his program (Adolfo has it:
  `eigenvalues_SPN_dipoles.f90`; reads `dipoles.dat`, dipole(I) = |Σ_J conj(adip(J)) A(J,I)|², width
  0.0009, grid 0.005 eV) his absorption equals ours (`ktt_casida.py --tda`) to 2e-7.
- Converter: `ktt_to_kq.py` (energy_all, kpoints.dat, F_kq_LR.dat, dipoles.dat; `--fold`, `--no-x`).
  The `--fold` run (coupled folded into TDA form) was skipped by Adolfo.
- Ignacio's comparison document: issues flagged (his χ^{G1} route = QP bubble only, gap opening, no
  excitons; lattice; unconverged GW; pseudopotentials NC not PAW; W on 24×24; PPA, static W; Yambo χ⁰
  formula errors; missing SOC row). Adolfo edits it himself.

---

## 6. Scripts made in this chat (`sbin/chi_tools/`)

**Plotting style rule (Adolfo's request, in CLAUDE.md):** a SETTINGS block at the top (title, axis
range, output name), one plain line per curve `(file, column, label, colour, style, width)` with `#` to
leave it out, then a short loop. No argparse, file searching or branching. Model:
`plot_tddft_kernels.py`.

| script | purpose |
|---|---|
| `jobs/exact_kernel.sh` | main chain; `STAGE=` gw, bse_ref, export, static, spectra, tddft, summary...; doped mode (DOPED, WTOP, XA, EBMAX, ETAS, LABEL); `STAGE=tddft`: ALDA (`ALDA_MODE`), LRC (`LRC_NG`, α values), RPA, with QP (`XfnQPdb`) or DFT energies; `GWDIR` reuses a finished GW (`$GWDIR/prod_gw/gw/ndb.QP` + `o-gw.qp`) |
| `jobs/gw_run.sh` | plain GW job: `IN=x.in JOB=x sbatch gw_run.sh` |
| `jobs/gw_converge.sh` | GW convergence scans (`W=mpa` option), summary/plots |
| `jobs/p2y.sh` | p2y for large SAVEs |
| `qp_gaps.py` | KS/QP gaps from `o-*.qp` or pw.x output (`--vb`, `--k`, `--q`); K = smallest KS direct gap, Q = lowest CB away from K; checks |K| = 2/3 |
| `casida_spectra.py` | χ₀, χ, f_xc(0), f_xc(E_A), full ω, KS spectra; `.dat` columns w, BSE, chi0, chi, fxc0, fxcA, dyn, ks |
| `ktt_casida.py`, `ktt_to_kq.py`, `sc_scan.py`, `xq_summary.py` | Casida solver, converter to Volodymyr's input, scans, summaries |
| `plot_tddft_kernels.py` | BSE vs exact f_xc vs ALDA vs RPA vs LRC (SETTINGS style) |
| `plot_casida_compare.py` | 2×2 panels: ours vs Volodymyr (fixed and original), absorption/emission |
| `plot_bands.py` | ypp `bands_interpolated` + exciting `BAND*.OUT`, shifted to mid-gap (Yambo DFT −0.067823, Yambo GW 0.000240, exciting GW −0.004892, exciting PBE 0) |

Not committed: Adolfo's local edits to `plot_tddft_kernels.py` (DFT_GAP, NORMALIZE, tlr30000 line).

**ypp band structure:** heredoc input with explicit coordinates (ypp's lattice labels are wrong);
path Γ (0,0) – M (0.5,0) – K (1/3,1/3) – Γ; TICKS Γ 0, M 0.6029, K 0.9509, Γ 1.6470.

---

## 7. Open work and what Adolfo will send

**Results expected from Adolfo:**
1. `mpa_nr` (MPA without RIM-W), and `mpa_nr_8`/`mpa_nr_24` if run. If it lands ~75 meV below
   `ppa_nr` (near RA 3.61), MPA itself is fine and the problem is MPA + RIM-W; otherwise check the MPA
   setup (sampling, damping 0.1 eV).
2. **NLCC / exchange test for Ignacio:** exchange-only runs (`yambo -hf`, 12×12, `QPkrange 1|19|13|14|`)
   as now, with `UseNLCC`, and with `EXXRLvcs` 40/80/140 Ry. Compare `[Hartree-Fock] Direct Gap` and
   `lXC=` per state; correction ΔE_QP = −Z ΔV_xc. Ignacio found the Yambo–exciting difference is in
   the exchange part (Σx − V_xc), not the correlation.
3. `tlr3_ks` (LRC with DFT energies) for the kernel plot.

**In progress on Adolfo's side:**
- New 24×24 (now 48×48) BSE SAVE with the new setup (SR v0.5, a = 3.1842): nscf with `nbnd ≈ 120`
  (not 1100), `p2y.sh`, then the BSE on the 18×18 GW via `GWDIR` and `prod_gw` links.
- Reply to Ignacio on the QP solver (Newton, linearized, Z ≈ 0.77) and NLCC.

**Optional, offered:**
- Refine LRC α near 3.1–3.2 × 10⁴; YMAX setting in `plot_tddft_kernels.py`.
- Rewrite the remaining plot scripts in SETTINGS style (casida_spectra figures, xq_summary,
  plot_exact_kernel, plot_summary, jobs/plot_kernels.py, plots inside gw_converge/bse_converge/w_doping);
  ask which figures Adolfo uses first.
- Extend the static-share basis scan (abstract fix); SOC BSE for WS2 and WSe2.
- The Casida-LRC rewrite of `exact_kernel.sh` (an unfinished stash) was lost when the container reset;
  redo only if wanted.

**For the technical chat:** the last review of its commits (e2a55ea..e93f372: the static Nanoquanta
modes `nqs`, `nqs-res`, `nqsg-res`, `nqsa-res`; binned retarded PPA self-energy; RIM-W fix in
`QP_driver.F`; optical q = 0 DYSON bubble) found three minor issues, all fixed in `K_Chi_export.F`
(commits 28a2165, e93f372; not compiled): a failed static export now stops with an error; the one-probe
head check also checks the phase; the NQSG G = 0 rcond is printed correctly.

---

## 8. New work: WS2/WSe2 heterobilayer (just started)

**Decisions so far (Adolfo):** heterobilayer (one layer of each); **no SOC first, SR v0.5**; lattice
constant and stacking **not decided**: to be chosen from tests.

**Plan proposed (DFT only, cheap):**
1. **Monolayers at each candidate a:** 3.184 (WS2), average (~3.233), WSe2's own (check: experimental
   ~3.28, PBE ~3.32 with these files). WS2 and WSe2 each, relax internal z only. Record VBM/CBM at K vs
   the vacuum level, the K gap, and whether the gap stays direct (compression can move the CBM to Q or
   the VBM to Γ). The interlayer exciton involves the WSe2 VB at K (hole) and the WS2 CB at K
   (electron): choose the a that disturbs those two edges least vs the unstrained layers.
2. **Bilayer, six high-symmetry stackings:** R-type AA, AB, BA (0°) and H-type AA′, AB′, A′B (60°), at
   the chosen a (or all three if close). Relax the interlayer distance with `vdw_corr='dft-d3'`
   (PBE alone barely binds). Output: energy ranking (for Adolfo and the advisor to choose), metal–metal
   distance (~6.1–6.5 Å), type-II alignment and interlayer K gap.
3. Asymmetric slab: dipole correction (`tefield`/`dipfield`, `edir=3`, dipole in the vacuum).
   Without SOC the alignment is qualitative (SOC moves the K valence bands by ~0.2 eV).

**Waiting on Adolfo for:** the WS2 monolayer `scf.in` at 3.1842 (cutoffs, vacuum, k-grid) and a WSe2
one if any; the Se SR v0.5 PseudoDojo file (check `z_valence` in its header: 6 or 16 electrons, which
sets the band count: 26 or 36 occupied bands for the bilayer). Then: write step-1 and step-2 inputs, one
job script for both, and a small script that tabulates gaps, offsets and energies. Later: GW/BSE on the
chosen bilayer (larger cell in z and twice the atoms: budget accordingly).

---

## 9. Corrections I made along the way (so they are not repeated)

- MPA **does** use RIM-W in this build (`QP_mpa.F`), contrary to my first statement.
- Yambo LRC is weak, not "does nothing": it acts at α ~ 10⁴.
- The SG15 FR W file is not broken (a benign quirk across 49 files); SG15 FR only runs with SOC.
- Exciting's DFT row was not mislabelled: its indirect gap is K→Q.
- WSe2 q13 is not K: it is a K–Q exciton.
- The static share is basis-dependent (7–19%), not a robust 7%.
- `-rim_cut` is not a yambo option: use `-r`. QE `gate` is in &CONTROL, not &SYSTEM.
- The exact-head LRC α of 10⁴ was meaningless with the slab cutoff: guard 0 < α < 10 added.
- Old symlink `gwqp` broke when Adolfo renamed 1L_SOC → 1L (ALDA/LRC silently used DFT energies):
  `exact_kernel.sh` now checks for "I/O problems in reading QP database".
