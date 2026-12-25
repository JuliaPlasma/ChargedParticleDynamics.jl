# Known issues

### K1 · The per-file warning counter separates nothing.

- **location:** `test/helpers/quiet_solver_warnings.jl`
- **evidence:** Each test file includes `test/helpers/quiet_solver_warnings.jl` into its own
  `@safetestset` module, so each has its own `COUNTS`. The `Dict` keyed by file, `CURRENT`,
  `current_test_file!` and the `<startup>` key therefore separate nothing: `current_test_file!`
  follows `quiet_solver_warnings!()` directly in every file. The two `@test` lines in each file's
  footer, `all(iszero, values(suppressed_warning_counts()))` and `suppressed_warning_count() == 0`,
  are the same statement for non-negative counts. In `quiet_solver_warnings!`,
  `logger isa QuietLogger && return logger` is covered by the `while` loop after it. The 15-line
  footer is copied into 9 files; one helper such as `assert_solver_quiet()` with one `Ref{Int}`
  counter and one `@test` would remove about 115 lines. See the footer of
  `test/ChargedParticle3d.jl`.
- **kind:** dead code
- **found:** 2026-09-26

### K2 · `TODO.md` names the old test paths.

- **location:** `TODO.md:25`
- **evidence:** `TODO.md:25, 153, 355, 381, 423, 445` name `runtests.jl` asserting per file and the
  old paths `test/*_tests.jl` and `test/quiet_solver_warnings.jl`.
  `grep -rn '_tests\.jl\|runtests' TODO.md`.
- **kind:** docs
- **found:** 2026-09-26

### K3 · Parts of the 4D guiding centre model are not reached by the tests.

- **location:** `src/guiding_center_4d/guiding_center_4d_common.jl`
- **evidence:** These mutants survive the test suite: `dH[4] → dH[5]` and
  `Ω[4, 4] = 0 → error("mutant")` in `src/guiding_center_4d/guiding_center_4d_common.jl`
  (`GuidingCenter4d.jl`); `vcat(ics.X, -ics.u)` in `src/utils/initial_conditions.jl` and
  `1.1 * μ * dBdx₁` (`integration/model_agreement.jl`); `dHdx₄ = 2 * u` (`integration/structure.jl`).
  So `dH` and `ω(Ω, t, q::FieldPoint)` of the 4D model, used by `guiding_center_4d_λ`, are not
  reached. Also a Hamiltonian mutant `μ * B(t, q)` → `2μ * B(t, q)` in
  `src/pauli_particle_3d/pauli_particle_3d.jl` survives `integration/model_agreement.jl`. Each
  mutant, applied alone to `src/`, leaves the test file named after it passing.
- **kind:** missing test
- **found:** 2026-09-26, in the test suite before and after its reorganisation into `core` and
  `slow`

### K4 · Eight comments in `src/` name test files by paths that do not exist.

- **location:** `src/guiding_center_3d/guiding_center_3d_compact.jl:66`
- **evidence:** `grep -rn '_tests\.jl' src` lists
  `src/guiding_center_3d/guiding_center_3d_compact.jl:66`,
  `src/guiding_center_3d/guiding_center_3d_canonical.jl:345`,
  `src/guiding_center_3d/tokamak_medium_cartesian.jl:21`,
  `src/guiding_center_3d/tokamak_small_cartesian.jl:19`,
  `src/guiding_center_3d/tokamak_small_cylindrical.jl:21`,
  `src/guiding_center_3d/tokamak_small_toroidal.jl:21`, `src/gyro_kinetics_4d/gc_common.jl:247` and
  `src/gyro_kinetics_4d/gc_tokamak_small_toroidal.jl:41`. They name `test/structure_tests.jl`,
  `test/guiding_center_3d_tests.jl` and `test/gyro_kinetics_4d_tests.jl`, which are
  `test/integration/structure.jl`, `test/GuidingCenter3d.jl` and `test/GyroKinetics4d.jl`.
- **kind:** docs
- **found:** 2026-09-26

### K7 · `integration/model_agreement.jl` does not finish on Julia 1.14.0-beta1 and on nightly.

- **location:** `test/integration/model_agreement.jl`
- **evidence:** the CI jobs that run the whole suite stop at the 2 h limit after
  `Pauli particle 3D`, with no output from "Model agreement" in between. Julia pre: on
  1.14.0-alpha2 (`main`, job 125935516940, 2026-11-03) "Model agreement" passes, 279 tests in
  52.7 s; on 1.14.0-beta1 (#62, job 132086057883) the last line is `Pauli particle 3D | 36 36 55.9s`
  at 18:46:44, then "The operation was canceled." at 20:35:02. Nightly: on 1.15.0-DEV.420 (`main`,
  job 125935517025) the last line is `Pauli particle 3D` at 13:37:38, then the cancel at 15:18:09;
  #62's nightly job 132086057903 stops the same way. The test file is unchanged between the runs.
  The pre and nightly jobs are no required checks. Whether the Julia version or a dependency
  version causes the hang is not checked.
- **kind:** upstream
- **found:** #62

### K10 · The printed conclusions of six studies and their sections of `docs/src/findings.md` are not compared with their output on GeometricIntegrators 0.21.

- **location:** `scripts/`
- **evidence:** Every script in `scripts/` runs to its end on GeometricIntegrators 0.21.1 with
  GeometricSolvers 0.1.8 (2026-12-13, aarch64, Julia 1.13.5). Of the studies, only
  `study_solver_tolerances.jl` and `study_guiding_center_3d_conditioning.jl` had their printed
  text and their sections of `docs/src/findings.md` rewritten from the new output.
  `study_gyrokinetic_rescaling.jl`, `study_invariant_conservation.jl`, `study_model_agreement.jl`,
  `study_poincare_invariants.jl`, `study_toroidal_momentum.jl` and `study_volume_preservation.jl`
  print conclusions that were measured under SimpleSolvers. Two runs
  warn where no such warning is recorded: `study_invariant_conservation.jl` reaches the cap of 100
  iterations on at least four steps from step 293 of one run, at residual norms of 4.6e-15 to
  2.5e-14 where it warns, and at step 957 of another, at 1.8e-14; `guiding_center_3d_constraint.jl`
  reaches the cap of 50 at step 542 at a residual norm of 0.045. `integrate` warns at the failures 1,
  2, 4, 8, … of a run, so a run can cap on more steps than it names. `study_poincare_invariants.jl`
  ends with exit status 0, but writes 388 MB to stderr: 2,000,000 warnings "Hermite Extrapolation:
  p's history[1] and history[2] are identical!", 30 MAXITERS warnings and 2 STALLED warnings.
- **kind:** not verified
- **found:** 2026-12-13

### K11 · A projected method that is given a solver option but no `f_reltol` solves its projection step only to the relative tolerance `√eps`.

- **location:** `docs/src/examples/iter_cylindrical.md` `vsol = integrate(vode, SymmetricProjection(VPRKLobattoIIIAIIIB(2)); options...)`
- **evidence:** `ProjectionIntegrator` of GeometricIntegrators 0.21.2 passes
  `isempty(options) ? default_options(projectionmethod, problem) : options` to its solver
  (`src/projections/projection.jl:80`), where `GeometricIntegrator` merges the options into the
  defaults. The defaults `f_reltol = 0` and `min_iterations = 1` are then lost, and GeometricSolvers'
  `√eps` and `0` apply. The relative error of the invariants of the 4D guiding centre with
  `SymmetricProjection(VPRKGauss(2))`, `f_abstol = 1E-12` and `max_iterations = 50`, at the settings
  of `test/integration/poincare_invariants.jl` (2026-12-25, aarch64):

  | equilibrium | invariant | `f_reltol` not given | `f_reltol = 0` |
  |:--|:--|--:|--:|
  | `TokamakMediumCylindrical` | loop | 2.2e-9 | 9.0e-13 |
  | `TokamakMediumCylindrical` | surface | 3.1e-9 | 4.8e-13 |
  | `TokamakSmallCartesian` | loop | 1.6e-6 | 2.9e-10 |
  | `TokamakSmallCartesian` | surface | 9.9e-7 | 4.1e-11 |

  `test/integration/poincare_invariants.jl` and `scripts/study_poincare_invariants.jl` give
  `f_reltol = 0`. The three projected runs of `docs/src/examples/iter_cylindrical.md` and those of
  `test/GuidingCenter4d.jl` do not; the effect on them is not measured. For the projection step, two
  texts are therefore wrong: `docs/src/audit.md` `Caller options are merged into that default` and
  `test/GuidingCenter4d.jl` `floor and why`, which says that `f_reltol` is left at its default.
- **kind:** upstream
- **found:** 2026-12-25
