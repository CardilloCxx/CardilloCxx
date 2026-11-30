# ffclib export: one-step problems as fclib HDF5 files with compliance

User docs (usage, convention table, validation): `docs/chapters/using_the_engine/ffclib_export.rst`.
Format, reader/writer, error measures, solvers: the **ffclib library** (GitHub
`FlexibleFrictionalContactLibrary/ffclib`, `FORMAT.md`; C++17, Eigen + HDF5; currently checked out as
`/home/jonas/Desktop/CardilloCxx/cfcbench`, its own repository with its own `.claude/`). Problems are collected in
`FlexibleFrictionalContactLibrary/ffclib-library` (`Global/CardilloCxx/<scene>/`, Git LFS; local clone
`/home/jonas/Desktop/CardilloCxx/ffclib-library`, its `scripts/export_cardillocxx.sh` runs the export).

CardilloCxx code (only with `-DCARDILLO_WITH_FFCLIB=ON`): `src/cardillo/io/ffclib/` — `ffclib_capture`
(assembler → `ffclib::Record`: problem, solution, warm start as guess 1, `math_info`) and `ffclib_exporter`
(`integration::StepObserver`: keeps the `ffclib.max_exports` steps with the most solver iterations, replacing the
easiest kept file by a harder step; title/description, `<prefix>_<step>.hdf5`, `manifest.csv` with the
engine's final check); namespace `cardillo::io::ffclib_export`. `cmake/Ffclib.cmake` uses
an installed `find_package(ffclib)` or fetches it from GitHub (local checkout:
`-DFETCHCONTENT_SOURCE_DIR_FFCLIB=<path>`), with its tests, examples and conic solvers off.
Test: `tests/test_ffclib_export.cpp`.

## Where the problem comes from (inventory)

- `M`: `DynamicsAssembler::MDiag()` (diagonal, principal axes); `f = M u_n + h (f_ext + f_gyr(u_n))`
  (`balanceRhs()`, identical to `ConeProgramAssembler::q`). Implicit gyroscopy is rejected by the exporter.
- Contacts: `W()` rows (frictionless contacts first, one row; then (N, T1, T2)); `contactVVec()` = χ,
  `restitutionVec()`; `w = χ + e ⊙ γ⁻`, `γ⁻ = W u_n + χ`. The conic backends' frozen convexified shift `μ‖γ⁻_T‖` is
  not exported (ffclib has no shift; its convexified law is the unshifted one).
- Bilateral rows: `Wg()`/`Wgamma()` (fixed pattern, explicit zeros pruned on export), `b` = `springBias()`,
  `damperBias()`, `C = diag(Cdiag·springComplianceScale, Adiag·damperComplianceScale)` with only the nonzero
  entries (`/fclib_global/C`, absent if all rows are perfect).
- Hook: `integration::StepObserver` (`IntegrationBase::setStepObserver`, `PhysicsEngine::setStepObserver`),
  called after `updateStateDependentTerms` and after the solve/final check, before `writeVelocityToSystem`.

## Format history and findings

- cfc 0.1 (aux velocities in the fclib group) → cfc 0.2 (`C`, shift, `/cfc` metadata, `*.cfc.h5`) → ffclib
  (fclib + `C` only, `.hdf5`; user decision 2026-11-19: producer knowledge does not belong in the files).
- The engine's natural map (max(|x_N|, ‖x_T‖), at the stored v) and ffclib's Coulomb error (Euclidean norm, at
  v = M⁻¹(f + Hr + Gλ)) differ by at most √2 plus the balance error; the test checks exactly that.
- Domino/slinky findings (residual scale, IPM accuracy, SCS) are in ffclib's `.claude/docs/findings.md`.
