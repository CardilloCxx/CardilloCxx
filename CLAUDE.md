# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

CardilloCxx is a C++20 nonsmooth multibody engine: rigid bodies, point masses, Cosserat rods (beams) and
soft bodies with frictional contact, integrated by a Moreau-θ time-stepping scheme with several
solver backends. Topic notes with more detail live in `.claude/docs/`:

- `.claude/docs/time-integration.md` – position-level force law, sign conventions, drivers, joints
- `.claude/docs/collision.md` – Coal fork, contact patches, beam hulls, mesh frames, surface velocity
- `.claude/docs/known-issues.md` – open problems that are known and need not be re-investigated
- `.claude/docs/ffclib-export.md` – ffclib export of one-step problems (fclib + compliance), conventions, findings
- `.claude/docs/schur-gauss-seidel.md` – Schur Gauss-Seidel solver: design decisions, tests, coloring plan, benchmarks

## Commands

```bash
cmake -S . -B build                       # RelWithDebInfo, -march=native, examples+tests ON, conic backends OFF
cmake -S . -B build -DCARDILLO_WITH_CLARABEL=ON -DCARDILLO_WITH_QOCO=ON -DCARDILLO_WITH_CONICXX=ON -DCARDILLO_WITH_SCS=ON  # + _MOSEK
cmake --build build -j$(nproc)            # library, all scene executables, tests
cmake --build build --target chain        # a single scene (target names: examples/CMakeLists.txt)
cd build && OMP_NUM_THREADS=1 ctest       # all tests; single test: ctest -R test_torsional_oscillator
OMP_NUM_THREADS=1 build/tests/test_position_level  # tests are plain executables, run them directly for output
cd docs && uv run make html               # Sphinx + Doxygen docs
```

- Run tests and scenes with **one OpenMP thread**: `OMP_NUM_THREADS=1`, and `condensed.num_threads=1`
  in scene configs (a value > 0 there calls `omp_set_num_threads` and overrides the environment; MOSEK:
  `mosek.num_threads=1`). The machine is shared with other runs; multithreaded runs oversubscribe it,
  OpenMP barriers then stall (sweeps 1000× slower), results take forever and timings mean nothing.
  `.claude/scripts/run_scenes.sh` sets all three.
- Console output: `solver.verbosity` (0 progress bar, 1 one line per step with iterations, solve time and
  the final check, 2 solver setup and iteration logs, 3 the conic libraries' own output).
- Run scenes **from the repository root** (mesh paths like `res/meshes/...` are relative to the cwd):
  `OMP_NUM_THREADS=1 build/examples/<target> examples/scenes/<dir>/scene.config`.
- Short runs: copy the config and append overrides; a key given later wins, e.g.
  `printf "\nsim.T=0.05\noutput.interval_steps=0\n" >> copy.config`. `.claude/scripts/run_scenes.sh`
  automates this for several scenes (see the `scene-smoke` skill). Full scenes can take minutes to hours.
- Coal is fetched by FetchContent from a fork (see `.claude/docs/collision.md`). In extra worktrees,
  reuse an existing checkout with `-DFETCHCONTENT_SOURCE_DIR_COAL=<path to coal-src>`.
- Library sources and headers live in `src/cardillo/`; everyone (also examples and tests) includes them as
  `<cardillo/...>`. The library is installable (`cmake --install`, `find_package(cardillo)`,
  target `cardillo::cardillo`) and usable as a subproject; build files: `CMakeLists.txt` (options),
  `cmake/Dependencies.cmake`, `cmake/ConicBackends.cmake`, `cmake/Install.cmake`.
- `-DCARDILLO_WITH_FFCLIB=ON` builds the export of one-step problems as ffclib files (fclib's HDF5 format plus
  the compliance `/fclib_global/C`; `src/cardillo/io/ffclib/`, `ffclib.*` config keys, `tests/test_ffclib_export`).
  Format, reader and error measures are the ffclib library (Eigen + HDF5): installed
  (`find_package(ffclib)`) or fetched from GitHub; local checkout: `-DFETCHCONTENT_SOURCE_DIR_FFCLIB=<path>`.
- The conic backends (`src/cardillo/physics/solver/conic/<backend>/`) are optional: `CARDILLO_WITH_CLARABEL`,
  `_QOCO`, `_CONICXX`, `_SCS`, `_MOSEK` (all OFF); a scene selecting a backend that was not built throws.
- Clarabel needs Rust/cargo. Its Rust core is built in cargo's release profile for Release,
  RelWithDebInfo and MinSizeRel (`cmake/ConicBackends.cmake` presents them as Release to Clarabel's CMake);
  only Debug gives a debug Rust build (15–60× slower solves). Check with
  `ldd build/src/libcardillo.so | grep clarabel` (path must contain `target/release`) before timing.
- Changing `config::Config` (or other headers used by `example_main.hpp`) requires rebuilding **all**
  scene executables; stale binaries crash with a Config layout mismatch that looks unrelated.
- Formatting: `.clang-format` (Google based, 4 spaces, column limit 200). `.clang-tidy` checks unused
  code only. Project targets build with `-Wall -Wextra` (`cardillo_warnings`); a clean build has no
  compiler warnings; keep it that way.

## Architecture

**Facade and ownership.** `physics::PhysicsEngine` (`src/cardillo/physics/api`) is the scene-facing API. It
owns the `World` (EnTT registry with ECS components from `src/cardillo/physics/ecs_types.hpp`, mesh assets,
constraint patterns), `collision::CollisionCoal` and the `PhysicsPipeline`, which owns the
`DynamicsAssembler`, the solver selected by `solver.type`, and the `MoreauIntegrator`.

**One step** (`src/cardillo/physics/integration/moreau.cpp`): drift positions by (1−θ)h → advance prescribed
constraint rates → `DynamicsAssembler::updateStateDependentTerms` (kinematic drivers evaluated at
t_{n+θ}, rigid-state cache, beam element geometry, Coal collision → contacts, contact Jacobian `W`,
constraint rows `Wg`/`Wγ`, compliances, position errors) → `solver.solve(dt, θ)` returns the new
velocities → drift by θh.

**DynamicsAssembler** (`src/cardillo/physics/assembly`) is the single source of the discretization: flat
velocity vector with per-body offsets (`m_body_vel_offsets`; rigid bodies 6 dofs, point masses 3),
contact rows (each contact side may have several weighted attachments, used by beam hulls),
spring/damper rows from all `ConstraintPattern`s, and the Moreau-θ terms `springBias()`,
`damperBias()`, `springComplianceScale()`, `damperComplianceScale()`. Every solver must use these
instead of its own copies. `Wg`/`Wγ` and PJ's saddle-point matrix S keep their sparsity pattern between
steps (`misc::FixedPatternMatrix`): only the values are written, until an entry becomes nonzero for the
first time or bodies, constraints or used rows change, so S's symbolic analysis is reused. Each solver has a matching assembler (`pj_`, `condensed_`, `pgs_`, `schur_assembler`
in `src/cardillo/physics/assembly`; the conic backends keep theirs in `solver/conic/`, Clarabel, SCS and
MOSEK share `ConeProgramAssembler`).

**Solvers** (`src/cardillo/physics/solver`). The production solvers are **projected Jacobi** (`pj`: direct
factorization of the bilateral saddle-point system, projected iteration on contacts) and
**condensed** (block-sparse Schur complement; `condensed.true_schur=true` eliminates the bilateral
subsystem exactly, needed for stiff rods; sweep modes `gauss_seidel`, `colored`). Test and validate
mainly with these two. **Schur Gauss-Seidel** (`schur_gauss_seidel`) is meant to replace `condensed.true_schur`:
the bilateral rows eliminated once per step by an LDLᵀ of the KKT matrix (`misc::LdltFactor`, nested-dissection
order, perfect rows moved behind their velocities), per-contact blocks Y_c = L⁻¹P[W_cᵀ;0] along the elimination
tree, projected Gauss-Seidel without a linear solve per sweep; natural-map stop only, no implicit gyroscopy.
It is the **default** `solver.type` (`Config::solver`); scenes with `moreau.implicit_gyroscopy=true` must select `pj`.
PGS and naive Schur are small reference solvers; QOCO, Clarabel, ConicXX,
SCS and MOSEK are optional convexified/test backends. Accuracy is measured with the natural map of the
contact law (velocity units): PJ, PGS, condensed and Schur GS stop on it with their own step inside the projection loops
(`solver.criterion = natural_map`, the default; `velocity_rms` is deprecated; `misc::naturalMapError2`); `solver.final_check = natural_map` evaluates it
after every step for any solver with a common step (`solver/natural_map.hpp`, De Saxcé form, the conic
backends against their convexified law) and reports raw residuals. Solvers read and store contact
percussions with `DynamicsAssembler::contactPercussions()`/`setContactPercussions()`. PJ, PGS, condensed and Schur GS
share one Nesterov loop, `solver::nesterovIterate()` (`solver/nesterov.hpp`).

**Constraints** (`src/cardillo/physics/constraints`): `getConstraint()` returns a `ConstraintResult`
(force directions `Wg1/Wg2` of body 1 and body 2, compliances `Crows/Arows`, `positionError`, prescribed rate). Main
patterns: `LinearDistanceConstraint`, `TranslationRotationConstraint` (all joints; hinge = x-axis),
`BeamConstraint` (Cosserat rod element between two nodes, Petrov–Galerkin force directions).

**Bodies** (`src/cardillo/physics/assets`): `RigidBodyFactory`, `BeamFactory` (rods = chains of rigid nodes;
colliders `RigidBodyPrimitive` or `InterSegmentHull`), soft bodies, point masses. Dynamic mesh bodies
live in the principal-axes frame of their mesh (see collision notes).

**Config** (`src/cardillo/config`): `key = value` files, `#` comments. Unknown keys warn with `file:line`.
Adding a key means: field with default in `config.hpp`, parser branch in `config.cpp`, row in the
table of `docs/chapters/using_the_engine/setup.rst`. Scene-specific values use `scene.<name> = value`
and are read via `engine.config().sceneParam("<name>", fallback)`.

**Scenes** (`examples/scenes/<dir>/`): a `SceneBase` subclass with `populate(engine)` and optionally
`updateScene(engine, t)` (step size: `engine.timeStep()`; the old overload with `dt` is deprecated),
registered with `cardillo_add_scene_example(...)` in `examples/CMakeLists.txt`; `examples/main.cpp` +
`example_main.hpp` run it with a config file. Output: VTK (`output.folder`, `output.interval_steps`;
0 disables) and a CSV of bodies tagged with `engine.track(e, name)`.

**Tests** (`tests/`, ctest): `test_joint_jacobian`, `test_beam_jacobian` (W vs. d/dt g),
`test_beam_rest_configuration`, `test_position_level` (all solvers), `test_torsional_oscillator`
(closed-form solution, convergence order), `test_condensed_true_schur` (condensed vs. PJ),
`test_convexified_friction` (convexified Coulomb law of the conic solvers vs. closed form),
`test_natural_map` (natural map of the contact law, PJ/PGS/condensed/Schur GS stopping on it, final check),
`test_fixed_pattern_matrix` (pattern rules of `misc::FixedPatternMatrix`), `test_ldlt_factor` (LDLᵀ, moved order,
elimination tree and reach vs dense), `test_schur_gauss_seidel` (NaiveSchur and condensed oracles, PJ trajectory,
invalid configs, blocked contacts), `test_ffclib_export` (ffclib export: round trip, errors vs the final check,
cone programs, Schur factor vs ffclib's; only with `CARDILLO_WITH_FFCLIB`).

## Design decisions (do not undo without discussion)

- **Position-level Moreau-θ force law only**: no Baumgarte stabilization, no `lambda_theta` variant, no
  velocity-level law. Perfect constraints need θ > 1/2 (warning otherwise). Details:
  `.claude/docs/time-integration.md`; theory in `docs/chapters/moreau_time_stepping.rst` and, if present
  locally, the paper `LaTeX/theory_doc.tex` (gitignored, separate repository).
- **Kinematic drivers are pose-only**: `addTrajectory(e, poseFunc)`; the velocity is derived (mean over
  the step). Prescribe velocities through their integrated pose. Remaining `setLinearVelocity`/
  `setAngularVelocity` uses in scenes are to be removed, not extended.
- **Compliances, not stiffnesses**, in `Crows/Arows`: stiffness ∞ → compliance 0 (perfect constraint),
  stiffness ≤ 0 → compliance ∞ (free row, not assembled). No magic thresholds.
- **Sign conventions** (theory manual, `LaTeX/theory_doc.tex`): `Contact::last_impulse = (pn, pt1, pt2)`
  acts on body 2 (normal `I_n` from body 1 to body 2), `pn ≥ 0`, in every solver. Bilateral percussions are
  π = h·λ (`Lambda_g`, `Lambda_gamma` hold π_g, π_γ). Every block acts as +W·π with the force
  directions W of `DynamicsAssembler` unchanged; u = u_free + M⁻¹Wπ, ξ = Wᵀu + Ĉπ + b. Contacts use the
  negative-variant projection λ = −proj_C(ρξ − λ) (`misc/contact_projection.hpp`, shared with PJ).
- **No conversions to Coal**: `real_t == coal::Scalar`, `Vector3r == coal::Vec3s` (checked once in
  `src/cardillo/collision/coal_types.hpp`); our own code uses `Vector3r`, never `coal::Vec3s`, and no casts.
- Torsional springs belong on the joint x-axis (exact unwrapped twist angle; y/z rows measure sines).

## Code style expected here

- No `(void)x`: leave unused parameters unnamed (`real_t /*dt*/`), delete unused locals.
- No hard-coded "magic" numbers or hacks to make a scene run; find the actual cause.
- Every scalar/vector/matrix member of an ECS component has a default member initializer.
- Private/protected data members of classes use the `m_` prefix (`m_ringLeft`); public fields of plain structs and
  ECS components have no prefix.
- Prefer fixed-size Eigen types; compute shared quantities once and pass them (e.g. joint triads), copy
  small vectors into locals in hot loops (measured faster than repeated column blocks).
- Comments describe the current code, not its history or removed variants.
- Kinematic notation (documented in `physics/api/physics_types.hpp`): `<basis>_<quantity>_<from><to>`, e.g.
  `I_r_OP`, `B1_r_C1J`, `A_IB`/`q_IB` (body basis B to inertial basis I; never called a rotation), `I_v_C`,
  `B_omega_IB`, `I_force`, `B_moment`; "basis" for coordinates, "frame" only for origin + basis; "inertial", not
  "world". Two-body code (constraints, contacts, beam hull ends) numbers its bodies 1 and 2. Read body
  kinematics with `physics::readPose`/`readBodyState` (`physics/body_kinematics.hpp`), types `Pose`, `BodyState`.

## Workflow

- Do not commit or push unless asked; confirm before force-pushes. Larger work is split into small,
  reviewable PRs (stacked branches `pr/NN-topic`), each building warning-free with all tests passing.
- PR descriptions: title separately, body as GitHub markdown inside a ```markdown block.
