Setup and Configuration
=======================

:cpp:struct:`config::Config <cardillo::config::Config>` struct controls every global
parameter: time step, gravity, solver, collision settings, output, and more.
A :cpp:class:`PhysicsEngine <cardillo::physics::PhysicsEngine>` is always initialized from a :cpp:struct:`config::Config <cardillo::config::Config>`. It can be loaded via
:cpp:func:`ConfigReader::fromFile <cardillo::config::ConfigReader::fromFile>` or built in code.

Each config key has a **variable name** (the :cpp:struct:`Config <cardillo::config::Config>` struct field) and one or
more **file keys** that can appear in the configuration file. In config files,
key names are matched literally by ``ConfigReader``; boolean values are parsed
case-insensitively. Comments use ``#``.

.. contents:: On this page
   :local:
   :depth: 2

Loading a config
----------------

.. code-block:: cpp

   #include "config/config.hpp"
   #include "physics/api/physics.hpp"

   cardillo::config::Config cfg =
       cardillo::config::ConfigReader::fromFile("examples/scenes/pendulum/scene.config");

   cardillo::physics::PhysicsEngine engine(cfg);

You can also build :cpp:struct:`Config <cardillo::config::Config>` in code and call :cpp:func:`engine.initFromConfig(cfg) <cardillo::physics::PhysicsEngine::initFromConfig>` on a
default-constructed engine.

All config keys
---------------

Each line of a config file has the form ``key = value``; ``#`` starts a comment.
Keys that are not listed below are ignored with a warning that names the file
and line, so typos do not silently fall back to defaults.

Simulation timing
~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 20 35 12 35

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``sim_T``
     - ``sim.T``
     - ``5.0``
     - Total simulation duration in seconds. ``engine.isFinished()`` returns
       ``true`` once elapsed time reaches this value.
   * - ``sim_dt``
     - ``sim.dt``
     - ``1e-3``
     - Fixed time step in seconds (used by the no-argument ``step()``).
   * - ``sim_gravity``
     - ``sim.gravity``
     - ``(0, 0, -9.81)``
     - Gravity vector, inertial basis (m/s²). In cfg.txt: three space- or comma-separated
       values, e.g. ``sim.gravity = 0 0 -9.81``.

Output settings
~~~~~~~~~~~~~~~

The simulation writes VTK output files that can be opened directly in
`ParaView <https://www.paraview.org/>`_ for inspection and animation.

.. list-table::
   :header-rows: 1
   :widths: 25 35 15 25

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``output_folder``
     - ``output.folder``
     - ``"./vtk_out"``
     - Output directory for VTK files.
   * - ``output_filename_prefix``
     - ``output.filename_prefix``
     - ``"scene"``
     - Filename prefix for the VTK series (e.g. ``pendulum_0001.vtp``).
   * - ``output_interval_steps``
     - ``output.interval_steps``
     - ``50``
     - Write one VTK frame every *N* time steps; 0 disables VTK output.

Problem export (ffclib)
~~~~~~~~~~~~~~~~~~~~~~~

With ``-DCARDILLO_WITH_FFCLIB=ON`` (needs the ffclib library and HDF5) the hardest one-step problems of a run (most
solver iterations) are written as ffclib files (fclib's HDF5 format with compliance), see :doc:`ffclib_export`. The
export is off unless ``ffclib.max_exports`` is set.

.. list-table::
   :header-rows: 1
   :widths: 25 35 15 25

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``ffclib_folder``
     - ``ffclib.folder``
     - ``"./ffclib_out"``
     - Directory of the files ``<output prefix>_<step>.hdf5`` and of ``manifest.csv``.
   * - ``ffclib_max_exports``
     - ``ffclib.max_exports``
     - ``0``
     - Number of problems kept: the steps with the most solver iterations so far; 0: no export.
   * - ``ffclib_min_contacts``
     - ``ffclib.min_contacts``
     - ``1``
     - Skip steps with fewer contacts (fclib needs at least one).

Collision settings
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 28 35 15 20

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``collision_broadphase``
     - ``collision.broadphase``
     - ``"dynamic_aabb"``
     - Broad-phase algorithm. Options: ``dynamic_aabb``, ``dynamic_aabb_array``,
       ``naive``, ``sap``, ``ssap``.
   * - ``collision_disable_all``
     - ``collision.disable_all``
     - ``false``
     - Globally disable collision detection (no collidable components, no contact computation).
       Accepts ``true/1/yes/on`` (case-insensitive).
   * - ``collision_security_margin``
     - ``collision.security_margin``
     - ``0.0``
     - Extra clearance (m) added around each shape for the narrow-phase query.
       A small positive value improves robustness for thin or fast-rotating objects.
   * - ``collision_max_raw_contacts``
     - ``collision.max_raw_contacts``
     - ``1024``
     - Maximum raw contacts requested per shape pair from the narrow phase (minimum 1).
   * - ``collision_max_patches``
     - ``collision.max_patches``
     - ``4``
     - Maximum contact patches extracted per shape pair.
   * - ``collision_patch_tolerance``
     - ``collision.patch_tolerance``
     - ``1e-3``
     - Vertices within this distance (m) of the separating plane belong to a contact
       patch. Per pair, it is raised to the penetration depth, so that every
       penetrating vertex (e.g. all four corners of a box sunk slightly into the
       ground) is part of the patch.
   * - ``collision_use_patch_vertices``
     - ``collision.use_patch_vertices``
     - ``true``
     - Emit patch-vertex contacts rather than raw contacts (more stable for planar contacts).
       Accepts ``true/1/yes/on``.
   * - ``collision_match_max_dist``
     - ``collision.match_max_dist``
     - ``0.02``
     - Maximum distance (m) between a current and previous contact for warmstarting impulse transfer.
       Clamped to ≥ 0.
   * - ``collision_min_pair_contact_distance``
     - ``collision.min_pair_contact_distance``
     - ``0.0``
     - Contacts within the same entity pair closer than this distance are deduplicated (keeping deeper penetrations)
       Set to 0 to disable; clamped to ≥ 0.

Friction settings
~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 35 15 30

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``friction_enable``
     - ``friction.enable``
     - ``true``
     - Enable friction (adds tangent Jacobian rows to the contact problem).
       Accepts ``true/1/yes/on``. Roughly doubles solve cost.
   * - ``friction_combine``
     - ``friction.combine``
     - ``"arith"``
     - Per-pair friction coefficient combination mode: ``min``, ``arith``, or ``geom``.
   * - ``friction_default_mu``
     - ``friction.default_mu``
     - ``0.5``
     - Default Coulomb coefficient when a body's ``RigidProps::friction`` is negative.

Debug / diagnostics
~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 22 35 15 65

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``debug_rb``
     - ``debug.rb``
     - ``false``
     - Enable rigid-body contact / W diagnostics in the Moreau integrator.
       Accepts ``true/1/yes/on``.
   * - ``solver_verbosity``
     - ``solver.verbosity``
     - ``0``
     - Console output of the solvers; warnings and errors are always printed. ``0``: progress bar.
       ``1``: one line per step instead (iterations, solve time and, with ``solver.final_check``, the natural map).
       ``2``: also the solver setup and the iteration logs of the projected solvers (every 1000 sweeps).
       ``3``: also the output of the external libraries (Clarabel, QOCO, SCS, MOSEK, ConicXX).

Solver selection and parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 20 35 18 27

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``solver``
     - ``solver.type``
     - ``SchurGaussSeidel``
     - Which contact solver to use (``schur_gauss_seidel``, ``pj``, ``condensed``, ``pgs``, ``naive_schur``,
       ``qoco`` (alias ``ip``), ``clarabel``, ``conicxx``, ``scs``). The default ``schur_gauss_seidel`` (nested-dissection
       order, ``schur.ordering``) does not support ``moreau.implicit_gyroscopy``; scenes that need it select ``pj``.
       The conic backends must be enabled with their CMake option
       (``CARDILLO_WITH_<NAME>``); selecting one that was not built throws.
   * - ``integrator``
     - ``integrator``, alias: ``solver.name``
     - ``Moreau``
     - The time integrator type (currently only Moreau is supported).
   * - ``pj_max_iterations``
     - ``solver.max_iterations``
     - ``200000``
     - Hard iteration cap for Projected Jacobi (minimum 1). Clamped to ≥ 1.
   * - ``solver_criterion``
     - ``solver.criterion``
     - ``natural_map``
     - Stopping measure: ``natural_map`` (natural map of the contact law, see the solver overview) or ``velocity_rms`` (increment of the velocities; deprecated, will be removed). ``natural_map`` is used by projected Jacobi, projected Gauss-Seidel, condensed and Schur Gauss-Seidel (which throws on ``velocity_rms``); naive Schur and the conic backends stop on their own criterion.
   * - ``solver_final_check``
     - ``solver.final_check``
     - ``none``
     - Accuracy check after every step, the same for all solvers. ``natural_map`` evaluates the natural map of the result for the solver's own contact law and for Coulomb's law, and the residual of the spring and damper rows, as raw residuals in velocity units (independent of the tolerances). Printed with ``solver.verbosity`` ≥ 1, available as ``PhysicsEngine::lastStepResidual()``.
   * - ``pj_tol_abs``
     - ``solver.tol_abs``
     - ``1e-5``
     - Absolute convergence tolerance for the selected criterion (``natural_map``: m/s).
   * - ``pj_tol_rel``
     - ``solver.tol_rel``
     - ``1e-5``
     - Relative convergence tolerance.
   * - ``pj_relaxation``
     - ``solver.relaxation``
     - ``0.9``
     - Over-relaxation factor ∈ (0, 1]. Below 1 stabilizes but slows convergence.
   * - ``pj_alpha``
     - ``solver.alpha``
     - ``0.3``
     - Step-size multiplier for each Jacobi update.
   * - ``pj_nesterov``
     - ``solver.nesterov``
     - ``true``
     - Enable Nesterov momentum acceleration. Accepts ``true/1/yes/on``.
   * - ``pj_nesterov_beta_threshold``
     - ``solver.nesterov_beta_threshold``
     - ``0.995``
     - Reset Nesterov momentum when beta exceeds this threshold (range 0–1).
   * - ``pj_nesterov_restart_limit``
     - ``solver.nesterov_restart_limit``
     - ``4``
     - After this many momentum resets in a solve, disable momentum for the remainder.
   * - ``pj_warmstart``
     - ``solver.warmstart``
     - ``true``
     - Reuse contact impulses from the previous step as the initial guess.
       Accepts ``true/1/yes/on``. Almost always beneficial.

Schur Gauss-Seidel solver
~~~~~~~~~~~~~~~~~~~~~~~~~

Keys of ``solver.type = schur_gauss_seidel`` (:doc:`../solvers/schur_gauss_seidel`); it shares the ``pj.*`` keys above
and ``condensed.local_solve``, ``condensed.newton_*`` with the condensed solver. Its step length per contact is always
:math:`1/\lambda_\mathrm{max}(G_c)` (``condensed.projection_rho_strategy`` does not apply).

.. list-table::
   :header-rows: 1
   :widths: 20 35 18 27

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``schur_ordering``
     - ``schur.ordering``
     - ``nested_dissection``
     - Elimination order of the KKT matrix: ``nested_dissection`` (low elimination tree, short paths per contact) or ``amd``.
   * - ``schur_sweep_mode``
     - ``schur.sweep_mode``
     - ``gauss_seidel``
     - Sequential Gauss-Seidel sweep. ``colored``, ``colored_relaxed`` and ``jacobi`` are reserved for the parallel variants and rejected.

Integrator (Moreau) settings
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 40 18 17

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``moreau_theta``
     - ``moreau.theta``, alias: ``solver.theta``
     - ``1.0``
     - Moreau theta parameter. ``1.0`` is fully implicit (most stable),
       ``0.5`` is midpoint (second-order accurate, but no damping of
       violations of perfect constraints; use ``theta > 0.5``).
   * - ``moreau_implicit_gyroscopy``
     - ``moreau.implicit_gyroscopy``, alias: ``solver.implicit_gyroscopy``
     - ``false``
     - Treat the gyroscopic torque term implicitly to conserve angular momentum.
       This makes the effective mass matrix non-symmetric. Accepts
       ``true/1/yes/on``.

Interior-point solver settings (QOCO / Clarabel)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These parameters are shared across both interior-point backends and accept multiple
prefixes as shown:

.. list-table::
   :header-rows: 1
   :widths: 20 45 18 27

   * - Variable name
     - cfg.txt key(s)
     - Default
     - Meaning
   * - ``ip_kkt_static_reg``
     - ``solver.kkt_static_reg``
     - ``1e-8``
     - Static regularization applied to the KKT matrix for interior-point solvers.
   * - ``ip_kkt_dynamic_reg``
     - ``solver.kkt_dynamic_reg``
     - ``1e-8``
     - Dynamic regularization parameter for the KKT system.
   * - ``ip_tol_abs``, ``ip_tol_rel``
     - ``ip.tol_abs``, ``ip.tol_rel``
     - ``1e-8``
     - Gap/feasibility tolerances of the interior-point backends (Clarabel, QOCO, ConicXX); independent of ``pj.tol_*``.
   * - ``ip_iter_ref_iters``
     - ``solver.iter_ref_iters``
     - ``0``
     - Maximum number of iterative refinement passes for the KKT solve (minimum 0).
   * - ``conicxx_warm_start``
     - ``conicxx.warm_start``
     - ``true``
     - ConicXX: warm-start each solve from the previous solution.
   * - ``conicxx_warm_lambda``
     - ``conicxx.warm_lambda``
     - ``0.99``
     - ConicXX: weight of the previous solution in the warm start.
   * - ``conicxx_warm_start_after_setup``
     - ``conicxx.warm_start_after_setup``
     - ``true``
     - ConicXX: after a re-setup (changed contact set), warm-start from velocities, percussions and matched contact impulses.
   * - ``conicxx_compliant_rows``
     - ``conicxx.compliant_rows``
     - ``true``
     - ConicXX: springs and dampers as compliant zero-cone rows; ``false`` keeps their percussions as primal variables.
   * - ``conicxx_dynamic_reg_eps``
     - ``conicxx.dynamic_reg_eps``
     - ``1e-13``
     - ConicXX: pivots with D*sign below this are replaced by +-``solver.kkt_dynamic_reg``.
   * - ``conicxx_refine_tol``
     - ``conicxx.refine_tol``
     - ``1e-13``
     - ConicXX: relative residual target of iterative refinement.
   * - ``conicxx_max_step_fraction``
     - ``conicxx.max_step_fraction``
     - ``0.99``
     - ConicXX: fraction-to-the-boundary step factor.
   * - ``conicxx_equilibrate``
     - ``conicxx.equilibrate``
     - ``true``
     - ConicXX: Ruiz equilibration of the problem data.
   * - ``conicxx_equilibrate_max_iter``
     - ``conicxx.equilibrate_max_iter``
     - ``10``
     - ConicXX: Ruiz iterations.
   * - ``conicxx_equilibrate_min_scale``
     - ``conicxx.equilibrate_min_scale``
     - ``1e-4``
     - ConicXX: lower bound of the cumulative equilibration factors.
   * - ``conicxx_equilibrate_max_scale``
     - ``conicxx.equilibrate_max_scale``
     - ``1e4``
     - ConicXX: upper bound of the cumulative equilibration factors.
   * - ``conicxx_validate_inputs``
     - ``conicxx.validate_inputs``
     - ``true``
     - ConicXX: reject non-finite problem data.

Scene selection
~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * - Variable name
     - cfg.txt key(s)
     - Meaning
   * - ``scene_name``
     - ``scene.name``
     - Selects which example scene to build. If not set (default ``"none-specified"``), the engine lists available scenes and exits.
   * - ``scene_params``
     - ``scene.<name>``, e.g. ``scene.waterfall_height``
     - Scene-specific parameters, read by a scene via ``engine.config().sceneParam("<name>", fallback)``.

Config file syntax
------------------

Each line is ``key = value``. Lines starting with ``#`` are
comments. Inline comments after ``#`` are supported:

.. code-block:: ini

   sim.T        = 10.0          # total simulation time (seconds)
   sim.dt       = 5e-4           # time step
   sim.gravity  = 0 0 -9.81     # gx gy gz (space or comma separated)

   friction.enable    = on       # accepts true/1/yes/on, case-insensitive
   friction.combine   = geom
   friction.default_mu = 0.3

   collision.broadphase = dynamic_aabb
   collision.security_margin = 0.001
   collision.disable_all = false

   solver.max_iterations = 100000
   solver.nesterov       = true      # accepts true/1/yes/on
   solver.warmstart      = on

   solver.type        = schur_gauss_seidel # the default; see table above for all aliases
   integrator         = moreau             # selects the time integrator (alias: solver.name)

   moreau.theta       = 0.6

   # Interior-point settings accept multiple prefixes
   solver.kkt_static_reg = 1e-6           # also: ip.kkt_static_reg, qoco.kkt_static_reg
   clarabel.static_regularization_constant = 1e-6   # Clarabel-specific alias for same value

   output.folder          = ./vtk_out
   output.interval_steps  = 20
   output.filename_prefix = my_scene

   scene.name             = pendulum    # selects the example scene

The main loop
-------------

After populating the engine you drive it with a simple while-loop:

.. code-block:: cpp

   cardillo::config::Config cfg = cardillo::config::ConfigReader::fromFile("config.txt");
   cardillo::physics::PhysicsEngine engine(cfg);

   myScene.populate(engine);

   real_t t = 0.0;

   while (!engine.isFinished()) {
       myScene.updateScene(engine, t);  // step size: engine.timeStep()
       engine.step();
       t += engine.timeStep();
   }
