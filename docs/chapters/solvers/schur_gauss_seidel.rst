Schur Gauss-Seidel Solver
=========================

.. contents:: On this page
   :local:
   :depth: 2

Overview
--------

``solver.type = schur_gauss_seidel`` (:cpp:class:`SchurGaussSeidelSolver <cardillo::solver::SchurGaussSeidelSolver>`),
the default solver, eliminates all bilateral rows -- springs, dampers and perfect constraints -- **once per step** with a sparse
:math:`LDL^\top` factorization of the KKT matrix, and then runs projected Gauss-Seidel on the contacts of the exact
condensed problem. Every contact update sees the exact reaction of the bilateral rows, however stiff they are, and a
sweep needs no linear solve: a contact costs a gather and a scatter over the rows of its column block of
:math:`L^{-1}`, which follow the elimination tree of :math:`L`.

It computes what :doc:`naive_schur` computes densely, without forming the Schur complement, and is meant to replace
:doc:`condensed` with ``condensed.true_schur = true``. The same algorithm is the CPU Schur Gauss-Seidel solver of
ffclib, which solves exactly the problems of the :doc:`ffclib export <../using_the_engine/ffclib_export>`.

Formulation
-----------

With the velocities :math:`u` (:math:`n_V`), the bilateral percussions :math:`\pi_b = (\pi_g, \pi_\gamma)`
(:math:`n_b` rows) and the contact percussions :math:`\pi_c` (rows of :math:`W`), the one-step problem reads

.. math::

   M u = \bar f + W^\top \pi_c + W_b^\top \pi_b, \qquad
   W_b u + b + \hat C \pi_b = 0, \qquad
   \xi = W u + w ,

with :math:`\bar f = M u_n + h (f_\mathrm{ext} + f_\mathrm{gyr})`, :math:`W_b = [W_g; W_\gamma]`, the biases
:math:`b` and compliances :math:`\hat C = \mathrm{diag}(c_g C, c_\gamma A)` of :doc:`../moreau_time_stepping`, the
contact bias with restitution :math:`w = \chi + e \odot (W u_n + \chi)`, and the contact law per contact. The
bilateral part is one symmetric indefinite system,

.. math::

   K = \begin{pmatrix} M & W_b^\top \\ W_b & -\hat C \end{pmatrix}, \qquad
   K \begin{pmatrix} u \\ -\pi_b \end{pmatrix} = \begin{pmatrix} \bar f + W^\top \pi_c \\ -b \end{pmatrix} ,

the saddle-point matrix :math:`\mathcal S` of :doc:`projected_jacobi` up to the signs of :math:`\pi_b`. Eliminating
it leaves the contact problem

.. math::

   \xi = q + G \pi_c, \qquad G = \hat W^\top K^{-1} \hat W = W (K^{-1})_{uu} W^\top, \qquad q = W u_0 + w ,

with :math:`\hat W = [W^\top; 0]` and :math:`u_0` the velocities for :math:`\pi_c = 0`. :math:`G` is positive
semidefinite although :math:`K` is indefinite: :math:`(K^{-1})_{uu} = (M + W_b^\top \hat C^{-1} W_b)^{-1}` for
:math:`\hat C \succ 0`, and its limit, a projected :math:`M^{-1}`, for rows without compliance.

Factorization
-------------

:math:`P K P^\top = L D L^\top` with :math:`L` unit lower triangular, :math:`D` diagonal (1 x 1 pivots) and our own
elimination order :math:`P` (Eigen's ``SimplicialLDLT`` with the natural ordering on the permuted matrix;
``misc::LdltFactor``). Then

.. math::

   Y = L^{-1} P \hat W, \qquad G = Y^\top D^{-1} Y, \qquad G_c = Y_c^\top D^{-1} Y_c = \sum_j D_{jj}^{-1} y_{cj} y_{cj}^\top .

**Rows without compliance.** A perfect constraint has a zero diagonal entry in :math:`K`. If the fill-reducing order
eliminates it before its velocities, its pivot is exactly zero although :math:`K` is nonsingular. Every such row is
therefore moved directly behind the last of its velocities; its pivot is then minus the sum of the updates of its
velocities, :math:`< 0`. With every row compliant :math:`K` is quasi-definite and every symmetric order has an
:math:`LDL^\top` (Vanderbei 1995); with the moved order this holds for every nonsingular :math:`K`. After the
factorization the inertia is checked: exactly :math:`n_V` positive and :math:`n_b` negative pivots (Sylvester's law of
inertia; :math:`K` is nonsingular iff :math:`\hat C + W_b M^{-1} W_b^\top \succ 0`). Redundant perfect constraints
(a zero pivot or a wrong inertia) throw.

**Reach.** For a sparse right-hand side the nonzero rows of :math:`L^{-1} b` are the union of the paths from the
nonzero rows of :math:`b` to their roots in the elimination tree of :math:`L` (parent of column :math:`j`: its first
row below the diagonal; Gilbert--Peierls, Liu 1990). :math:`Y_c` is computed by walking these paths and substituting
forward in ascending rows, a topological order of the tree. The cost is the entries of :math:`L` in the path columns,
not a full solve; :math:`Y_c` is stored on its nonzero rows :math:`R_c` (rows that come out exactly zero by
cancellation are dropped).

**Ordering** (``schur.ordering``). A contact costs :math:`|R_c|`, the length of its paths, so the order must keep the
elimination tree low, not only the fill small. AMD orders a chain (a rod) almost sequentially, and the tree becomes a
path through the whole rod. Nested dissection (recursive level-structure bisection after George and Liu, AMD on parts
of at most 32 rows; ``misc::eliminationOrder``) puts the separators last; the tree height is about the sum of the
separator sizes along one branch. For a chain of 400 point masses the tree has height 400 with AMD and 74 with nested
dissection.

**Caching.** The analysis (order, pattern of :math:`L`, elimination tree) is kept between steps and repeated only
when the pattern of :math:`K` or the set of rows without compliance changes (``misc::FixedPatternMatrix``); the
numeric factorization runs every step.

Iteration
---------

The sweep keeps :math:`t = D^{-1} Y \pi_c` (length :math:`n_V + n_b`) and visits the contacts in the row order of
:math:`W`:

.. math::

   \xi_c = q_c + Y_c^\top t, \qquad
   \pi_c \leftarrow -\mathrm{proj}_{C_c}(\sigma\alpha\,\rho_c \odot \xi_c - \pi_c), \qquad
   t \mathrel{+}= D^{-1} Y_c (\pi_c^\mathrm{new} - \pi_c^\mathrm{old}) .

The local step is that of :doc:`naive_schur` with ``condensed.projection_rho_strategy = full``: one step length per
contact, :math:`\rho_c = 1/\lambda_\mathrm{max}(G_c)` (frictionless :math:`1/G_c`), the step of the natural map of the
final check, scaled by :math:`\sigma\alpha` = ``pj.relaxation`` times ``pj.alpha``; or the local Alart--Curnier Newton solve on :math:`G_c` (``condensed.local_solve = newton``). The two
solvers therefore produce the same iterates (up to the round-off of the different factorizations), which the tests
check sweep by sweep. Without bilateral rows :math:`K = M`, :math:`L = I`, and the iterates are those of the
condensed solver.

**Stopping test.** Only the natural map of every contact update (``solver.criterion = natural_map``, see
:doc:`index`, the default); the velocities are not available per sweep without a backward solve, so an
explicit ``solver.criterion = velocity_rms`` is rejected.
A sweep that passes counts only if its :math:`t` was computed from :math:`\pi_c` ("fresh"), not accumulated by the
scatters or extrapolated. Otherwise :math:`t` is recomputed, the momentum dropped, and the sweep repeated: round-off
in :math:`t` (:math:`D^{-1}` is indefinite, the scatters cancel less favourably than in a positive definite setting)
cannot fake convergence. This is the only recomputation of :math:`t`.

**Nesterov** (``pj.nesterov``): the momentum and adaptive restart of the other projected solvers
(``solver::nesterovIterate``) on :math:`(\pi_c, t)`; :math:`t` is linear in :math:`\pi_c`, so extrapolating both is
consistent. The restart test reads the percussions (the gradient-mapping restart of O'Donoghue and Candès in
percussion space). For cyclic methods this is a heuristic without a classical guarantee.

**Finish.** :math:`(u, \pi_b)` are solved from the final :math:`\pi_c` with one solve with :math:`K`, so that the returned velocities satisfy the bilateral rows exactly for the final
percussions, like those of projected Jacobi.

**Blocked contacts.** If the contact directions :math:`W_c` lie in the span of the rows without compliance (e.g. a
contact between two bodies joined by a perfect fixed joint), these rows fix the contact's relative velocity:
:math:`G_c = 0` and :math:`\pi_c` is not determined, so numerically :math:`G_c` is round-off. With the mobility without
bilateral rows, :math:`\lambda_\mathrm{max}(W_c \,\mathrm{diag}(M)^{-1} W_c^\top)`, as reference, a contact with
:math:`\lambda_\mathrm{max}(G_c) / \lambda_\mathrm{max}(W_c \,\mathrm{diag}(M)^{-1} W_c^\top) < \sqrt{\varepsilon}` is
skipped with :math:`\pi_c = 0`, and a warning is printed once per solver.

Theory notes
------------

- For the convexified law the sweep is cyclic block coordinate descent on
  :math:`\tfrac12 \pi^\top G \pi + q^\top \pi` over the cones. It decreases monotonically if every contact step
  satisfies :math:`\sigma\alpha\,\lambda_\mathrm{max}(P_c^{1/2} G_c P_c^{1/2}) < 2`, :math:`P_c = \mathrm{diag}(\rho_c)`
  (block descent lemma; Beck and Tetruashvili 2013). With :math:`P_c = I/\lambda_\mathrm{max}(G_c)` this is
  :math:`\sigma\alpha < 2`, so :math:`\sigma\alpha = 1` is safe. Coulomb's law (the negative-variant
  Alart--Curnier projection) has no convergence guarantee.
- The scalar step per row keeps the projection in closed form. A full 3 x 3 metric :math:`G_c^{-1}` turns the step into
  the local problem that ``condensed.local_solve = newton`` solves.

Configuration
-------------

Shared keys (same meaning as for :doc:`condensed` and :doc:`naive_schur`): ``pj.max_iterations``, ``pj.tol_abs``,
``pj.tol_rel``, ``pj.relaxation``, ``pj.alpha``, ``pj.warmstart``, ``pj.nesterov``, ``pj.nesterov_beta_threshold``,
``pj.nesterov_restart_limit``, ``condensed.local_solve``,
``condensed.newton_*``, ``solver.criterion`` (must be ``natural_map``, the default), ``solver.final_check``. Its own keys:

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Key
     - Default
     - Meaning
   * - ``schur.ordering``
     - ``nested_dissection``
     - Elimination order of :math:`K`: ``nested_dissection`` or ``amd``.
   * - ``schur.sweep_mode``
     - ``gauss_seidel``
     - Sequential sweep. ``colored``, ``colored_relaxed`` and ``jacobi`` are reserved for the parallel variants
       below and rejected.

With ``solver.verbosity`` ≥ 2 the solver prints one line per step: ordering, whether the analysis was computed or
reused, size and nnz of :math:`L`, tree height, rows of :math:`Y` (in total and per contact), the largest row
multiplicity (see below), blocked contacts, the times of factorization and blocks, and the sweeps. Timers:
``Schur GS Factor``, ``Blocks``, ``Solve``, ``Sweep``, ``Finish``.

Limitations
-----------

- Implicit gyroscopic forces (``moreau.implicit_gyroscopy``) make :math:`K` non-symmetric; rejected (use ``pj``).
- ``solver.criterion = velocity_rms`` is rejected.
- Sequential only (the factorization and the blocks are sequential as well).

Parallel variants (planned)
---------------------------

With :math:`R_c` the stored rows of :math:`Y_c`, :math:`G_{cd} = \sum_{j \in R_c \cap R_d} D^{-1}_{jj} y_{cj} y_{dj}^\top`:
contacts with disjoint row sets are uncoupled, and their scatters into :math:`t` do not race. A coloring of this
row-intersection graph gives a parallel sweep with the same iterates as the sequential sweep in color order. Every
exact coloring needs at least :math:`\max_j |\{c : j \in R_c\}|` colors (the largest row multiplicity, reported by
the solver). On one connected flexible body :math:`(K^{-1})_{uu}` is generically dense, so all its contacts are
coupled and an exact coloring degenerates to one color per contact (ffclib: slinky 2 683 colors for 2 683 contacts,
domino 28 colors for 215 256 contacts). For such scenes a relaxed coloring (conflicts on the top separator rows
ignored, smaller steps per color) or a Jacobi sweep (one color, FISTA) are the alternatives. The shared-body coloring
of the condensed solver is not valid here: contacts on different bodies of one rod are coupled through the eliminated
rows.
