Exporting one-step problems (ffclib)
====================================

.. contents:: On this page
   :local:
   :depth: 2

Every time step of the Moreau-θ scheme solves one frictional contact problem. With
``-DCARDILLO_WITH_FFCLIB=ON`` the problems of selected steps are written to self-contained HDF5 files, so that
other solvers (CPU and GPU benchmarks, fclib and Siconos readers) work on exactly the problem the engine solved.
The files are *ffclib* files: fclib's global problem plus the compliance of the bilateral rows in one additional
matrix ``/fclib_global/C``. Every fclib file is an ffclib file without compliance.

Format, reading, writing, error measures and solvers are the **ffclib library** (repository
``FlexibleFrictionalContactLibrary/ffclib``; C++17, Eigen and HDF5 only; its ``FORMAT.md`` is the format
specification). CardilloCxx only captures the problem from the assembler (``io/ffclib/ffclib_capture.hpp``) and
writes it with the library (``io/ffclib/ffclib_exporter.hpp``). An installed ffclib is used if
``find_package(ffclib)`` finds it; otherwise it is fetched from GitHub and built without its tests, examples and conic solvers. A local checkout is used with
``-DFETCHCONTENT_SOURCE_DIR_FFCLIB=<path>``. Exported problems are collected in the
repository ``FlexibleFrictionalContactLibrary/ffclib-library``.

Usage
-----

Add ``ffclib.*`` keys (:doc:`setup`, "Problem export") to a scene config:

.. code-block:: ini

   ffclib.folder      = ffclib_out    # relative to the working directory; ~ is not expanded
   ffclib.max_exports = 50            # keep the 50 hardest steps of the run

The export keeps the ``ffclib.max_exports`` hardest one-step problems of the run, hardest meaning the most
iterations of the solver: the first steps are written until ``max_exports`` files exist; afterwards a step that
needs more iterations than the easiest kept one replaces it, and that file is deleted. So the folder holds the
hardest problems so far at any time, also if the run is stopped early. The export reads the assembler after the solve and before the velocities are written back
(``integration::StepObserver``); it changes no numbers of the simulation. Steps without contacts are skipped.
``moreau.implicit_gyroscopy = true`` is rejected: its balance is not the symmetric problem below.

Each file ``<output prefix>_<step>.hdf5`` holds the problem, the solver's solution (``/solution``) and its warm
start (``/guesses/1``: :math:`u_n` and the percussions of the previous step). ``/fclib_global/info`` names the
scene, step, time, :math:`h`, :math:`\theta`, the solver and its natural map (``title``, ``description``) and
states the compliance (``math_info``). ``<ffclib.folder>/manifest.csv`` lists the kept files in step order, one per
line: ``file, family,
step, time, h, theta, nv, nc, nb, nnz_M, nnz_H, nnz_G, nnz_C, size_MB, solver, law, iterations, solve_seconds,
natural_map, natural_map_coulomb, bilateral`` (the last three: the engine's final check of the step).

The stored problem
------------------

With :math:`n_v` velocities, :math:`n_c` contacts and :math:`n_b` bilateral rows:

.. math::

   M v &= H r + G \lambda + f, \\
   0 &= G^\top v + b + C \lambda, \qquad C = \mathrm{diag}(C_g), \\
   u_c &= H_c^\top v + w_c, \qquad
   K_{\mu_c}^\ast \ni u_c + (\mu_c \|u_{T,c}\|, 0, 0)^\top \perp r_c \in K_{\mu_c}
   \quad\text{per contact, contact basis } (N, T_1, T_2),

with :math:`K_\mu = \{ \|r_T\| \le \mu r_N \}` (Coulomb's law in De Saxcé's form). The engine's conic
backends solve a convexified law with the shift frozen at :math:`\mu_c \|\gamma^-_{T,c}\|` of the pre-step
contact velocity; the files do not store it (ffclib's convexified law has no shift), so their solutions satisfy
the stored Coulomb problem only approximately.

Convention table (CardilloCxx → ffclib):

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - Symbol
     - In the engine (``DynamicsAssembler``, :doc:`../moreau_time_stepping`)
   * - :math:`v`
     - :math:`u_{n+1}`; rigid bodies :math:`(v, \omega)` with :math:`\omega` in the body basis
   * - :math:`M`
     - ``MDiag()`` (diagonal, principal axes)
   * - :math:`f`
     - :math:`M u_n + h (f^\mathrm{ext} + f^\mathrm{gyr}(u_n))`, explicit gyroscopic forces
   * - :math:`H`
     - ``W()``\ :sup:`T`, three columns :math:`(N, T_1, T_2)` per contact; frictionless contacts have
       :math:`\mu = 0` and zero tangential columns
   * - :math:`r`
     - ``Contact::last_impulse`` = :math:`(p_N, p_{T_1}, p_{T_2})`, percussion on body B, normal from A to B
   * - :math:`w`
     - :math:`\chi_c + \mathrm{diag}(e_N, e_T, e_T)\, \gamma^-_c` (driven partners, restitution)
   * - :math:`G`
     - ``Wg()``\ :sup:`T`, ``Wgamma()``\ :sup:`T` (spring rows, then damper rows)
   * - :math:`\lambda`
     - percussions :math:`\pi = h \lambda_\theta` (``Lambda_g``, ``Lambda_gamma``)
   * - :math:`b`
     - ``springBias()``, ``damperBias()``
   * - :math:`C`
     - diagonal: :math:`\mathbf C / (\theta^2 h^2)` (springs), :math:`\mathbf A / (\theta h)` (dampers); no entry: perfect constraint

All signs are the engine's (every block acts as :math:`+W\pi`, :doc:`../moreau_time_stepping`).
:math:`C` has entries only for the compliant rows; fclib's own reader ignores it and sees the rigid problem.

Validation
----------

``tests/test_ffclib_export.cpp`` checks, on small scenes with projected Jacobi, the condensed solver and Clarabel:
the round trip bit for bit (problem, solution, warm start, info), :math:`C = \mathrm{diag}(C_g)` with the
compliant rows only, the momentum balance of the stored solution, the bilateral rows from the file against the
engine's final check, ffclib's Coulomb error against the engine's natural map (same law, Euclidean norm instead
of :math:`\max(|x_N|, \|x_T\|)`), ffclib's cone program against ``ConeProgramAssembler`` (equal up to the
frozen shift), determinism, and the exporter's step selection, file names, info and manifest. Reading fclib's
files and fclib reading ffclib's files are tested in ffclib.
