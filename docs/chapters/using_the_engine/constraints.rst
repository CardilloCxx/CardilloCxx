Constraints and Joints
======================

Constraints couple two bodies (or a body to the inertial frame) by restricting
translation and/or rotation. Every factory method on :cpp:class:`PhysicsEngine <cardillo::physics::PhysicsEngine>`
a :cpp:class:`ConstraintFactory <cardillo::physics::ConstraintFactory>` inserts
a :cpp:struct:`ConstraintPattern <cardillo::physics::ConstraintPattern>` into the world's constraint list, and marks the
world structure dirty so the next ``step()`` rebuilds the solver matrices.

All factory methods return a ``size_t`` constraint index. Keep this index if
you need to drive the constraint velocity at runtime with
``setConstraintScalarVelocity`` / ``setConstraintLinearVelocity`` /
:cpp:func:`PhysicsEngine::setConstraintAngularVelocity <cardillo::physics::PhysicsEngine::setConstraintAngularVelocity>`.

.. contents:: On this page
   :local:
   :depth: 2

JointFrame (specifying where and how a joint attaches)

:cpp:struct:`JointFrame <cardillo::physics::JointFrame>` describes the
position and orientation of the joint frame J relative to a reference frame R:

.. list-table::
   :header-rows: 1
   :widths: 20 20 60

   * - Field
     - Default
     - Meaning
   * - ``R_r_RJ``
     - ``(0, 0, 0)``
     - Joint origin J relative to the origin R of the reference frame, in the basis R. The
       letter R names both the origin and the basis of the reference frame: the center of mass
       and the body basis of ``ref``, or the inertial origin and basis when ``ref`` is empty.
   * - ``A_RJ``
     - ``Identity``
     - Transformation matrix from the joint basis to the basis of the reference
       frame (its columns are the joint axes). **Column 0 is the primary (hinge) axis** used by revolute joints.
       Columns 1 and 2 are the blocked rotation axes.
   * - ``ref``
     - ``nullopt``
     - Optional entity whose current frame defines ``R_r_RJ`` and ``A_RJ``.
       When empty the values are taken directly in inertial coordinates.

The most convenient constructor is :cpp:func:`JointFrame::fromAxis <cardillo::physics::JointFrame::fromAxis>` (also exposed in the API as :cpp:func:`JointFrame::fromAxis <cardillo::physics::JointFrame::fromAxis>`):

.. code-block:: cpp

   // Build a joint frame at 'pivot' whose x-column equals 'axis'.
   // Columns 1 and 2 are filled in automatically as an orthonormal basis.
  JointFrame jf = JointFrame::fromAxis(Vector3r pivot, Vector3r axis,
                                        std::optional<entt::entity> ref = {});

   // Hinge at the inertial origin, rotating around the Y axis
   JointFrame jf = JointFrame::fromAxis(Vector3r::Zero(), Vector3r::UnitY());

   // Hinge given relative to body 1 (center of mass and body basis)
   JointFrame jf = JointFrame::fromAxis(
       Vector3r(0.02, 0.0, 0.035),   // pivot relative to the center of mass of body 1, its body basis
       Vector3r::UnitX(),            // hinge axis in the body basis of body 1
       body1                         // reference entity
   );

You can also build a ``JointFrame`` directly from the position ``R_r_RJ`` and the
transformation matrix ``A_RJ`` (joint basis to reference basis; the inertial basis when ``ref`` is empty):

.. code-block:: cpp

   JointFrame jf(Vector3r R_r_RJ, Matrix33r A_RJ, std::optional<entt::entity> ref = {});

.. note::
   When ``ref`` is set to an entity, ``R_r_RJ`` and the columns of ``A_RJ``
   are expressed in that entity's **current** frame at constraint-creation time.
   Changes to the entity's pose after creation do not retroactively update the
   stored attachment offsets.

How stiffness and damping work
-------------------------------

All constraints except the beam use a **compliant constraint** formulation.
Stiffness ``K`` and damping ``D`` are per-axis vectors in the joint frame.

- ``K = infinity`` (the default) → **hard** constraint: the DOF is fully
  locked at assembly time and enforced with an impulsive force.
- ``K = 0`` → **free**: no restoring force, the DOF is unconstrained.
- A finite positive ``K`` → **spring**: a restoring force proportional to the
  displacement from the rest position, and a damping force proportional to the
  relative velocity.

The compliance ``C = 1/K`` (and analogously for damping ``A = 1/D``) enters the
Delassus operator directly; no special casing needed.

Constraint types
----------------

addLinearDistanceConstraint
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Maintains the Euclidean distance between two attachment points (one on each
body) at its value at construction time. This is a single scalar constraint
row (1 DOF).

.. code-block:: cpp

     size_t idx = engine.addLinearDistanceConstraint(
       entt::entity a,                      // body A (or entt::null for the inertial frame)
       entt::entity b,                      // body B
       Vector3r rA_local = Vector3r::Zero(), // attachment offset in body A frame
       Vector3r rB_local = Vector3r::Zero(), // attachment offset in body B frame
       real_t stiffness  = infinity,         // spring stiffness (N/m); inf = hard
       real_t damping    = 0.0              // damper coefficient (Ns/m)
   );

   // Hard cable between body centres
   engine.addLinearDistanceConstraint(a, b);

   // Soft spring at offset attachment points
   engine.addLinearDistanceConstraint(a, b,
       Vector3r(0, 0, 0.5),   // attach at top of A
       Vector3r(0, 0, -0.5),  // attach at bottom of B
       1e4,                   // 10 kN/m
       50.0                   // 50 Ns/m damping
   );

The rest length ``L₀`` is computed at construction from the initial distance
between the two attachment points. Drive the constraint with a constant scalar
velocity using :cpp:func:`PhysicsEngine::setConstraintScalarVelocity <cardillo::physics::PhysicsEngine::setConstraintScalarVelocity>`.

addRigidConstraint
~~~~~~~~~~~~~~~~~~

Fully welds body ``b`` to body ``a`` (or to the inertial frame when ``b`` is
``entt::null``). Equivalent to locking all 6 DOF (3 translation + 3 rotation)
with infinite stiffness. The joint position is taken as body ``a``'s current
position at call time.

.. code-block:: cpp

  size_t idx = engine.addRigidConstraint(
       entt::entity a,             // reference body (or entt::null for the inertial frame)
       entt::entity b = entt::null // body to pin (null → pins 'a' to the inertial frame)
   );

   engine.addRigidConstraint(wall, bracket); // weld bracket to wall

addHingeConstraint
~~~~~~~~~~~~~~~~~~

The most commonly used joint. Allows rotation around a single axis (the
x-column of ``frame.A_RJ``) while locking all other DOF. An optional torsional
spring/damper can be added around the hinge axis. The spring acts on the
unwrapped rotation angle :math:`\varphi` about the hinge axis (torque
:math:`-K_\mathrm{axis}\,\varphi`), so it stays linear beyond 180 degrees and over
several revolutions, as long as the rotation between two steps stays below 180
degrees. This holds for every joint whose x-row is compliant: the x-row of a
``TranslationRotationConstraint`` always measures this twist angle, while the y-
and z-rows measure the sine of the respective rotation angle. A torsional spring
should therefore always use the joint x-axis. The example
``torsional_oscillator`` (checked by ``tests/test_torsional_oscillator.cpp``
against the closed-form solution) uses a hinge spring with rotations of more than
180 degrees.

.. code-block:: cpp

   size_t idx = engine.addHingeConstraint(
       entt::entity a,                              // first body
       entt::entity b,                              // second body (or entt::null)
       const JointFrame& frame,                     // pivot + hinge axis
       real_t K_axis  = 0.0,                        // torsional spring (Nm/rad)
       real_t D_axis  = 0.0,                        // torsional damping (Nms/rad)
       Vector3r K_trans = Vector3r::Constant(inf),  // translational stiffness
       Vector3r D_trans = Vector3r::Zero()          // translational damping
   );

Parameters:

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - Parameter
     - Default
     - Meaning
   * - ``a``, ``b``
     - auto
     - The two bodies. Pass ``entt::null`` for ``b`` to pin body ``a`` to the
       inertial frame (useful for rollers, wall-mounted hinges, etc.).
   * - ``frame``
     - required
     - Defines the pivot position and the hinge axis (col 0 of
       ``A_RJ``). Build it with ``JointFrame::fromAxis(pivot, axis)``.
   * - ``K_axis``
     - ``0``
     - Torsional spring stiffness around the hinge axis (Nm/rad). ``0`` = free
       hinge; use a large value (e.g. 1e4) for a stiff rotational spring.
   * - ``D_axis``
     - ``0``
     - Torsional damping around the hinge axis (Nms/rad). Light damping (e.g.
       0.1–1.0) prevents energy build-up in long simulations.
   * - ``K_trans``
     - ``inf`` × 3
     - Translational spring stiffness in all three joint-frame directions (N/m).
       Default infinite = rigid; lower values create a compliant pivot.
   * - ``D_trans``
     - ``(0, 0, 0)``
     - Translational damping (Ns/m).

.. note::
   Internally ``addHingeConstraint`` creates a ``TranslationRotationConstraint``
   with ``K_rot = (K_axis, inf, inf)``. The infinite stiffness on the two
   transverse rotation axes is what locks out all rotations except the hinge
   axis.

.. code-block:: cpp

   // Free hinge at the inertial origin, rotating around Y
   JointFrame frame = JointFrame::fromAxis(Vector3r::Zero(), Vector3r::UnitY());
   engine.addHingeConstraint(base, arm, frame);

   // Spring hinge with damping; mimics a torsional rubber bushing
   engine.addHingeConstraint(base, arm, frame, 200.0, 5.0);

   // Wall-mounted roller (body pinned to the inertial frame)
   engine.addHingeConstraint(roller, entt::null,
       JointFrame::fromAxis(rollerCenter, Vector3r::UnitY()),
       0.0, 0.001);  // near-frictionless rotation

addTranslationalConstraint
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Locks all translational DOF while leaving all three rotational DOF free
(a ball-in-socket joint with translation removed).

.. code-block:: cpp

   size_t idx = engine.addTranslationalConstraint(
       entt::entity a,
       entt::entity b,
       const JointFrame& frame,
       Vector3r K_trans = Vector3r::Constant(infinity),
       Vector3r D_trans = Vector3r::Zero()
   );

This is a ``TranslationRotationConstraint`` with ``K_rot = (0, 0, 0)`` and
``K_trans`` set to the given values.

addRotationConstraint
~~~~~~~~~~~~~~~~~~~~~

Locks all rotational DOF while leaving all three translational DOF free.

.. code-block:: cpp

   size_t idx = engine.addRotationConstraint(
       entt::entity a,
       entt::entity b,
       const JointFrame& frame,
       Vector3r K_rot = Vector3r::Constant(infinity),
       Vector3r D_rot = Vector3r::Zero()
   );

addTranslationRotationConstraint
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The generic 6-DOF spring-damper joint from which all the specialised joints
above are derived. Each of the six DOF (3 translation, 3 rotation, all in the
joint frame) can be independently stiffened or left free.

.. code-block:: cpp

   size_t idx = engine.addTranslationRotationConstraint(
       entt::entity a,
       entt::entity b,
       const JointFrame& frame,
       Vector3r K_trans = Vector3r::Constant(infinity),  // [Kx, Ky, Kz] N/m
       Vector3r D_trans = Vector3r::Zero(),               // [Dx, Dy, Dz] Ns/m
       Vector3r K_rot   = Vector3r::Zero(),               // [Krx, Kry, Krz] Nm/rad
       Vector3r D_rot   = Vector3r::Zero()                // [Drx, Dry, Drz] Nms/rad
   );

All six stiffness and damping components are expressed in the **joint frame**
(the frame defined by ``frame.A_RJ``):

- ``K_trans[0]`` / ``D_trans[0]`` -- spring/damper along joint x-axis
- ``K_trans[1]`` / ``D_trans[1]`` -- spring/damper along joint y-axis
- ``K_trans[2]`` / ``D_trans[2]`` -- spring/damper along joint z-axis
- ``K_rot[0]``   / ``D_rot[0]``    -- torsion/damper about joint x-axis
- ``K_rot[1]``   / ``D_rot[1]``    -- bending/damper about joint y-axis
- ``K_rot[2]``   / ``D_rot[2]``    -- bending/damper about joint z-axis

Example: a 3-DOF translational spring (compliant joint, rotation free):

.. code-block:: cpp

   engine.addTranslationRotationConstraint(a, b, frame,
       Vector3r(1e3, 1e3, 1e3),  // 1 kN/m in all directions
       Vector3r(10, 10, 10),     // 10 Ns/m damping
       Vector3r::Zero(),         // no rotational stiffness
       Vector3r::Zero()
   );

addBeamConstraint
~~~~~~~~~~~~~~~~~

Connects two beam-segment entities with the Cosserat-rod spring model.
This is called automatically by ``createBeam``; you only need it when
assembling beam chains manually.

.. code-block:: cpp

   size_t idx = engine.addBeamConstraint(
       entt::entity a,
       entt::entity b,
       const BeamSpringParams& springs,
       const BeamCrossSection& section
   );

See :doc:`beams` for full documentation of :cpp:struct:`BeamSpringParams <cardillo::physics::BeamSpringParams>` and
:cpp:struct:`BeamCrossSection <cardillo::physics::BeamCrossSection>`.

Driving constraint velocities at runtime
-----------------------------------------

Three setters let you prescribe a target velocity for a constraint pattern.
They are typically called inside ``SceneBase::updateScene``.

.. code-block:: cpp

   // Single scalar velocity (for LinearDistanceConstraint)
   engine.setConstraintScalarVelocity(idx, v);

   // Linear velocity in joint frame (for TranslationRotationConstraint)
   engine.setConstraintLinearVelocity(idx, Vector3r(vx, vy, vz));

   // Angular velocity in joint frame
   engine.setConstraintAngularVelocity(idx, Vector3r(wx, wy, wz));

Example: prismatic actuator extending at 0.1 m/s along the joint x-axis:

.. code-block:: cpp

   size_t prismatic = engine.addTranslationalConstraint(base, slider,
       JointFrame::fromAxis(anchorPos, Vector3r::UnitX()));

   // In updateScene:
   engine.setConstraintLinearVelocity(prismatic, Vector3r(0.1, 0, 0));

Quick constraint-type reference
---------------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   * - Method
     - DOF locked
     - Typical use
   * - :cpp:func:`PhysicsEngine::addRigidConstraint <cardillo::physics::PhysicsEngine::addRigidConstraint>`
     - 6 / 6
     - Weld two bodies together.
   * - :cpp:func:`PhysicsEngine::addHingeConstraint <cardillo::physics::PhysicsEngine::addHingeConstraint>`
     - 5 / 6
     - Revolute joint (door hinge, wheel axle, pendulum pin).
   * - :cpp:func:`PhysicsEngine::addTranslationalConstraint <cardillo::physics::PhysicsEngine::addTranslationalConstraint>`
     - 3 trans / 3
     - Lock position, allow free rotation (ball socket without translation).
   * - :cpp:func:`PhysicsEngine::addRotationConstraint <cardillo::physics::PhysicsEngine::addRotationConstraint>`
     - 3 rot / 3
     - Lock orientation, allow free translation (prismatic guide).
   * - :cpp:func:`PhysicsEngine::addTranslationRotationConstraint <cardillo::physics::PhysicsEngine::addTranslationRotationConstraint>`
     - configurable
     - Generic spring-damper joint with full per-axis control.
   * - :cpp:func:`PhysicsEngine::addLinearDistanceConstraint <cardillo::physics::PhysicsEngine::addLinearDistanceConstraint>`
     - 1 (distance)
     - Inextensible cable or spring between two attachment points.
   * - :cpp:func:`PhysicsEngine::addBeamConstraint <cardillo::physics::PhysicsEngine::addBeamConstraint>`
     - 6 (compliant)
     - Cosserat-rod link between two beam segments.
