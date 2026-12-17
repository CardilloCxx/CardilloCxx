Constraints and Joints
======================

Constraints couple two bodies (or a body to the inertial frame) by restricting
translation and/or rotation. Every factory method on :cpp:class:`PhysicsEngine <cardillo::physics::PhysicsEngine>`
a :cpp:class:`ConstraintFactory <cardillo::physics::ConstraintFactory>` inserts
a :cpp:struct:`ConstraintPattern <cardillo::physics::ConstraintPattern>` into the world's constraint list, and marks the
world structure dirty so the next ``step()`` rebuilds the solver matrices.

All factory methods return a :cpp:struct:`JointId <cardillo::physics::JointId>`. Keep it if
you need to drive the joint at runtime with
``setJointScalarVelocity`` / ``setJointLinearVelocity`` /
:cpp:func:`PhysicsEngine::setJointAngularVelocity <cardillo::physics::PhysicsEngine::setJointAngularVelocity>`.

Optional parameters are passed as a parameter struct with chained setters
(``DistanceParams``, ``FixedParams``, ``HingeParams``, ``TranslationalParams``,
``RotationalParams``, ``JointParams``; ``physics/api/joint_params.hpp``). All of
them have ``noCollision()``, which disables collisions between the two bodies of
the joint (the same as :cpp:func:`PhysicsEngine::disableCollision <cardillo::physics::PhysicsEngine::disableCollision>`);
it throws for a joint to the inertial frame.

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

addDistance
~~~~~~~~~~~

Maintains the Euclidean distance between two attachment points (one on each
body). This is a single scalar constraint row (1 DOF).

.. code-block:: cpp

   JointId id = engine.addDistance(a, b,         // body b may be a static anchor
       DistanceParams()
           .at1(B1_r_C1P1)   // attachment relative to the center of mass of a, body basis (default 0)
           .at2(B2_r_C2P2)   // attachment relative to the center of mass of b, body basis (default 0)
           .stiffness(k)     // N/m, infinite (hard) if not set
           .damping(d)       // Ns/m
           .length(l));      // rest length, the initial distance if not set

   // Hard cable between body centres
   engine.addDistance(a, b);

   // Soft spring at offset attachment points
   engine.addDistance(a, b, DistanceParams().at1(Vector3r(0, 0, 0.5)).at2(Vector3r(0, 0, -0.5)).stiffness(1e4).damping(50.0));

Drive the rest length with a constant rate using
:cpp:func:`PhysicsEngine::setJointScalarVelocity <cardillo::physics::PhysicsEngine::setJointScalarVelocity>`.

addFixed
~~~~~~~~

Fully welds two bodies (or body ``a`` to the inertial frame when ``b`` is
``entt::null``). Locks all 6 DOF (3 translation + 3 rotation) with infinite
stiffness. The joint frame is at the center of mass of ``a`` at call time, with
the inertial basis.

.. code-block:: cpp

   engine.addFixed(wall, bracket);                                  // weld bracket to wall
   engine.addFixed(post);                                           // pin post to the inertial frame
   engine.addFixed(beamEnds.root, carriage, FixedParams().noCollision());

addHinge
~~~~~~~~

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

   JointId id = engine.addHinge(a, b, frame,     // b may be entt::null (inertial frame)
       HingeParams()
           .axisStiffness(K_axis)               // torsional spring (Nm/rad), free if not set
           .axisDamping(D_axis)                 // torsional damping (Nms/rad)
           .translationStiffness(K_trans)       // N/m per joint axis, infinite (rigid) if not set
           .translationDamping(D_trans));       // Ns/m per joint axis

``frame`` defines the pivot position and the hinge axis (column 0 of ``A_RJ``);
build it with ``JointFrame::fromAxis(pivot, axis)``. Light axis damping (e.g.
0.1–1.0) prevents energy build-up in long simulations; lower translational
stiffness makes a compliant pivot.

.. note::
   Internally ``addHinge`` creates a ``TranslationRotationConstraint``
   with ``K_rot = (K_axis, inf, inf)``. The infinite stiffness on the two
   transverse rotation axes is what locks out all rotations except the hinge
   axis.

.. code-block:: cpp

   // Free hinge at the inertial origin, rotating around Y
   JointFrame frame = JointFrame::fromAxis(Vector3r::Zero(), Vector3r::UnitY());
   engine.addHinge(base, arm, frame);

   // Spring hinge with damping; mimics a torsional rubber bushing
   engine.addHinge(base, arm, frame, HingeParams().axisStiffness(200.0).axisDamping(5.0));

   // Wall-mounted roller (body pinned to the inertial frame)
   engine.addHinge(roller, entt::null, JointFrame::fromAxis(rollerCenter, Vector3r::UnitY()), HingeParams().axisDamping(0.001));

addTranslational
~~~~~~~~~~~~~~~~

Locks all translational DOF while leaving all three rotational DOF free
(a ball-in-socket joint).

.. code-block:: cpp

   JointId id = engine.addTranslational(a, b, frame,
       TranslationalParams().stiffness(K_trans).damping(D_trans));  // default: rigid, undamped

addRotational
~~~~~~~~~~~~~

Locks all rotational DOF while leaving all three translational DOF free.

.. code-block:: cpp

   JointId id = engine.addRotational(a, b, frame,
       RotationalParams().stiffness(K_rot).damping(D_rot));  // default: rigid, undamped

addJoint
~~~~~~~~

The generic 6-DOF spring-damper joint from which all the specialised joints
above are derived. Each of the six DOF (3 translation, 3 rotation, all in the
joint frame) can be independently stiffened or left free. Default: translation
rigid, rotation free.

.. code-block:: cpp

   JointId id = engine.addJoint(a, b, frame,
       JointParams()
           .translationStiffness(K_trans)   // [Kx, Ky, Kz] N/m
           .translationDamping(D_trans)     // [Dx, Dy, Dz] Ns/m
           .rotationStiffness(K_rot)        // [Krx, Kry, Krz] Nm/rad
           .rotationDamping(D_rot));        // [Drx, Dry, Drz] Nms/rad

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

   engine.addJoint(a, b, frame, JointParams().translationStiffness(Vector3r::Constant(1e3)).translationDamping(Vector3r::Constant(10)));

addBeamJoint
~~~~~~~~~~~~

Connects two beam-segment entities with the Cosserat-rod spring model.
This is called automatically by ``createBeam``; you only need it when
assembling beam chains manually.

.. code-block:: cpp

   JointId id = engine.addBeamJoint(a, b, springs, section);

See :doc:`beams` for full documentation of :cpp:struct:`BeamSprings <cardillo::physics::BeamSprings>` and
:cpp:struct:`BeamCrossSection <cardillo::physics::BeamCrossSection>`.

Driving joints at runtime
-------------------------

Three setters prescribe a rate for the rows of a joint (its target moves at
this rate). They are typically called inside ``SceneBase::updateScene``.

.. code-block:: cpp

   // Scalar rate (addDistance: the rest length shrinks at rate v)
   engine.setJointScalarVelocity(id, v);

   // Translational rate in the joint frame
   engine.setJointLinearVelocity(id, Vector3r(vx, vy, vz));

   // Angular rate in the joint frame
   engine.setJointAngularVelocity(id, Vector3r(wx, wy, wz));

Example: prismatic actuator extending at 0.1 m/s along the joint x-axis:

.. code-block:: cpp

   JointId prismatic = engine.addTranslational(base, slider, JointFrame::fromAxis(anchorPos, Vector3r::UnitX()));

   // In updateScene:
   engine.setJointLinearVelocity(prismatic, Vector3r(0.1, 0, 0));

Quick constraint-type reference
---------------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   * - Method
     - DOF locked
     - Typical use
   * - :cpp:func:`PhysicsEngine::addFixed <cardillo::physics::PhysicsEngine::addFixed>`
     - 6 / 6
     - Weld two bodies together.
   * - :cpp:func:`PhysicsEngine::addHinge <cardillo::physics::PhysicsEngine::addHinge>`
     - 5 / 6
     - Revolute joint (door hinge, wheel axle, pendulum pin).
   * - :cpp:func:`PhysicsEngine::addTranslational <cardillo::physics::PhysicsEngine::addTranslational>`
     - 3 trans / 3
     - Lock position, allow free rotation (ball socket).
   * - :cpp:func:`PhysicsEngine::addRotational <cardillo::physics::PhysicsEngine::addRotational>`
     - 3 rot / 3
     - Lock orientation, allow free translation.
   * - :cpp:func:`PhysicsEngine::addJoint <cardillo::physics::PhysicsEngine::addJoint>`
     - configurable
     - Generic spring-damper joint with full per-axis control.
   * - :cpp:func:`PhysicsEngine::addDistance <cardillo::physics::PhysicsEngine::addDistance>`
     - 1 (distance)
     - Inextensible cable or spring between two attachment points.
   * - :cpp:func:`PhysicsEngine::addBeamJoint <cardillo::physics::PhysicsEngine::addBeamJoint>`
     - 6 (compliant)
     - Cosserat-rod link between two beam segments.
