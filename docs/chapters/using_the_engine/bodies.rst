Bodies
======

All body-creation methods live on :cpp:class:`PhysicsEngine <cardillo::physics::PhysicsEngine>` and delegate to the factory
classes in ``physics/assets/``. Rigid bodies, static bodies, point masses,
and height fields all return an ``entt::entity`` that you keep around to pass
to constraint factories, trajectory setters, and state queries.

Pose and BodyState
~~~~~~~~~~~~~~~~~~

:cpp:class:`Pose <cardillo::physics::Pose>` holds where a body is: the position ``I_r_OC`` of its center
of mass C relative to the inertial origin O (inertial basis, metres) and its orientation, the
transformation matrix ``A_IB`` from body-basis to inertial-basis coordinates and its unit quaternion
``q_IB``. The quaternion is normalised when it is set; a non-finite or zero quaternion gives the identity.

:cpp:class:`BodyState <cardillo::physics::BodyState>` adds how the body moves: the velocity ``I_v_C`` of
the center of mass (inertial basis, m/s) and the angular velocity ``B_omega_IB`` (body basis, rad/s).
Both can be read and set in either basis, ``Basis::Inertial`` or ``Basis::Body``.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Accessor
     - Meaning
   * - ``position()``
     - ``I_r_OC``, center-of-mass position, inertial basis.
   * - ``quaternion()``
     - ``q_IB``, unit quaternion of the orientation.
   * - ``transformationMatrix()``
     - ``A_IB``, transformation matrix from body-basis to inertial-basis coordinates.
   * - ``bodyPointToInertial(B_r_CP)`` / ``inertialPointToBody(I_r_OP)``
     - Converts a point between the body (relative to C) and the inertial basis (relative to O).
   * - ``bodyVectorToInertial(B_a)`` / ``inertialVectorToBody(I_a)``
     - Converts the coordinates of a vector between the bases.
   * - ``linearVelocity(Basis)`` (BodyState)
     - Velocity of the center of mass in the given basis.
   * - ``angularVelocity(Basis)`` (BodyState)
     - Angular velocity of the body in the given basis.
   * - ``pointVelocity(B_r_CP, Basis)`` (BodyState)
     - Velocity of the body-fixed point P in the given basis.

Bodies are created from a ``BodyState``, built with chained setters in any order. The
velocities keep the basis they are given in: ``velocity`` defaults to the inertial basis,
``angularVelocity`` to the body basis.

.. code-block:: cpp

   using namespace cardillo::physics;

   // Position only (identity orientation, at rest)
   BodyState s1 = BodyState().position(Vector3r(0, 0, 1));

   // Position + orientation
   BodyState s2 = BodyState().position(Vector3r(0, 0, 1)).orientation(Quaternion4r(AngleAxis3r(M_PI / 4, Vector3r::UnitZ())));

   // Velocity of the center of mass (inertial basis) + angular velocity (body basis)
   BodyState s3 = BodyState().position(Vector3r(0, 0, 1)).velocity(Vector3r(0, 0, -0.5)).angularVelocity(Vector3r(0, 1, 0));

   // Angular velocity given in the inertial basis
   BodyState s4 = BodyState().pose(Pose(Vector3r(0, 0, 1), q_IB)).angularVelocity(I_omega, Basis::Inertial);

   // Relative to another body: position and orientation in the parent's frame (center of mass, body
   // basis). The engine resolves it when the body is created; the body then moves rigidly with the
   // parent plus the velocities given here.
   BodyState s5 = BodyState().relativeTo(parentEntity).position(R_r_RC).orientation(q_RB);

The state of an existing body is read with ``engine.getPose(e)`` and ``engine.getBodyState(e)``.

.. note::
   For mesh-based bodies the factory recomputes the position and
   orientation from the mesh's principal-axes basis. The pose you pass in
   the ``BodyState`` is that of the model origin, not of the
   center of mass.

RigidProps
~~~~~~~~~~

``RigidProps`` controls mass, friction, restitution and pipeline participation, with chained
setters:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Setter
     - Meaning
   * - ``mass(m)``
     - Mass in kg. Takes priority over ``density``.
   * - ``density(rho)``
     - Density in kg/m³, multiplied by the shape's volume to obtain the mass.
   * - ``friction(mu)``
     - Coulomb coefficient of the body; ``Config::friction_default_mu`` if not set.
   * - ``restitution(e_N, e_T)``
     - Normal and tangential coefficients of restitution;
       ``Config::restitution_default_normal`` / ``_tangential`` if not set.
   * - ``noCollider()``
     - The body gets no collider and takes part in no contact (e.g. constraint anchors).
   * - ``invisible()``
     - Leave the body out of the VTK output (helper bodies).

A dynamic body (``addRigidBody``) needs a positive mass or density; a static body
(``addStaticBody``) has neither. Both throw otherwise.

.. code-block:: cpp

   RigidProps().mass(1.0)                    // 1 kg, default friction
   RigidProps().mass(1.0).friction(0.3)      // 1 kg, μ = 0.3
   RigidProps().mass(1.0).noCollider()       // no collision
   RigidProps().density(7750.0)              // steel

Shape types
-----------

The second argument to :cpp:func:`PhysicsEngine::addRigidBody <cardillo::physics::PhysicsEngine::addRigidBody>` / :cpp:func:`PhysicsEngine::addStaticBody <cardillo::physics::PhysicsEngine::addStaticBody>` is a ``RigidShape``
variant. All shapes are defined in ``physics/api/physics_types.hpp``.

:cpp:struct:`CubeShape <cardillo::physics::CubeShape>`
~~~~~~~~~

An axis-aligned box. The collision geometry and visual quad both follow the
body's orientation quaternion.

.. code-block:: cpp

   // Half-extents: the box extends ±hx along x, ±hy along y, ±hz along z
   CubeShape(Vector3r halfExtents)

   CubeShape cube(Vector3r(0.5, 0.25, 0.1));  // 1 m × 0.5 m × 0.2 m box

.. list-table::
   :header-rows: 1

   * - Field
     - Meaning
   * - ``halfExtents``
     - Half-extents along local x, y, z in metres.

Inertia is computed as a solid box:
:math:`I_{xx} = m(h_y^2 + h_z^2)/3`, etc.

:cpp:struct:`SphereShape <cardillo::physics::SphereShape>`
~~~~~~~~~~~

.. code-block:: cpp

   SphereShape(real_t radius)

   SphereShape s(0.05);  // 5 cm radius sphere

Inertia: :math:`I = \frac{2}{5} m r^2` along all axes.

:cpp:struct:`CapsuleShape <cardillo::physics::CapsuleShape>`
~~~~~~~~~~~~

A cylinder capped with two hemispheres. The long axis runs along the body's
local **z-axis**. Rotate the body's ``orientation`` to align it in the inertial basis.

.. code-block:: cpp

   CapsuleShape(real_t radius, real_t halfLength)

   // radius = 0.05 m (cap radius), halfLength = 0.45 m
   // Total length = 2*(halfLength + radius) = 1.0 m
   CapsuleShape arm(0.05, 0.45);

.. list-table::
   :header-rows: 1

   * - Field
     - Meaning
   * - ``radius``
     - Hemisphere cap radius in metres.
   * - ``halfLength``
     - Half-length of the cylindrical shaft between the two caps (metres).

The full extent of the capsule along its local z-axis is
``-(halfLength + radius)`` to ``+(halfLength + radius)``.

Inertia is computed via COAL's ``coal::Capsule::computeMomentofInertia()``,
which accounts for both the cylindrical shaft and the two end caps.

:cpp:struct:`CylinderShape <cardillo::physics::CylinderShape>`
~~~~~~~~~~~~~

A flat-ended cylinder. Long axis along the body's local **z-axis**.

.. code-block:: cpp

   CylinderShape(real_t radius, real_t halfLength)

.. list-table::
   :header-rows: 1

   * - Field
     - Meaning
   * - ``radius``
     - Barrel radius in metres.
   * - ``halfLength``
     - Half of the total cylinder height in metres.

Inertia:
:math:`I_{zz} = \frac{1}{2}mr^2`,
:math:`I_{xx} = I_{yy} = \frac{m(3r^2 + (2h)^2)}{12}`.

:cpp:struct:`ConeShape <cardillo::physics::ConeShape>`
~~~~~~~~~

A right circular cone. Tip points along the body's local **+z** axis.

.. code-block:: cpp

   ConeShape(real_t radius, real_t height)

   ConeShape c(0.1, 0.3);  // base radius 10 cm, height 30 cm

:cpp:struct:`PlaneShape <cardillo::physics::PlaneShape>`
~~~~~~~~~~

An infinite (collision-wise) flat surface. The visual quad has finite size.
Typically used with :cpp:func:`addStaticBody() <cardillo::physics::PhysicsEngine::addStaticBody>`.

.. code-block:: cpp

   PlaneShape(Vector3r normal, Vector3r up, real_t sizeX, real_t sizeY)

   // Horizontal floor in the xy-plane, facing +z
   PlaneShape floor(Vector3r::UnitZ(), Vector3r::UnitY(), 5.0, 5.0);

.. list-table::
   :header-rows: 1

   * - Field
     - Meaning
   * - ``normal``
     - Outward normal direction, inertial basis (the "above" side of the plane).
   * - ``up``
     - Up direction for the visual quad, used to orient the rendered mesh.
   * - ``sizeX``
     - Visual half-extent along the tangent axis orthogonal to ``normal``
       and ``up``.
   * - ``sizeY``
     - Visual half-extent along ``up``.

.. important::
  :cpp:struct:`PlaneShape <cardillo::physics::PlaneShape>` has no mass or inertia. Passing it to :cpp:func:`addRigidBody() <cardillo::physics::PhysicsEngine::addRigidBody>`
  with a non-zero mass will produce an undefined inertia. Always use
  :cpp:func:`addStaticBody() <cardillo::physics::PhysicsEngine::addStaticBody>` for floor planes.

:cpp:class:`MeshShape <cardillo::physics::MeshShape>`
~~~~~~~~~

A triangle mesh loaded from an OBJ or STL file. The engine normalises the
mesh to its principal axes and volume-weighted centre of mass before
computing inertia. Mesh assets are cached so the same path can be used by
multiple bodies without re-loading.

.. code-block:: cpp

   MeshShape link("res/meshes/double_pendulum/link1.stl");

   MeshShape approx = MeshShape("res/meshes/complex.obj")
                          .scale(Vector3r::Constant(0.001))  // STL in mm → m
                          .boundingBoxCollider();            // faster collision

.. list-table::
   :header-rows: 1

   * - Setter
     - Meaning
   * - ``scale(s)``
     - Per-axis scale applied to the mesh on load. Use ``(0.001, 0.001, 0.001)``
       to convert millimetre STL exports to metres.
   * - ``boundingBoxCollider()``
     - Replace the exact mesh hull with its axis-aligned bounding box for
       collision. Much faster for complex meshes where exact geometry is not
       needed.
   * - ``showCollider()``
     - With ``boundingBoxCollider()``, also draw the bounding box in the VTK
       output.
   * - ``convex()``
     - Collide with the mesh as a convex polyhedron built from its vertices and
       triangles (the mesh must be closed and convex). A general triangle mesh
       yields only one contact point per intersecting triangle, so a box lying on
       a few large triangles is supported by too few points; a convex collider
       yields full contact patches like the primitives.

.. note::
   For dynamic mesh bodies, the position of the ``BodyState`` is interpreted as an
   offset from the model's mesh origin, and the actual position/orientation
   are adjusted by the mesh's computed centre-of-mass offset and the transformation to the
   principal-axes basis.

Dynamic vs. static bodies
--------------------------

:cpp:func:`addRigidBody <cardillo::physics::PhysicsEngine::addRigidBody>`
~~~~~~~~~~~~~~~~

Creates a **dynamic** body. ``props`` needs a positive mass or density; otherwise
the call throws (use ``addStaticBody`` for static bodies).

.. code-block:: cpp

   entt::entity body = engine.addRigidBody(shape, state, props);

:cpp:func:`addStaticBody <cardillo::physics::PhysicsEngine::addStaticBody>`
~~~~~~~~~~~~~~~~~

Creates a **static** obstacle with zero mass. It participates in collision
detection but never moves under forces or constraints. An optional ``RigidProps``
without mass or density sets friction, restitution and the flags.

.. code-block:: cpp

   entt::entity floor = engine.addStaticBody(
       PlaneShape(Vector3r::UnitZ(), Vector3r::UnitY(), 10, 10),
       BodyState());  // at origin, default orientation

Other body types
----------------

Point masses
~~~~~~~~~~~~

A point particle with translational (but no rotational) degrees of freedom.
Useful for simple particle simulations or as massless probe points.

.. code-block:: cpp

   entt::entity point = engine.addPointMass(
       real_t mass,        // kg
       Vector3r x0,        // initial position
       Vector3r v0,        // initial velocity
       real_t radius       // collision and visual sphere radius
   );

Height-field obstacles
~~~~~~~~~~~~~~~~~~~~~~

A static terrain surface loaded from an OpenEXR file.

.. code-block:: cpp

   entt::entity hf = engine.addObstacleHeightField(
       Vector3r position,         // position of the field's origin, inertial basis
       Quaternion4r orientation,  // orientation of the field
       std::string exrPath,       // path to the .exr file
       real_t x_dim,              // physical width of the field (metres)
       real_t y_dim,              // physical depth of the field (metres)
       real_t z_scale = 1.0,      // vertical scale factor
       real_t min_height = 0.0    // clip heights below this value
   );

Soft bodies
~~~~~~~~~~~

A deformable body assembled from a surface mesh. Each triangle vertex becomes
a point mass; edges become spring constraints.

.. code-block:: cpp

   std::vector<entt::entity> nodes = engine.addSoftBody(
       SoftBodyDesc("res/meshes/sphere.obj")      // OBJ surface mesh
           .stiffness(1e4)                        // edge springs (N/m), rigid if not set
           .damping(1.0)                          // edge dampers (Ns/m)
           .mass(0.5)                             // total mass, required
           .state(BodyState().position(p).velocity(v))
           .nodeRadius(0.02));                    // collision radius per node

The returned vector contains one ``entt::entity`` per mesh vertex. You can
attach constraints or trajectories to individual nodes.

Disabling collisions between a pair
------------------------------------

After adding bodies, suppress specific pairs that you know will never (or
should never) collide, most commonly a body and its constraint anchor (for the two
bodies of a joint, ``noCollision()`` on the joint parameters does the same, see
:doc:`constraints`):

.. code-block:: cpp

   engine.disableCollision(anchor, arm);

For a node of a beam with hull colliders (``BeamDesc::hullCollider()``)
the call covers both segments at the node (one at a beam end), e.g. a belt end
node welded to a carriage.
