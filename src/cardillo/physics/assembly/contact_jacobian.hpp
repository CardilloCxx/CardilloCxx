#pragma once

#include "../../misc/types.hpp"

namespace cardillo::physics {

// Builds one dense row (length `dof`, 3 or 6 -- the only two body-DOF shapes in this engine: a
// point mass or a full rigid body) of a contact's force directions for one body and one contact
// direction e (normal or tangent): (sign I_e, B_r_CP x sign B_e) for the velocities (I_v_C, B_omega_IB).
// `I_e`/`B_e` are the same direction in the inertial basis and in the body basis; `B_r_CP` is the
// contact point P relative to the body's center of mass C, body basis. `sign` is -1 for the bodies
// of side 1 and +1 for those of side 2 (times the attachment weight).
// Returns a fixed-size (stack-allocated) buffer rather than VectorXr since `dof` is always one of
// exactly two compile-time-known values here -- called up to 6x per contact per timestep, so this
// avoided a heap allocation per call.
// Callers read only the first `dof` entries (row.head(dof)); entries beyond `dof` stay zero.
inline Vector6r buildContactRowByDof(int dof, const Vector3r& I_e, const Vector3r& B_r_CP, const Vector3r& B_e, real_t sign) {
    Vector6r row = Vector6r::Zero();
    if (dof < 3) return row;
    row.head<3>() = sign * I_e;
    if (dof >= 6) row.tail<3>() = B_r_CP.cross(sign * B_e);
    return row;
}

}  // namespace cardillo::physics
