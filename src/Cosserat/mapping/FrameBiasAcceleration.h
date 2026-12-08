/******************************************************************************
 * Cosserat plugin — FrameBiasAcceleration
 *
 * Velocity-dependent part (Jdot qdot) of the accelerations of the frames of a mapping
 * x = phi(q):  a = J qddot + Jdot qdot. Mappings that can compute it implement this
 * interface; CosseratBiasForceField turns it into the inertial force -M (Jdot qdot).
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>
#include <sofa/defaulttype/RigidTypes.h>

#include <algorithm>
#include <cmath>

namespace Cosserat::mapping {

class FrameBiasAcceleration {
   public:
    using FrameVecDeriv = sofa::defaulttype::Rigid3Types::VecDeriv;

    /// Accelerations of the frames (world linear and angular, SOFA Rigid3 convention) for zero
    /// accelerations of the parents, at their current positions and velocities. Call after apply().
    virtual void computeBiasAcceleration(FrameVecDeriv &bias) = 0;

   protected:
    virtual ~FrameBiasAcceleration() = default;
};

/// d/dt T(xi(t)) xidot at constant xidot, where tangent(xi) returns the tangent operator T of a
/// section. Central difference with a step of 1e-6 on the strain, whatever the size of the strain
/// rate.
template<class TVec6, class TTangent>
TVec6 tangentRateTimesStrainRate(const TVec6 &xi, const TVec6 &xidot, TTangent &&tangent) {
    double largest = 0.0;
    for (int k = 0; k < 6; ++k)
        largest = std::max(largest, std::abs(static_cast<double>(xidot[k])));
    if (largest == 0.0) return xidot;
    const double dt = 1e-6 / largest;
    const TVec6 after = tangent(TVec6(xi + xidot * dt)) * xidot;
    const TVec6 before = tangent(TVec6(xi - xidot * dt)) * xidot;
    return TVec6((after - before) * (0.5 / dt));
}

}  // namespace Cosserat::mapping
