/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture, development version     *
 *                (c) 2006-2019 INRIA, USTL, UJF, CNRS, MGH                    *
 *                                                                             *
 * This program is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or (at     *
 * your option) any later version.                                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful, but WITHOUT *
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
 * for more details.                                                           *
 *                                                                             *
 * You should have received a copy of the GNU Lesser General Public License    *
 * along with this program. If not, see <http://www.gnu.org/licenses/>.        *
 *******************************************************************************
 * Authors: The SOFA Team and external contributors (see Authors.txt)          *
 *                                                                             *
 * Contact information: contact@sofa-framework.org                             *
 ******************************************************************************/
#pragma once
#include <Cosserat/config.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/type/Vec.h>
#include <sofa/type/vector.h>

#include <cstddef>

namespace Cosserat::mapping {

/// How one point is attached to a cable, given as a polyline: the segment it is attached to, the
/// reference point of its offset and the frame in which this offset is expressed.
struct CableProjection {
    using Vec3 = sofa::type::Vec3;

    /// The segment joins the cable nodes segment and segment + 1
    std::size_t segment{0};
    /// Weight of the node segment, the node segment + 1 having the weight 1 - alpha
    double alpha{1.0};
    /// The point is bound to the last node of the cable in the three directions
    bool fixed{false};

    Vec3 query;  ///< position of the point
    Vec3 point;  ///< reference point on the cable: the offset of the point is query - point
    Vec3 axis;   ///< direction of the segment
    Vec3 t1;     ///< first transverse direction
    Vec3 t2;     ///< second transverse direction

    /// Weight of the node segment in the velocity of the reference point. A fixed point follows the
    /// node segment + 1 only.
    double nodeWeight() const { return fixed ? 0.0 : alpha; }

    /// Coordinates of v in the frame (axis, t1, t2)
    Vec3 toLocal(const Vec3& v) const { return Vec3(axis * v, t1 * v, t2 * v); }

    /// Inverse of toLocal for an orthonormal frame, and its transpose in any case
    Vec3 toGlobal(const Vec3& f) const { return (f[0] * axis) + (f[1] * t1) + (f[2] * t2); }
};

/**
 * Attaches each point to the closest segment of the cable.
 *
 * @param points the points to attach
 * @param cable the nodes of the cable
 * @param frames rigid frames giving the transverse directions, indexed as the cable segments. If
 * empty, the first transverse direction is the one from the cable to the point.
 * @param fixLastPoint if true, the last point is not projected: it is bound to the last node of the
 * cable, with the transverse directions of the last frame.
 * @return one projection per point, in the same order
 */
SOFA_COSSERAT_API sofa::type::vector<CableProjection> projectOnCable(
    const sofa::type::vector<sofa::type::Vec3>& points,
    const sofa::type::vector<sofa::type::Vec3>& cable,
    const sofa::type::vector<sofa::defaulttype::Rigid3dTypes::Coord>& frames, bool fixLastPoint);

}  // namespace Cosserat::mapping
