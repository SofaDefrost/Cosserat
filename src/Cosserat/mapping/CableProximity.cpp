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
#include <Cosserat/mapping/CableProximity.h>

#include <algorithm>
#include <limits>

namespace Cosserat::mapping {

namespace {

using Vec3 = sofa::type::Vec3;
using VecVec3 = sofa::type::vector<Vec3>;
using Frames = sofa::type::vector<sofa::defaulttype::Rigid3dTypes::Coord>;

/// Axis of the frame of the given index, in the global coordinates
Vec3 frameAxis(const Frames& frames, std::size_t index, const Vec3& localAxis) {
    Vec3 axis = frames[index].getOrientation().rotate(localAxis);
    axis.normalize();
    return axis;
}

/// Index of the segment of the cable which is the closest to P
std::size_t closestSegment(const Vec3& P, const VecVec3& cable) {
    double minDistance = std::numeric_limits<double>::max();
    std::size_t best = 0;

    for (std::size_t j = 0; j < cable.size() - 1; j++) {
        const Vec3 segment = cable[j + 1] - cable[j];
        const double squaredLength = dot(segment, segment);
        if (squaredLength < 1e-12) continue;

        // Clamp the parameter to [0,1] to get the closest point of the segment
        const double t = std::max(0.0, std::min(1.0, dot(P - cable[j], segment) / squaredLength));
        const double distance = (P - (cable[j] + segment * t)).norm();

        if (distance < minDistance) {
            minDistance = distance;
            best = j;
        }
    }
    return best;
}

/// Bilateral attachment of P to the last node of the cable, in the three directions
CableProjection attachToLastNode(const Vec3& P, const VecVec3& cable, const Frames& frames) {
    const std::size_t size = cable.size();

    CableProjection projection;
    projection.segment = size - 2;
    projection.fixed = true;
    projection.query = P;
    projection.point = cable[size - 1];
    projection.axis = cable[size - 1] - cable[size - 2];
    projection.axis.normalize();

    if (!frames.empty()) {
        projection.t1 = frameAxis(frames, size - 1, Vec3(0., 1., 0.));
        projection.t2 = frameAxis(frames, size - 1, Vec3(0., 0., 1.));
    } else {
        // t1 is zero here, hence t2 too: without frames, only the axial direction is constrained
        projection.t2 = cross(projection.t1, projection.axis);
        projection.t2.normalize();
    }
    return projection;
}

/// Projection of P on the closest segment of the cable
CableProjection projectOnClosestSegment(const Vec3& P, const VecVec3& cable, const Frames& frames) {
    CableProjection projection;
    projection.segment = closestSegment(P, cable);
    projection.query = P;

    const Vec3& Q1 = cable[projection.segment];
    const Vec3& Q2 = cable[projection.segment + 1];
    projection.axis = Q2 - Q1;
    const double length = projection.axis.norm();
    projection.axis.normalize();

    const double abscissa = (P - Q1) * projection.axis;
    projection.point = Q1 + projection.axis * abscissa;

    // The abscissa is not bounded by the length of the segment: alpha is negative beyond Q2
    const double normalizedAbscissa = abscissa / length;
    projection.alpha = (normalizedAbscissa < 1e-8) ? 1.0 : (1.0 - normalizedAbscissa);

    if (!frames.empty() && projection.segment < frames.size()) {
        projection.t1 = frameAxis(frames, projection.segment, Vec3(0., 1., 0.));
    } else {
        // Direction of the offset, or an arbitrary one if P is on the axis
        projection.t1 = P - projection.point;
        if (projection.t1.norm() < 1e-8) projection.t1 = Vec3(0., 1., 0.);
        projection.t1.normalize();
    }

    projection.t2 = cross(projection.t1, projection.axis);
    projection.t2.normalize();
    return projection;
}

}  // namespace

sofa::type::vector<CableProjection> projectOnCable(const VecVec3& points, const VecVec3& cable,
                                                   const Frames& frames, bool fixLastPoint) {
    sofa::type::vector<CableProjection> projections;
    projections.reserve(points.size());

    for (std::size_t i = 0; i < points.size(); i++) {
        if (fixLastPoint && i == points.size() - 1)
            projections.push_back(attachToLastNode(points[i], cable, frames));
        else
            projections.push_back(projectOnClosestSegment(points[i], cable, frames));
    }
    return projections;
}

}  // namespace Cosserat::mapping
