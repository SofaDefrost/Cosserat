/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 *                (c) 2006-2018 INRIA, USTL, UJF, CNRS, MGH                    *
 *                                                                             *
 * This library is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or (at     *
 * your option) any later version.                                             *
 *                                                                             *
 * This library is distributed in the hope that it will be useful, but WITHOUT *
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
 * for more details.                                                           *
 *                                                                             *
 * You should have received a copy of the GNU Lesser General Public License    *
 * along with this library; if not, write to the Free Software Foundation,     *
 * Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301 USA.          *
 *******************************************************************************
 *                           Plugin Cosserat    v1.0                           *
 *				                                                              *
 * This plugin is also distributed under the GNU LGPL (Lesser General          *
 * Public License) license with the same conditions than SOFA.                 *
 *                                                                             *
 * Contributors: Defrost team  (INRIA, University of Lille, CNRS,              *
 *               Ecole Centrale de Lille)                                      *
 *                                                                             *
 * Contact information: https://project.inria.fr/softrobot/contact/            *
 *                                                                             *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>
#include <liegroups/SE3.h>

#include <Eigen/Core>

namespace sofa::component::cosserat::utils
{

namespace detail {

template<typename Real>
using SE3 = sofa::component::cosserat::liegroups::SE3<Real>;

}  // namespace detail

/**
 * @brief Convert a raw Cosserat strain to its SE3 algebra tangent.
 *
 * The linear x component is a deviation from the nominal unit stretch.
 */
template<typename Real>
[[nodiscard]] Eigen::Matrix<Real, 6, 1> toCosseratTangent(
    Eigen::Matrix<Real, 6, 1> strain) noexcept
{
    constexpr Eigen::Index elongationIndex = 3;
    strain[elongationIndex] += Real(1);
    return strain;
}

/**
 * @brief Exponential map of a raw Cosserat strain over a given length.
 *
 * The strain layout is [φ; ρ], with angular strains first. The linear x
 * component ρx is a deviation from the nominal unit stretch along X. The
 * integrated algebra tangent is therefore ξ = [φ; ρ + e_x].
 *
 * The result is SE3<Real>::exp(length * ξ). SE3::exp dispatches to
 * computeExp, preserving its numerically stable small-angle path.
 *
 * @param strain Raw 6D Cosserat strain [φ, ρ].
 * @param length Arc length parameter for integration.
 * @return The corresponding SE3 element.
 */
template<typename Real>
[[nodiscard]] detail::SE3<Real> expCosserat(
    const Eigen::Matrix<Real, 6, 1>& strain,
    const typename detail::SE3<Real>::Scalar& length) noexcept
{
    return detail::SE3<Real>::exp(length * toCosseratTangent(strain));
}

}  // namespace sofa::component::cosserat::utils
