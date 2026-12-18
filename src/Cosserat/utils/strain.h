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

namespace cosserat::utils
{

namespace { using sofa::component::cosserat::liegroups::SE3; }

/**
 * @brief Exponential map from se(3) to SE(3) using Cosserat-style approach.
 *
 * CONVENTION STRAIN COSSERAT:
 * strain = [φx, φy, φz, ρx, ρy, ρz]ᵀ ∈ ℝ⁶
 *   - φ = [φx, φy, φz] (head<3>) : Angular strain (rotation)
 *     φx = torsion, φy = bending Y, φz = bending Z
 *   - ρ = [ρx, ρy, ρz] (tail<3>) : Linear strain (translation)
 *     ρx = elongation, ρy = shearing Y, ρz = shearing Z
 *
 * NOTE: ρx is a DEVIATION from nominal elongation 1.0 along X-axis.
 * The actual translation in buildXiHat is [1+ρx, ρy, ρz].
 * See STRAIN_CONVENTION.md for detailed explanation.
 *
 * For ξ = [φ, ρ]ᵀ ∈ se(3):
 *
 * T = exp(s·ξ̂) with ξ̂ = hat([φ ; ρ + e_x]) = I₄ + s·ξ̂ + α·ξ̂² + β·ξ̂³ (closed form, evaluated
 * through computeExp for numerical stability at small ‖φ‖) where α = (1-cos(s‖φ‖))/‖φ‖², β =
 * (s‖φ‖-sin(s‖φ‖))/‖φ‖³
 *
 * @param strain 6D strain vector [φ, ρ]ᵀ (angular and linear strain rates).
 * @param length Arc length parameter for integration.
 * @return The corresponding SE3 element.
 */
template<class Real>
static SE3<Real> expCosserat(const typename SE3<Real>::TangentVector& strain, const typename SE3<Real>::Scalar& length) noexcept {
    // exp(length * (strain + [0 ; e_x])): the rod is at unit stretch when rho = 0, hence the +1
    // on the x component of the linear part. Going through the cancellation-free computeExp
    // replaces the series I + sξ̂ + αξ̂² + βξ̂³ whose α = (1-cos(s‖φ‖))/‖φ‖² and β =
    // (s‖φ‖-sin(s‖φ‖))/‖φ‖³ multiply matrices holding the O(1) unit stretch: with ‖φ‖ = 1e-9
    // the translation was off by 4.6e-10.
    typename SE3<Real>::TangentVector xi = strain;
    xi[3] += typename SE3<Real>::Scalar(1);
    return SE3<Real>::exp(length * xi);
}

}  // namespace Cosserat
