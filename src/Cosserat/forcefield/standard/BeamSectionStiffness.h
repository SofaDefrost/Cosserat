#pragma once

/**
 * @file BeamSectionStiffness.h
 * @brief 6x6 stiffness of a beam cross-section, ξ = [κ ; ν], rod axis along x.
 *
 * Shared by BeamHookeLawForceField<Vec6> and the force fields acting directly on the frames, so that
 * both give the same material law.
 */

#include <sofa/type/Mat.h>

namespace sofa::component::forcefield {

	/// K = diag(GJ, EIy, EIz, EA, GA, GA)
	template<class Real>
	[[nodiscard]] sofa::type::Mat<6, 6, Real> beamInertiaStiffness66(Real GI, Real EIy, Real EIz, Real EA, Real GA) {
		sofa::type::Mat<6, 6, Real> K;
		K.clear();
		K[0][0] = GI;
		K[1][1] = EIy;
		K[2][2] = EIz;
		K[3][3] = EA;
		K[4][4] = GA;
		K[5][5] = GA;
		return K;
	}

	/// Stiffness of an isotropic section of area A, torsion constant J and second moments Iy, Iz.
	template<class Real>
	[[nodiscard]] sofa::type::Mat<6, 6, Real> beamSectionStiffness66(Real E, Real nu, Real J, Real Iy, Real Iz,
																	Real area) {
		const Real G = E / (2.0 * (1.0 + nu));
		return beamInertiaStiffness66<Real>(G * J, E * Iy, E * Iz, E * area, G * area);
	}

} // namespace sofa::component::forcefield
