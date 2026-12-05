#pragma once

/**
 * @file TwoNodeElement.h
 * @brief What the mappings from nodal poses to element strains share.
 *
 * Used by Frames2StrainCosseratMapping (constant strain, β = 0) and LinearStrainElementMapping
 * (linear strain). Both evaluate liegroups/LinearStrainElement.h, whose Jacobians are expressed in
 * the body frame of each node; TwoNodeElement turns them into products with SOFA world-frame
 * velocities and forces.
 */

#include <Cosserat/mapping/SofaLieGroupsUtils.h>
#include <liegroups/LinearStrainElement.h>
#include <sofa/type/Vec.h>

#include <Eigen/Dense>

namespace Cosserat::mapping {

	/// Components of a SOFA vector or rigid derivative of size 6 at most, padded with zeros.
	template<class T>
	[[nodiscard]] inline Eigen::Matrix<double, 6, 1> toVec6(const T &v) {
		static_assert(T::total_size <= 6, "toVec6: at most 6 components");
		Eigen::Matrix<double, 6, 1> e = Eigen::Matrix<double, 6, 1>::Zero();
		for (int k = 0; k < static_cast<int>(T::total_size); ++k)
			e[k] = v[k];
		return e;
	}

	/// Writes the first components of x into a SOFA vector or rigid derivative of size 6 at most.
	/// With a Vec3 strain, only the angular part [κ] is kept.
	template<class T>
	inline void fromVec6(const Eigen::Matrix<double, 6, 1> &x, T &v) {
		static_assert(T::total_size <= 6, "fromVec6: at most 6 components");
		for (int k = 0; k < static_cast<int>(T::total_size); ++k)
			v[k] = x[k];
	}

	/**
	 * @brief Linearisation of a rod element joining two Rigid3 nodes a and b.
	 *
	 * Ja and Jb map the SOFA world-frame velocity [v ; ω] of each node to the rate of the element
	 * strain: J_a = J₁ P(R_a)ᵀ and J_b = J₂ P(R_b)ᵀ, with P(R) = [[0 R],[R 0]] and J₁, J₂ the body
	 * Jacobians of LinearStrainElement.
	 */
	struct TwoNodeElement {
		using Kernel = sofa::component::cosserat::liegroups::LinearStrainElement<double>;
		using Vec6 = Kernel::Vec6;
		using Mat6 = Kernel::Mat6;

		unsigned int a = 0;
		unsigned int b = 0;
		Mat6 Ja = Mat6::Zero();
		Mat6 Jb = Mat6::Zero();

		/// @param k kinematics of the element; Ra, Rb are the rotations of the nodes it was evaluated at.
		[[nodiscard]] static TwoNodeElement make(unsigned int a, unsigned int b, const Kernel::Kinematics &k,
												 const Eigen::Matrix3d &Ra, const Eigen::Matrix3d &Rb) {
			TwoNodeElement element;
			element.a = a;
			element.b = b;
			element.Ja = k.J1 * worldToBody(Ra);
			element.Jb = k.J2 * worldToBody(Rb);
			return element;
		}

		/// J_a v_a + J_b v_b
		template<class VecDeriv>
		[[nodiscard]] Vec6 strainRate(const VecDeriv &velocities) const {
			return Ja * toVec6(velocities[a]) + Jb * toVec6(velocities[b]);
		}

		/// f_a += J_aᵀ λ and f_b += J_bᵀ λ
		template<class VecDeriv>
		void addForces(const Vec6 &lambda, VecDeriv &forces) const {
			const Vec6 fa = Ja.transpose() * lambda;
			const Vec6 fb = Jb.transpose() * lambda;
			for (int k = 0; k < 6; ++k) {
				forces[a][k] += fa[k];
				forces[b][k] += fb[k];
			}
		}

		/// Adds J_aᵀ λ and J_bᵀ λ to the columns a and b of a constraint row.
		template<class RowIterator>
		void addConstraint(const Vec6 &lambda, RowIterator &row) const {
			sofa::type::Vec<6, SReal> fa, fb;
			fromVec6(Ja.transpose() * lambda, fa);
			fromVec6(Jb.transpose() * lambda, fb);
			row.addCol(a, fa);
			row.addCol(b, fb);
		}

	private:
		/// P(R)ᵀ: world velocity [v ; ω] -> body twist [ω_b ; v_b].
		[[nodiscard]] static Mat6 worldToBody(const Eigen::Matrix3d &R) {
			Mat6 P = Mat6::Zero();
			P.template block<3, 3>(0, 3) = R.transpose();
			P.template block<3, 3>(3, 0) = R.transpose();
			return P;
		}
	};

} // namespace Cosserat::mapping
