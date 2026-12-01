/******************************************************************************
 *                 SOFA, Simulation Open-Framework Architecture * (c) 2006
 *INRIA, USTL, UJF, CNRS, MGH                     *
 *                                                                             *
 * This program is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or (at     *
 * your option) any later version.                                             *
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT *
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
 * for more details.                                                           *
 *                                                                             *
 * You should have received a copy of the GNU Lesser General Public License    *
 * along with this program. If not, see <http://www.gnu.org/licenses/\>. *
 ******************************************************************************/
#pragma once

#include <Eigen/Geometry>
#include "LieGroup.h"
#include "Types.h"

namespace sofa::component::cosserat::liegroups {

	/**
	 * @brief Implementation of SO(3), the Special Orthogonal group in 3D
	 *
	 * This class implements the group of rotations in 3D space. Elements of SO(3)
	 * are represented internally using unit quaternions, which provide an efficient
	 * way to compose rotations and compute the exponential map.
	 *
	 * The Lie algebra so(3) consists of skew-symmetric 3×3 matrices, which can be
	 * identified with vectors in ℝ³ (angular velocity vectors).
	 *
	 * @tparam _Scalar The scalar type (must be a floating-point type)
	 */
	template<typename _Scalar>
	class SO3 : public LieGroup<SO3<_Scalar>, _Scalar, 3, 3, 3> {
	public:
		using Base = LieGroup<SO3<_Scalar>, _Scalar, 3, 3, 3>;
		using Scalar = typename Base::Scalar;
		using Vector = typename Base::Vector;
		using Matrix = typename Base::Matrix;
		using TangentVector = typename Base::TangentVector;
		using AdjointMatrix = typename Base::AdjointMatrix;

		using Quaternion = Eigen::Quaternion<Scalar>;
		static constexpr int Dim = Base::Dim;

		/**
		 * @brief Default constructor creates identity rotation.
		 * Initializes the quaternion to identity.
		 */
		SO3() : m_quat(Quaternion::Identity()) {}

		/**
		 * @brief Construct from angle-axis representation.
		 * @param angle Rotation angle in radians.
		 * @param axis Unit vector representing rotation axis.
		 */
		SO3(const Scalar &angle, const Vector &axis) : m_quat(Eigen::AngleAxis<Scalar>(angle, axis.normalized())) {}

		/**
		 * @brief Construct from quaternion.
		 * The input quaternion will be normalized.
		 * @param quat Unit quaternion.
		 */
		explicit SO3(const Quaternion &quat) : m_quat(quat.normalized()) {}

		/**
		 * @brief Construct from rotation matrix.
		 * The quaternion built from the matrix is normalised, so a matrix that is only orthonormal up to
		 * rounding (accumulated product, single precision input) still gives a unit quaternion.
		 * @param mat 3x3 rotation matrix.
		 */
		explicit SO3(const Matrix &mat) : m_quat(Quaternion(mat).normalized()) {}

        private:
                friend Base;
                /**
                 * @brief Composes this rotation with another.
                 * @param other The other SO3 rotation.
                 * @return The composed SO3 rotation.
                 */
                SO3 computeCompose(const SO3 &other) const noexcept { return SO3(m_quat * other.m_quat); }

                /**
                 * @brief Computes the inverse element (opposite rotation).
                 * This is a CRTP-required method.
                 * @return The inverse SO3 rotation.
                 */
                SO3 computeInverse() const { return SO3(m_quat.conjugate()); }


		/**
		 * @brief Computes the exponential map from Lie algebra so(3) to SO(3).
		 * This is a CRTP-required method.
		 * @param omega Angular velocity vector in ℝ³.
		 * @return The corresponding SO3 element.
		 */
		static SO3 computeExp(const TangentVector &omega) noexcept { return expImpl(omega); }


		/**
		 * @brief Computes the logarithmic map from SO(3) to Lie algebra so(3).
		 * This is a CRTP-required method.
		 *
		 * For small rotations (θ < ε) we use the first-order quaternion approximation
		 *   ω ≈ 2 · (qx, qy, qz)
		 * which is valid as long as qw ≥ 0 (the case ensured by Eigen::AngleAxis(quat)
		 * normalising the quaternion onto the qw ≥ 0 hemisphere at construction).
		 *
		 * @return Angular velocity vector in ℝ³.
		 */
		TangentVector computeLog() const {
			// Extract angle-axis representation. Eigen::AngleAxis(quat) returns
			// angle ∈ [0, π] (handles the antipodal quaternion automatically).
			Eigen::AngleAxis<Scalar> aa(m_quat);
			const Scalar theta = aa.angle();

			if (theta < Types<Scalar>::epsilon()) {
				// First-order approximation. Use the SIGN of qw to remain on the
				// correct hemisphere (Eigen does it for the general branch via
				// aa.axis(), but here we bypass it).
				const Scalar s = (m_quat.w() >= Scalar(0)) ? Scalar(2) : Scalar(-2);
				return Vector(m_quat.x() * s, m_quat.y() * s, m_quat.z() * s);
			}

			return aa.axis() * theta;
		}

		/**
		 * @brief Computes the adjoint representation of the group element.
		 * This is a CRTP-required method.
		 * @return The adjoint matrix representing the action on the Lie algebra.
		 */
		AdjointMatrix computeAdjoint() const noexcept { return matrix(); }

		/**
		 * @brief Computes the group action on a point (rotates the point).
		 * This is a CRTP-required method.
		 * @param point The point to transform.
		 * @return The transformed point.
		 */
		Vector computeAction(const Vector &point) const noexcept { return m_quat * point; }

		/**
		 * @brief Computes if this element is approximately equal to another.
		 * This is a CRTP-required method.
		 * @param other Another element of the same Lie group.
		 * @param eps Tolerance for comparison (optional).
		 * @return true if elements are approximately equal.
		 */
		bool computeIsApprox(const SO3 &other, const Scalar &eps = Types<Scalar>::tolerance()) const noexcept {
			// Handle antipodal representation of same rotation
			return m_quat.coeffs().isApprox(other.m_quat.coeffs(), eps) ||
				   m_quat.coeffs().isApprox(-other.m_quat.coeffs(), eps);
		}

		/**
		 * @brief Checks if the current SO3 element is valid.
		 * @return True if the quaternion is normalized.
		 */
		bool computeIsValid() const noexcept { return std::abs(m_quat.norm() - Scalar(1)) < Scalar(1e-4); }

		/**
		 * @brief Normalizes the SO3 element.
		 * Normalizes the internal quaternion.
		 */
		void computeNormalize() noexcept { m_quat.normalize(); }

		/**
		 * @brief Computes the identity element of the group.
		 * This is a CRTP-required method.
		 * @return The identity element.
		 */
		static SO3 computeIdentity() noexcept { return SO3(); }

		/**
		 * @brief Generates a random SO3 element.
		 * @tparam Generator The type of the random number generator.
		 * @param gen The random number generator.
		 * @return A random SO3 element.
		 */
		template<typename Generator>
		static SO3 computeRandom(Generator &gen) {
			// Haar-distributed rotation: a unit quaternion with independent standard normal
			// components is uniform on S^3, hence uniform on SO(3). (A uniform angle about a uniform
			// axis is not: it over-represents small rotations, mean angle 1.57 instead of 2.21.)
			std::normal_distribution<Scalar> dist(Scalar(0), Scalar(1));
			Quaternion q(dist(gen), dist(gen), dist(gen), dist(gen));
			if (q.norm() < Types<Scalar>::epsilon()) {
				return SO3();
			}
			return SO3(q);
		}

                /**
                 * @brief Adjoint representation of Lie algebra element.
                 * This is a CRTP-required method (used by LieGroup::ad).
                 * @param v Element of the Lie algebra in vector form.
                 * @return Matrix representing the adjoint action.
                 */
                static AdjointMatrix computeAd(const TangentVector &v);

                        /// SO(3) Jacobians of the exponential map (Solà et al. 2021, eq. 143-144).
                        /// CRTP hooks used by LieGroup::leftJacobian / rightJacobian / *Inverse.
                static AdjointMatrix computeRightJacobian(const TangentVector &omega) noexcept;
                static AdjointMatrix computeLeftJacobian(const TangentVector &omega) noexcept;
                static AdjointMatrix computeRightJacobianInverse(const TangentVector &omega) noexcept;
                static AdjointMatrix computeLeftJacobianInverse(const TangentVector &omega) noexcept;

                /**
                 * @brief Convert vector to skew-symmetric matrix (hat operator).
                 * @param v Vector in ℝ³.
                 * @return 3x3 skew-symmetric matrix.
                 */
                static Matrix computeHat(const TangentVector &v) noexcept {
                    Matrix Omega;
                    Omega << 0, -v[2], v[1], v[2], 0, -v[0], -v[1], v[0], 0;
                    return Omega;
                }

                /**
                 * @brief Convert skew-symmetric matrix to vector (vee operator).
                 * @param Omega 3x3 skew-symmetric matrix.
                 * @return Vector in ℝ³.
                 */
                static TangentVector computeVee(const Matrix &Omega) noexcept {
                    return TangentVector(Omega(2, 1), Omega(0, 2), Omega(1, 0));
                }

                /**
                 * @brief Print the SO3 element to an output stream.
                 * This method is required by the LieGroup CRTP interface.
                 * @param os Output stream to write to.
                 * @return Reference to the output stream.
                 */
                std::ostream &print(std::ostream &os) const {
                    os << "SO3(quat=[" << m_quat.w() << ", " << m_quat.x() << ", " << m_quat.y() << ", " << m_quat.z() << "])";
                    return os;
                }


               public:
		/**
		 * @brief Get the dimension of the Lie algebra (3 for SO(3)).
		 * @return The dimension of the Lie algebra.
		 */
		static constexpr int algebraDimension() { return 3; }

		/**
		 * @brief Get the dimension of the space the group acts on (3 for SO(3)).
		 * @return The dimension of the action space.
		 */
		static constexpr int actionDimension() { return 3; }

		/**
		 * @brief Compute distance between two rotations using the geodesic metric.
		 * @param other Another element of the same Lie group.
		 * @return A scalar representing the distance.
		 */
		Scalar distance(const SO3 &other) const noexcept;

		/**
		 * @brief Interpolate between two rotations using SLERP.
		 * @param other Target group element.
		 * @param t Interpolation parameter between 0 and 1.
		 * @return Interpolated group element.
		 */
		SO3 interpolate(const SO3 &other, const Scalar &t) const noexcept;

		/**
		 * @brief Baker-Campbell-Hausdorff formula for so(3).
		 * @param v First tangent vector.
		 * @param w Second tangent vector.
		 * @param order Order of approximation (1-5, default: 2).
		 * @return Tangent vector approximating log(exp(v)*exp(w)).
		 */
		static TangentVector BCH(const TangentVector &v, const TangentVector &w, int order = 2);

		/**
		 * @brief Differential of the exponential map (right Jacobian, as LieGroup::dexp and SE3::dexp).
		 * @param v Tangent vector.
		 * @return Matrix representing the differential of exp at v.
		 */
		static AdjointMatrix dexp(const TangentVector &v);

		/**
		 * @brief Differential of the logarithm map (inverse right Jacobian at log(this), as LieGroup::dlog).
		 * @return Matrix representing the differential of log at the current point.
		 */
		AdjointMatrix dlog() const;

       public:
	/**
	 * @brief Compute the Jacobian of group composition.
	 * 
	 * For g = this * h, computes:
	 * - J_left = ∂g/∂this (in tangent space)
	 * - J_right = ∂g/∂h (in tangent space)
	 * 
	 * Right perturbation g exp(δ) (the convention of every Jacobian of this class and of dexp/dlog):
	 * (R exp(δ) S) = R S exp(Ad_{S⁻¹} δ)
	 * 
	 * @param other The other SO3 element h
	 * @return Pair of Jacobians (J_left, J_right)
	 */
	std::pair<AdjointMatrix, AdjointMatrix> composeJacobians(const SO3 &other) const noexcept {
		// For SO(3):
		// Left Jacobian: ∂(R*S)/∂R = Ad_S^{-1} = S^T
		// Right Jacobian: ∂(R*S)/∂S = I
		AdjointMatrix J_left = other.matrix().transpose();  // Ad_{h^{-1}}
		AdjointMatrix J_right = AdjointMatrix::Identity();
		return {J_left, J_right};
	}

	/**
	 * @brief Compute the Jacobian of the inverse operation.
	 * 
	 * For R^{-1}, computes ∂(R^{-1})/∂R in the tangent space, right perturbation R exp(δ):
	 * (R exp(δ))^{-1} = exp(-δ) R^{-1} = R^{-1} exp(-Ad_R δ), so ∂R^{-1}/∂R = -Ad_R = -R.
	 *
	 * @return Jacobian matrix
	 */
	AdjointMatrix inverseJacobian() const noexcept {
		// ∂R^{-1}/∂R = -Ad_R = -R (right perturbation)
		return -matrix();
	}

	/**
	 * @brief Compute the Jacobian of the group action on a point.
	 * 
	 * For y = R*p, computes:
	 * - ∂y/∂R (R perturbed on the right, R exp(δ)): 3x3 matrix
	 * - ∂y/∂p: 3x3 matrix (rotation matrix itself)
	 * 
	 * @param point The point p ∈ ℝ³
	 * @return Pair of Jacobians (∂y/∂R, ∂y/∂p)
	 */
	std::pair<Matrix, Matrix> actionJacobians(const Vector &point) const noexcept {
		// For perturbation R_δ = R * exp(δ):
		// (R * exp(δ)) * p ≈ R*p + R (δ × p)
		// So: ∂(R*p)/∂δ = -R [p]×
		Matrix J_wrt_rotation = -matrix() * computeHat(point);
		
		// ∂(R*p)/∂p = R
		Matrix J_wrt_point = matrix();
		
		return {J_wrt_rotation, J_wrt_point};
	}

	/**
	 * @brief Compute only the Jacobian w.r.t. rotation for action.
	 * Convenience method when only rotation jacobian is needed.
	 * 
	 * @param point The point p ∈ ℝ³
	 * @return Jacobian ∂(R*p)/∂R
	 */
	Matrix actionJacobianRotation(const Vector &point) const noexcept {
		return -matrix() * computeHat(point);
	}

	/**
	 * @brief Compute only the Jacobian w.r.t. point for action.
	 * This is simply the rotation matrix.
	 * 
	 * @param point The point p ∈ ℝ³ (unused, included for API consistency)
	 * @return Jacobian ∂(R*p)/∂p = R
	 */
	Matrix actionJacobianPoint([[maybe_unused]] const Vector &point) const noexcept {
		return matrix();
	}

    public:
		/**
		 * @brief Get the rotation matrix representation.
		 * @return The 3x3 rotation matrix.
		 */
		Matrix matrix() const { return m_quat.toRotationMatrix(); }

		/**
		 * @brief Get the quaternion representation.
		 * @return A const reference to the unit quaternion representing the rotation.
		 */
		const Quaternion &quaternion() const { return m_quat; }

		/**
		 * @brief Convert to angle-axis representation.
		 * @return The Eigen AngleAxis representation.
		 */
		Eigen::AngleAxis<Scalar> angleAxis() const { return Eigen::AngleAxis<Scalar>(m_quat); }

		/**
		 * @brief Exponential map using Cosserat-style Taylor expansion.
		 * This method uses a 3rd-order Taylor expansion similar to Cosserat rod theory.
		 * @param strain Angular strain rate vector in ℝ³.
		 * @param length Integration length parameter.
		 * @return The corresponding SO3 element.
		 */
		static SO3 expCosserat(const TangentVector &strain, const Scalar &length) noexcept {
			const TangentVector omega = strain * length; // Total rotation vector
			const Scalar theta = strain.norm();

			if (theta <= Types<Scalar>::epsilon()) {
				// First-order approximation: R ≈ I + length * [strain]×
				const TangentVector scaled_strain = strain * length;
				return SO3(Quaternion(Scalar(1), scaled_strain.x() * Scalar(0.5), scaled_strain.y() * Scalar(0.5),
									  scaled_strain.z() * Scalar(0.5)));
			}

			// Cosserat-style coefficients
			const Scalar s_theta = length * theta;
			const Scalar theta2 = theta * theta;
			const Scalar theta3 = theta2 * theta;

			const Scalar scalar1 = (Scalar(1) - std::cos(s_theta)) / theta2;
			const Scalar scalar2 = (s_theta - std::sin(s_theta)) / theta3;

			// Build antisymmetric matrix [strain]×
			Matrix strain_hat = computeHat(strain);

			// Compute strain_hat²
			Matrix strain_hat2 = strain_hat * strain_hat;

			// Compute strain_hat³
			Matrix strain_hat3 = strain_hat2 * strain_hat;

			// Taylor expansion: R = I + length*[strain]× + scalar1*[strain]×² + scalar2*[strain]×³
			Matrix rotation_matrix =
					Matrix::Identity() + length * strain_hat + scalar1 * strain_hat2 + scalar2 * strain_hat3;

			// Convert rotation matrix to quaternion
			return SO3(matrixToQuaternion(rotation_matrix));
		}

	private:
		/**
		 * @brief Convert a 3x3 rotation matrix to quaternion.
		 * @param R 3x3 rotation matrix.
		 * @return Corresponding quaternion.
		 */
		static Quaternion matrixToQuaternion(const Matrix &R) noexcept {
			// Shepperd's method for robust matrix to quaternion conversion
			const Scalar trace = R.trace();
			Scalar w, x, y, z;

			if (trace > Scalar(0)) {
				const Scalar s = std::sqrt(trace + Scalar(1)) * Scalar(2); // s = 4 * w
				w = Scalar(0.25) * s;
				x = (R(2, 1) - R(1, 2)) / s;
				y = (R(0, 2) - R(2, 0)) / s;
				z = (R(1, 0) - R(0, 1)) / s;
			} else if (R(0, 0) > R(1, 1) && R(0, 0) > R(2, 2)) {
				const Scalar s = std::sqrt(Scalar(1) + R(0, 0) - R(1, 1) - R(2, 2)) * Scalar(2); // s = 4 * x
				w = (R(2, 1) - R(1, 2)) / s;
				x = Scalar(0.25) * s;
				y = (R(0, 1) + R(1, 0)) / s;
				z = (R(0, 2) + R(2, 0)) / s;
			} else if (R(1, 1) > R(2, 2)) {
				const Scalar s = std::sqrt(Scalar(1) + R(1, 1) - R(0, 0) - R(2, 2)) * Scalar(2); // s = 4 * y
				w = (R(0, 2) - R(2, 0)) / s;
				x = (R(0, 1) + R(1, 0)) / s;
				y = Scalar(0.25) * s;
				z = (R(1, 2) + R(2, 1)) / s;
			} else {
				const Scalar s = std::sqrt(Scalar(1) + R(2, 2) - R(0, 0) - R(1, 1)) * Scalar(2); // s = 4 * z
				w = (R(1, 0) - R(0, 1)) / s;
				x = (R(0, 2) + R(2, 0)) / s;
				y = (R(1, 2) + R(2, 1)) / s;
				z = Scalar(0.25) * s;
			}

			return Quaternion(w, x, y, z);
		}
	public:
		/**
		 * @brief Utility method: Cosserat exponential with combined omega parameter.
		 * This provides the same interface as the original Rodrigues method.
		 * @param omega Total rotation vector (strain * length).
		 * @return The corresponding SO3 element.
		 */
		static SO3 expCosseratFromOmega(const TangentVector &omega) noexcept {
			// Assume unit length for direct omega input
			return expCosserat(omega, Scalar(1));
		}

	private:
		Quaternion m_quat; ///< Unit quaternion representing the rotation
		/**
		 * @brief Internal implementation of the exponential map.
		 * @param omega Angular velocity vector in ℝ³.
		 * @return The corresponding SO3 element.
		 */
		static SO3 expImpl(const TangentVector &omega) noexcept {
			const Scalar theta = omega.norm();

			if (theta < Types<Scalar>::epsilon()) {
				// For small rotations, use first-order approximation
				return SO3(Quaternion(Scalar(1), omega.x() * Scalar(0.5), omega.y() * Scalar(0.5),
									  omega.z() * Scalar(0.5)));
			}

			// Use Rodrigues' formula
			const Vector axis = omega / theta;
			const Scalar half_theta = theta * Scalar(0.5);
			const Scalar sin_half_theta = std::sin(half_theta);

			return SO3(Quaternion(std::cos(half_theta), axis.x() * sin_half_theta, axis.y() * sin_half_theta,
								  axis.z() * sin_half_theta));
		}
	};

// ── Convenience type aliases ──────────────────────────────────────────────────
using SO3d = SO3<double>;
using SO3f = SO3<float>;

// ── Stream operators (required by sofa::type::vector<SO3>) ───────────────────
//
// Serialisation format: rotation vector ω ∈ so(3) ≅ ℝ³  (3 scalars)
//
//   write : ω = log(R)          (axis * angle, zero for identity)
//   read  : R = exp(ω)
//
// This is the natural parametrisation for a Lie group element:
//   • minimal (3 parameters for 3 DOF)
//   • identity = "0 0 0"
//   • consistent with the log/exp API already used throughout the codebase
//   • independent of the internal quaternion representation

/**
 * @brief Output operator: writes the SO3 element as its rotation vector ω = log(R) ∈ ℝ³.
 *
 * Format: "ωx ωy ωz"   (space-separated doubles)
 * Identity rotation:  "0 0 0"
 */
template <typename Scalar>
inline std::ostream& operator<<(std::ostream& os, const SO3<Scalar>& R) {
    const auto omega = R.log();   // TangentVector = Eigen::Vector3<Scalar>
    return os << omega.x() << " " << omega.y() << " " << omega.z();
}

/**
 * @brief Input operator: reads a rotation vector ω ∈ ℝ³ and constructs R = exp(ω).
 *
 * Format: "ωx ωy ωz"
 * Identity rotation:  "0 0 0"
 */
template <typename Scalar>
inline std::istream& operator>>(std::istream& is, SO3<Scalar>& R) {
    Scalar wx{}, wy{}, wz{};
    is >> wx >> wy >> wz;
    R = SO3<Scalar>::exp(typename SO3<Scalar>::TangentVector(wx, wy, wz));
    return is;
}

} // namespace sofa::component::cosserat::liegroups

// Out-of-line definitions (distance, interpolate, BCH, dexp, dlog, Jacobians).
#include "SO3.inl"

