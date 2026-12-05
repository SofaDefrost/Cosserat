#pragma once

/**
 * @file BaseCosseratFramesForceField.h
 * @brief Elastic rod elements acting directly on Rigid3 frames, without any mapping.
 *
 * An element joins two frames a and b. Its strain is a function of g_a⁻¹ g_b only, hence invariant
 * under a rigid motion of the pair: with SOFA world-frame velocities [v ; ω],
 *
 *     J_a = −J_b T,     T = [[I, −[d]×], [0, I]],     d = p_b − p_a                       (1)
 *
 * (T v_a is the velocity b would have if it moved rigidly with a). So an element is entirely
 * described by what it does on b, in the relative velocity v_b − T v_a:
 *
 *     w = J_bᵀ σ        wrench   (σ: gradient of the element energy w.r.t. its strain)
 *     M = J_bᵀ C J_b    stiffness (C: 6x6 strain-space tangent, Gauss–Newton)
 *
 *     f_b = −w,  f_a = Tᵀ w
 *     K_bb = M,  K_ab = −Tᵀ M,  K_ba = K_abᵀ,  K_aa = Tᵀ M T
 *
 * Derived classes compute w and M of one element (see computeElement); each element is computed
 * independently of the others. With elements joining consecutive frames, the assembled matrix is
 * block tridiagonal (BTDLinearSolver<BTDMatrix6d>).
 */

#include <Cosserat/config.h>
#include <Cosserat/forcefield/standard/BaseBeamForceField.h>
#include <Cosserat/mapping/SofaLieGroupsUtils.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/type/RGBAColor.h>
#include <sofa/type/Vec.h>
#include <sofa/type/fixed_array.h>

#include <Eigen/Dense>
#include <vector>

namespace sofa::component::forcefield {

	class SOFA_COSSERAT_API BaseCosseratFramesForceField : public BaseBeamForceField<sofa::defaulttype::Rigid3Types> {
	public:
		SOFA_ABSTRACT_CLASS(BaseCosseratFramesForceField,
							SOFA_TEMPLATE(BaseBeamForceField, sofa::defaulttype::Rigid3Types));

		using DataTypes = sofa::defaulttype::Rigid3Types;
		using Inherit = BaseBeamForceField<DataTypes>;
		using Real = DataTypes::Real;
		using Coord = DataTypes::Coord;
		using Deriv = DataTypes::Deriv;
		using VecCoord = DataTypes::VecCoord;
		using VecDeriv = DataTypes::VecDeriv;
		using DataVecCoord = sofa::Data<VecCoord>;
		using DataVecDeriv = sofa::Data<VecDeriv>;

		using Edge = sofa::type::fixed_array<unsigned int, 2>;
		using SofaVec6 = sofa::type::Vec<6, Real>;
		using SofaMat66 = sofa::type::Mat<6, 6, Real>;

		using SE3Type = Cosserat::mapping::SE3Lie;
		using Vector3 = Eigen::Vector3d;
		using Vector6 = Eigen::Matrix<double, 6, 1>;
		using Matrix3 = Eigen::Matrix3d;
		using Matrix6 = Eigen::Matrix<double, 6, 6>;

		// ── Data ────────────────────────────────────────────────────────────
		/// Frame pairs (a, b) of the elements. Empty: the chain (0,1), (1,2), ...
		sofa::Data<sofa::type::vector<Edge>> d_elements;
		/// Rest strains ξ₀ = [κ ; ν] (a straight unstretched rod has ν = (1, 0, 0)), one per element
		/// or a single one for all. Empty: computed from the rest positions of the frames.
		sofa::Data<sofa::type::vector<SofaVec6>> d_restStrain;
		/// Material, as in BeamHookeLawForceField<Vec6>.
		sofa::Data<bool> d_variantSections;
		sofa::Data<sofa::type::vector<Real>> d_youngModulusList;
		sofa::Data<sofa::type::vector<Real>> d_poissonRatioList;
		sofa::Data<bool> d_useInertiaParams;
		sofa::Data<Real> d_GI;
		sofa::Data<Real> d_GA;
		sofa::Data<Real> d_EA;
		sofa::Data<Real> d_EIy;
		sofa::Data<Real> d_EIz;
		/// Output: strain of each element at the last force computation.
		sofa::Data<sofa::type::vector<SofaVec6>> d_strain;
		sofa::Data<sofa::type::RGBAColor> d_color;

		// ── BaseObject ──────────────────────────────────────────────────────
		void init() override;
		void reinit() override;
		void reset() override;
		void draw(const sofa::core::visual::VisualParams *vparams) override;

		// ── ForceField ──────────────────────────────────────────────────────
		using Inherit::addKToMatrix;
		using Inherit::getPotentialEnergy;

		void addForce(const sofa::core::MechanicalParams *mparams, DataVecDeriv &f, const DataVecCoord &x,
					  const DataVecDeriv &v) override;
		void addDForce(const sofa::core::MechanicalParams *mparams, DataVecDeriv &df,
					   const DataVecDeriv &dx) override;
		void buildStiffnessMatrix(sofa::core::behavior::StiffnessMatrix *matrix) override;
		void buildDampingMatrix(sofa::core::behavior::DampingMatrix * /*matrix*/) override {}
		void addKToMatrix(sofa::linearalgebra::BaseMatrix *matrix, SReal kFact, unsigned int &offset) override;
		SReal getPotentialEnergy(const sofa::core::MechanicalParams *mparams, const DataVecCoord &x) const override;

		[[nodiscard]] std::size_t getNbElements() const { return m_elements.size(); }

	protected:
		BaseCosseratFramesForceField();
		~BaseCosseratFramesForceField() override = default;

		/// Constant description of an element.
		struct Element {
			unsigned int a = 0;
			unsigned int b = 0;
			double length = 0.0;
			Matrix6 stiffness = Matrix6::Zero(); ///< section stiffness K
			Vector6 restStrain = Vector6::Zero();
		};

		/// Linearisation of an element at the last evaluation, see the file documentation.
		struct ElementTangent {
			Vector3 lever = Vector3::Zero(); ///< d = p_b − p_a
			Vector6 wrench = Vector6::Zero(); ///< w
			Matrix6 stiffness = Matrix6::Zero(); ///< M
			Vector6 strain = Vector6::Zero();
		};

		// ── What a derived element provides ─────────────────────────────────
		/// Checks and sizes the data of the derived class once the elements are known.
		virtual bool initElementData() { return true; }
		/// Rest strain of element e between two rest poses.
		virtual Vector6 restStrainFromPoses(std::size_t e, const SE3Type &ga, const SE3Type &gb) const = 0;
		/// Called before the elements are evaluated at (x, v).
		virtual void beginEvaluation(const VecCoord & /*x*/, const VecDeriv & /*v*/) {}
		/// Fills wrench, stiffness and strain of element e. Must only modify data owned by element e.
		virtual void computeElement(std::size_t e, const SE3Type &ga, const SE3Type &gb, ElementTangent &out) = 0;
		/// Called after all the elements have been evaluated.
		virtual void endEvaluation() {}
		/// Called when the current linearisation enters a linear system (addDForce or assembly).
		virtual void tangentUsed() {}
		/// Called before computing the energy at x.
		virtual void beginEnergy(const VecCoord & /*x*/) const {}
		virtual double computeElementEnergy(std::size_t e, const SE3Type &ga, const SE3Type &gb) const = 0;

		/// J_b: world velocity [v ; ω] of b -> strain rate, from J₂ (body Jacobian of liegroups),
		/// that is J₂ P(R_b)ᵀ with P(R) = [[0 R],[R 0]].
		static Matrix6 worldJacobian(const Matrix6 &J2, const Matrix3 &Rb) {
			const Matrix3 Rt = Rb.transpose();
			Matrix6 J;
			J.template block<3, 3>(0, 0).noalias() = J2.template block<3, 3>(0, 3) * Rt;
			J.template block<3, 3>(3, 0).noalias() = J2.template block<3, 3>(3, 3) * Rt;
			J.template block<3, 3>(0, 3).noalias() = J2.template block<3, 3>(0, 0) * Rt;
			J.template block<3, 3>(3, 3).noalias() = J2.template block<3, 3>(3, 0) * Rt;
			return J;
		}

		/// v_b − T v_a for two world twists [v ; ω], see Eq. (1) of the file documentation.
		static Vector6 relativeTwist(const Vector6 &va, const Vector6 &vb, const Vector3 &lever) {
			Vector6 r = vb - va;
			r.template head<3>() -= va.template tail<3>().cross(lever);
			return r;
		}

		/// Positions bitwise equal.
		static bool samePositions(const VecCoord &x, const VecCoord &y);

		[[nodiscard]] bool isReady() const { return m_ready; }
		[[nodiscard]] const std::vector<Element> &elements() const { return m_elements; }
		/// Forgets the current linearisation: the next use of the tangent evaluates it again.
		void invalidateLinearisation() { m_linearised = false; }

	private:
		bool setupElements();
		bool setupStiffness();
		void updateRestStrains(bool force);
		void checkLinearSolver();
		/// Evaluates every element at (x, v).
		void evaluate(const VecCoord &x, const VecDeriv &v);
		/// Evaluates at the current state when no linearisation is available.
		bool ensureLinearised();
		/// Calls add(i, j, block) with the 6x6 blocks of df/dx (that is −K).
		template<class AddBlock>
		void forEachStiffnessBlock(AddBlock &&add);

		std::vector<Element> m_elements;
		std::vector<ElementTangent> m_tangents;
		std::vector<SE3Type> m_poses;
		std::vector<Matrix6> m_diagonalBlocks;
		std::vector<char> m_hasElement;
		std::size_t m_nbNodes = 0;
		bool m_ready = false;
		bool m_linearised = false;
		int m_restPositionCounter = -1;
		int m_restStrainCounter = -1;
	};

} // namespace sofa::component::forcefield
