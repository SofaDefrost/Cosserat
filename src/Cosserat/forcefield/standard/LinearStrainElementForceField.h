#pragma once

/**
 * @file LinearStrainElementForceField.h
 * @brief Linear Strain Element (LSE) rod acting directly on Rigid3 frames, the slopes being condensed.
 *
 * Same model as LinearStrainElementMapping with its two Hooke laws: the strain of an element varies
 * linearly, ξ(s) = ξ̄ + (s − h/2) β, with energy
 *
 *     U = h/2 (ξ̄ − ξ₀)ᵀ K (ξ̄ − ξ₀) + h³/24 (β − β₀)ᵀ K (β − β₀)
 *
 * The slope β has no mass and belongs to one element, so it is not a SOFA state here: it is stored in
 * this component (Data 'slopes') and eliminated element by element from the linear system. With
 * g = ∂U/∂β, H = ∂²U/∂β² and C = h J₃ᵀK (Gauss–Newton), the frames receive
 *
 *     σ = h K (ξ̄ − ξ₀) − Cᵀ H⁻¹ g          (condensed force, in strain space)
 *     K_eff = h K − Cᵀ H⁻¹ C                 (Schur complement, in strain space)
 *
 * With massless slopes this condensation is exact for the linear system of the implicit step: the
 * frames get the same velocity increment as with the slopes kept as unknowns. After the solve, the
 * slope increment is recovered from the motion of the two frames, relative to the linearisation that
 * entered the system:
 *
 *     δβ = −(γ H⁻¹g + H⁻¹C J_b Δq) + λ h (v_β + H⁻¹C J_b Δv),      Δq = q_b − T q_a
 *
 *  - implicit Euler: q = h v⁺ (velocities at the end of the step, constraint corrections included),
 *    γ = h/τ, λ = r_ff/τ with τ = h + r + r_ff, r the Rayleigh stiffness of the integration scheme and
 *    r_ff the one of this force field; v and v_β are the velocities at the linearisation;
 *  - first order implicit Euler: γ = 1, λ = 0;
 *  - static equilibrium: q is the increment of the frame positions, γ = 1, λ = 0.
 *
 * Supported integration schemes: EulerImplicitIntegrationScheme and StaticEquilibriumIntegrationScheme
 * (full Newton step). The component listens to the animation events: the slopes are updated at the end
 * of each step. Constraints and contacts on the frames see the condensed matrix, which has the same
 * compliance on the frames; the slopes themselves cannot be constrained or loaded.
 */

#include <Cosserat/forcefield/standard/BaseCosseratFramesForceField.h>
#include <liegroups/LinearStrainElement.h>
#include <sofa/core/behavior/BaseIntegrationScheme.h>

namespace sofa::component::forcefield {

	class SOFA_COSSERAT_API LinearStrainElementForceField : public BaseCosseratFramesForceField {
	public:
		SOFA_CLASS(LinearStrainElementForceField, BaseCosseratFramesForceField);

		using Inherit = BaseCosseratFramesForceField;
		using LSE = sofa::component::cosserat::liegroups::LinearStrainElement<double>;

		/// State: slope β of each element.
		sofa::Data<sofa::type::vector<SofaVec6>> d_slopes;
		/// Rest slope β₀ of each element (zero for a rod whose rest strain is uniform on each element).
		sofa::Data<sofa::type::vector<SofaVec6>> d_restSlopes;

		void init() override;
		void reset() override;
		void handleEvent(sofa::core::objectmodel::Event *event) override;

	protected:
		LinearStrainElementForceField();
		~LinearStrainElementForceField() override = default;

		bool initElementData() override;
		Vector6 restStrainFromPoses(std::size_t e, const SE3Type &ga, const SE3Type &gb) const override;
		void beginEvaluation(const VecCoord &x, const VecDeriv &v) override;
		void computeElement(std::size_t e, const SE3Type &ga, const SE3Type &gb, ElementTangent &out) override;
		void endEvaluation() override { m_currentIsNew = true; }
		void tangentUsed() override;
		void beginEnergy(const VecCoord &x) const override;
		double computeElementEnergy(std::size_t e, const SE3Type &ga, const SE3Type &gb) const override;

	private:
		/// Condensation of one element: what is needed to recover its slope.
		struct Slope {
			Vector6 beta = Vector6::Zero(); ///< β at the linearisation
			Vector6 y = Vector6::Zero();    ///< H⁻¹ g
			Matrix6 Z = Matrix6::Zero();    ///< H⁻¹ C J_b
		};

		struct Linearisation {
			VecCoord x;
			VecDeriv v;
			std::vector<Slope> slopes;
		};

		/// How the unknown of the linear system is integrated, see the file documentation.
		struct Integration {
			bool isStatic = false;
			double dt = 0.0;
			double gamma = 1.0;
			double lambda = 0.0;
		};

		[[nodiscard]] double timeStep() const;
		[[nodiscard]] Integration readIntegration();
		/// Slope of element e once the frames have moved from the committed linearisation to (x, v).
		[[nodiscard]] Vector6 recoverSlope(std::size_t e, const VecCoord &x, const VecDeriv &v) const;
		void writeSlopes(const std::vector<Slope> &slopes);

		Linearisation m_current;   ///< last evaluation
		Linearisation m_committed; ///< the one that entered the linear system
		Integration m_integration; ///< of the committed linearisation
		bool m_currentIsNew = false;
		bool m_solveOpen = false; ///< a linear system has been built and the slopes are not yet updated

		std::vector<Vector6> m_slopeRate;        ///< v_β
		std::vector<Vector6> m_committedTwist;   ///< Δv of each element at the committed linearisation
		std::vector<Vector6> m_evaluationBeta;   ///< β used by the current evaluation
		std::vector<Vector6> m_restBeta;         ///< β₀
		mutable std::vector<Vector6> m_energyBeta;
		sofa::type::vector<SofaVec6> m_initialSlopes;
		double m_dt = 0.0;
		bool m_schemeChecked = false;
	};

} // namespace sofa::component::forcefield
