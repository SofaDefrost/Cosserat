#pragma once

/**
 * @file CosseratFramesForceField.h
 * @brief Constant-strain Cosserat rod acting directly on Rigid3 frames.
 *
 * Same model as Frames2StrainCosseratMapping followed by BeamHookeLawForceField<Vec6>, without the
 * mapping and the strain state:
 *
 *     ξ = Log(g_a⁻¹ g_b) / h,        U = Σ h/2 (ξ − ξ₀)ᵀ K (ξ − ξ₀)
 *
 * The tangent is the Gauss–Newton one, Jᵀ (hK) J, as the projection of the mapped matrix gives
 * (the mapping has no geometric stiffness). See BaseCosseratFramesForceField for the assembly.
 */

#include <Cosserat/forcefield/standard/BaseCosseratFramesForceField.h>

namespace sofa::component::forcefield {

	class SOFA_COSSERAT_API CosseratFramesForceField : public BaseCosseratFramesForceField {
	public:
		SOFA_CLASS(CosseratFramesForceField, BaseCosseratFramesForceField);

	protected:
		CosseratFramesForceField() = default;
		~CosseratFramesForceField() override = default;

		Vector6 restStrainFromPoses(std::size_t e, const SE3Type &ga, const SE3Type &gb) const override;
		void computeElement(std::size_t e, const SE3Type &ga, const SE3Type &gb, ElementTangent &out) override;
		double computeElementEnergy(std::size_t e, const SE3Type &ga, const SE3Type &gb) const override;
	};

} // namespace sofa::component::forcefield
