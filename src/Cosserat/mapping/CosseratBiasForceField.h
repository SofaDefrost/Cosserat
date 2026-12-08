/******************************************************************************
 * Cosserat plugin — CosseratBiasForceField
 *
 * Inertial force  -M (Jdot qdot)  on the frames of a Strain -> Frames Cosserat mapping
 * (Strain2FramesCosseratMapping, DiscreteCosseratMapping, or any FrameBiasAcceleration).
 *
 * With a mass defined on the mapped frames, SOFA builds J^T M J and J^T f, but nothing provides the
 * velocity-dependent part of the frame accelerations a_i = J qddot + (Jdot qdot)_i. The exact
 *equation in strain coordinates is
 *
 *       (J^T M J) qddot = J^T ( f - M (Jdot qdot) - gyroscopic terms ),
 *
 * so this force field adds  -M (Jdot qdot)  to the force of the frames; the mapping then carries it
 *to the strains and to the base through J^T. Without it the dynamics of the rod is wrong (energy is
 *not conserved). Frames2StrainCosseratMapping does not need it: its unknowns are the frames
 *themselves.
 *
 * The masses are applied through their own addMDx, hence any mass component works. By default every
 *mass acting on the frames is used: those of this node, and those of descendant nodes whose mstate
 *is the frame state. SOFA's own rigid masses use a constant inertia matrix and no gyroscopic term:
 *they are exact for isotropic inertia with the centre of mass on the frame origin (see
 *RigidBodyMass otherwise).
 *
 * Put it in the node of the frames. The explicit-in-velocity evaluation means that no damping-like
 *derivative d(bias)/d(qdot) is given to implicit solvers (addDForce is empty).
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>
#include <Cosserat/mapping/FrameBiasAcceleration.h>
#include <sofa/core/BaseMapping.h>
#include <sofa/core/behavior/ForceField.h>
#include <sofa/core/behavior/Mass.h>
#include <sofa/defaulttype/RigidTypes.h>

namespace Cosserat::mapping {

class SOFA_COSSERAT_API CosseratBiasForceField
    : public sofa::core::behavior::ForceField<sofa::defaulttype::Rigid3Types> {
   public:
    SOFA_CLASS(CosseratBiasForceField,
               SOFA_TEMPLATE(sofa::core::behavior::ForceField, sofa::defaulttype::Rigid3Types));
    using DataTypes = sofa::defaulttype::Rigid3Types;
    using Inherit = sofa::core::behavior::ForceField<DataTypes>;
    using VecCoord = DataTypes::VecCoord;
    using VecDeriv = DataTypes::VecDeriv;
    using DataVecCoord = sofa::Data<VecCoord>;
    using DataVecDeriv = sofa::Data<VecDeriv>;
    using Mass = sofa::core::behavior::Mass<DataTypes>;

    sofa::SingleLink<CosseratBiasForceField, sofa::core::BaseMapping,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_mapping;
    sofa::MultiLink<CosseratBiasForceField, Mass,
                    sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_masses;
    sofa::Data<double> d_scale;  ///< factor on the bias force (1 = exact, 0 = off)

   protected:
    CosseratBiasForceField();

   public:
    void bwdInit() override;  ///< after the masses, which find their state in their own init()

    void addForce(const sofa::core::MechanicalParams *mparams, DataVecDeriv &f,
                  const DataVecCoord &x, const DataVecDeriv &v) override;
    void addDForce(const sofa::core::MechanicalParams *, DataVecDeriv &,
                   const DataVecDeriv &) override {}
    SReal getPotentialEnergy(const sofa::core::MechanicalParams *,
                             const DataVecCoord &) const override {
        return 0;
    }
    void buildStiffnessMatrix(sofa::core::behavior::StiffnessMatrix *) override {}
    void buildDampingMatrix(sofa::core::behavior::DampingMatrix *) override {}

   private:
    FrameBiasAcceleration *m_bias = nullptr;
};

}  // namespace Cosserat::mapping
