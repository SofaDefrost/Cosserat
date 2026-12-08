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
 *				                                              *
 * This plugin is also distributed under the GNU LGPL (Lesser General          *
 * Public License) license with the same conditions than SOFA.                 *
 *                                                                             *
 * Contributors: Defrost team  (INRIA, University of Lille, CNRS,              *
 *               Ecole Centrale de Lille)                                      *
 *                                                                             *
 * Contact information: https://project.inria.fr/softrobot/contact/            *
 *                                                                             *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_HookeSeratPCSForceField
#include <Cosserat/forcefield/standard/HookeSeratPCSForceField.h>
#include <sofa/core/ObjectFactory.h>

#include <Cosserat/forcefield/standard/HookeSeratPCSForceField.inl>

#include "Cosserat/types.h"

using namespace sofa::defaulttype;

namespace sofa::component::forcefield {

// Implementation for Vec6Types
template class HookeSeratPCSForceField<defaulttype::Vec6Types>;

// Define specializations before the template instantiation
template<>
void HookeSeratPCSForceField<defaulttype::Vec6Types>::reinit() {
    Inherit1::reinit();
    if (d_useInertiaParams.getValue()) {
        msg_info() << "Pre-calculated inertia parameters are used for the computation of the "
                      "stiffness matrix.";
        m_K_section66(0, 0) = d_GI.getValue();
        m_K_section66(1, 1) = d_EIy.getValue();
        m_K_section66(2, 2) = d_EIz.getValue();
        m_K_section66(3, 3) = d_EA.getValue();
        m_K_section66(4, 4) = d_GA.getValue();
        m_K_section66(5, 5) = d_GA.getValue();
    } else {
        // Stiffness matrix K = diag([G*J, E*Iy, E*Iz, E*A, G*A, G*A])
        // Maps strains to forces/moments: F = K * strain
        //
        // STRAIN CONVENTION: strain = [φx, φy, φz, ρx, ρy, ρz]ᵀ
        //   K(0,0): G*J   → Torsional stiffness   (M_x = G*J*φx)
        //   K(1,1): E*Iy  → Bending Y stiffness  (M_y = E*Iy*φy)
        //   K(2,2): E*Iz  → Bending Z stiffness  (M_z = E*Iz*φz)
        //   K(3,3): E*A   → Axial stiffness      (F_x = E*A*ρx)
        //   K(4,4): G*A   → Shearing Y stiffness (F_y = G*A*ρy)
        //   K(5,5): G*A   → Shearing Z stiffness (F_z = G*A*ρz)
        // See liegroups/STRAIN_CONVENTION.md for detailed documentation.

        Real E = this->d_youngModulus.getValue();
        Real G = E / (2.0 * (1.0 + this->d_poissonRatio.getValue()));

        // Angular strains (φx, φy, φz) → Moments (M_x, M_y, M_z)
        m_K_section66(0, 0) = G * this->J;   // Torsion: M_x = G*J*φx
        m_K_section66(1, 1) = E * this->Iy;  // Bending Y: M_y = E*Iy*φy
        m_K_section66(2, 2) = E * this->Iz;  // Bending Z: M_z = E*Iz*φz

        // Linear strains (ρx, ρy, ρz) → Forces (F_x, F_y, F_z)
        m_K_section66(3, 3) = E * this->m_crossSectionArea;  // Axial: F_x = E*A*ρx
        m_K_section66(4, 4) = G * this->m_crossSectionArea;  // Shearing Y: F_y = G*A*ρy
        m_K_section66(5, 5) = G * this->m_crossSectionArea;  // Shearing Z: F_z = G*A*ρz
    }
}

template<>
void HookeSeratPCSForceField<defaulttype::Vec6Types>::addForce(const MechanicalParams *mparams,
                                                               DataVecDeriv &d_f,
                                                               const DataVecCoord &d_x,
                                                               const DataVecDeriv &d_v) {
    SOFA_UNUSED(d_v);
    SOFA_UNUSED(mparams);

    if (!this->getMState()) {
        msg_info() << "No Mechanical State found, no force will be computed..." << "\n";
        compute_df = false;
        return;
    }
    VecDeriv &f = *d_f.beginEdit();
    const VecCoord &x = d_x.getValue();
    // get the rest position (for non straight shape)
    const VecCoord &x0 =
        this->mstate->read(sofa::core::vec_id::read_access::restPosition)->getValue();

    // Resize the force vector to match the size of x
    f.resize(x.size());

    unsigned int sz = this->d_length.getValue().size();
    if (x.size() != sz) {
        msg_warning() << " length : " << sz << "should have the same size as x... " << x.size()
                      << "\n";
        compute_df = false;
        return;
    }

    for (unsigned int i = 0; i < x.size(); i++) {
        // Compute strain: strain = x - x0 = [φx, φy, φz, ρx, ρy, ρz]ᵀ
        // Deviation from rest configuration
        Vector6 strain = Vector6::Map(x[i].data()) - Vector6::Map(x0[i].data());
        // Apply Hooke's law: F = K * strain
        Vector6 _f = (m_K_section66 * strain) * this->d_length.getValue()[i];

        for (unsigned int j = 0; j < 6; j++) f[i][j] -= _f[j];
    }

    d_f.endEdit();
}

template<>
void HookeSeratPCSForceField<defaulttype::Vec6Types>::addDForce(const MechanicalParams *mparams,
                                                                DataVecDeriv &d_df,
                                                                const DataVecDeriv &d_dx) {
    if (!compute_df) return;

    WriteAccessor<DataVecDeriv> df = d_df;
    ReadAccessor<DataVecDeriv> dx = d_dx;
    const Real kFactor = static_cast<Real>(
        mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue()));

    df.resize(dx.size());
    for (unsigned int i = 0; i < dx.size(); i++) {
        Vector6 d_strain = Vector6::Map(dx[i].data());
        auto _df = (m_K_section66 * d_strain) * kFactor * this->d_length.getValue()[i];

        for (unsigned int j = 0; j < 6; j++) df[i][j] -= _df[j];
    }
}

template<>
void HookeSeratPCSForceField<defaulttype::Vec6Types>::addKToMatrix(
    const MechanicalParams *mparams, const MultiMatrixAccessor *matrix) {
    MultiMatrixAccessor::MatrixRef mref = matrix->getMatrix(this->mstate);
    BaseMatrix *mat = mref.matrix;
    unsigned int offset = mref.offset;
    const Real kFact =
        (Real)mparams->kFactorIncludingRayleighDamping(-this->rayleighStiffness.getValue());
    // static_cast<Real>(mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue()));

    const VecCoord &pos = this->mstate->read(core::vec_id::read_access::restPosition)->getValue();
    constexpr int VEC_SIZE = 6;
    for (unsigned int n = 0; n < pos.size(); n++) {
        for (unsigned int i = 0; i < VEC_SIZE; i++) {
            for (unsigned int j = 0; j < VEC_SIZE; j++) {
                mat->add(offset + i + VEC_SIZE * n, offset + j + VEC_SIZE * n,
                         -kFact * m_K_section66(i, j) * this->d_length.getValue()[n]);
            }
        }
    }
}

template<>
double HookeSeratPCSForceField<defaulttype::Vec6Types>::getPotentialEnergy(
    const MechanicalParams *mparams, const DataVecCoord &d_x) const {
    SOFA_UNUSED(mparams);
    if (!this->getMState()) return 0.0;

    const VecCoord &x = d_x.getValue();
    const VecCoord &x0 =
        this->mstate->read(sofa::core::vec_id::read_access::restPosition)->getValue();

    double energy = 0.0;
    for (unsigned int i = 0; i < x.size(); i++) {
        auto strain = Vector6::Map(x[i].data()) - Vector6::Map(x0[i].data());

        energy += 0.5 * strain.dot(m_K_section66 * strain) * this->d_length.getValue()[i];
    }
    return energy;
}

// Explicit template Instantiation for Vec3Types
template class SOFA_COSSERAT_API HookeSeratPCSForceField<Vec3Types>;
// template class SOFA_COSSERAT_API HookeSeratPCSForceField< sofa::defaulttype::Vec6Types>;

}  // namespace sofa::component::forcefield

using namespace sofa::defaulttype;

namespace Cosserat {

void registerHookeSeratPCSForceField(sofa::core::ObjectFactory *factory) {
    factory->registerObjects(
        sofa::core::ObjectRegistrationData("This component is used to compute internal stress for "
                                           "torsion (along x) and bending (y and z)")
            .add<
                sofa::component::forcefield::HookeSeratPCSForceField<sofa::defaulttype::Vec3Types>>(
                true)
            .add<sofa::component::forcefield::HookeSeratPCSForceField<
                sofa::defaulttype::Vec6Types>>());
}

}  // namespace Cosserat
