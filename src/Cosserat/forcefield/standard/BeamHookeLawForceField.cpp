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
#define SOFA_COSSERAT_CPP_BeamHookeLawForceField

#include <Cosserat/forcefield/standard/BeamHookeLawForceField.h>
#include <sofa/core/ObjectFactory.h>

#include <Cosserat/forcefield/standard/BeamHookeLawForceField.inl>

using namespace sofa::defaulttype;

namespace sofa::component::forcefield {

// Implementation for Vec6Types
template class BeamHookeLawForceField<defaulttype::Vec6Types>;

// Define specializations before the template instantiation
template<>
void BeamHookeLawForceField<defaulttype::Vec6Types>::reinit() {
    Inherit1::reinit();

            // Pour du vec 6, on a  _m_K =diag([G*J E*Iy E*Iz E*A G*As G*As]); % stifness matrix
            // Translational Stiffness (X, Y, Z directions):
            //  Gs * J(i): Shearing modulus times the second moment of the area (torsional stiffness). E *
            //  Js(i): Young's modulus times the second moment of the area (bending stiffness).
            // Rotational Stiffness (X, Y, Z directions):
            // E * A: Young's modulus times the cross-sectional area (axial stiffness).
            // Gs * A: Shearing modulus times the cross-sectional area (shearing stiffness).
    const auto stiffness = [this](const Real E, const Real nu) {
        const Real G = E / (2.0 * (1.0 + nu));
        Mat66 K;
        K.clear();
        K[0][0] = G * this->J;
        K[1][1] = E * this->Iy;
        K[2][2] = E * this->Iz;
        K[3][3] = E * this->m_crossSectionArea;
        K[4][4] = G * this->m_crossSectionArea;
        K[5][5] = G * this->m_crossSectionArea;
        return K;
    };

    StiffnessMatrix k;
    if (d_useInertiaParams.getValue()) {
        msg_info() << "Pre-calculated inertia parameters are used for the computation of the "
                      "stiffness matrix.";
        k[0][0] = d_GI.getValue();
        k[1][1] = d_EIy.getValue();
        k[2][2] = d_EIz.getValue();
        k[3][3] = d_EA.getValue();
        k[4][4] = d_GA.getValue();
        k[5][5] = d_GA.getValue();
        if (d_variantSections.getValue())
            msg_warning() << "variantSections is not supported together with useInertiaParams: "
                             "the same inertia parameters are used for every section.";
    }else{
        k = stiffness(this->d_youngModuluses.getValue()[0], this->d_poissonRatios.getValue()[0]);
    }
    K.clear();
    if (!d_variantSections.getValue()){
        K.resize(d_length.getValue().size(), k);
        return;
    }

    // Sections with their own Young's modulus and Poisson's ratio: one 6x6 matrix per section.
    const auto &youngs = d_youngModuluses.getValue();
    const auto &poissons = d_poissonRatios.getValue();
    const std::size_t sectionCount = this->d_length.getValue().size();
    if (youngs.size() != sectionCount || poissons.size() != sectionCount) {
        msg_error() << "variantSections: length (" << sectionCount << "), youngModulusList ("
                    << youngs.size() << ") and poissonRatioList (" << poissons.size()
                    << ") must have the same size. "
                    << "The common youngModulus and poissonRatio are used for every section.";
        return;
    }
    K.reserve(sectionCount);
    for (std::size_t k = 0; k < sectionCount; ++k)
        K.push_back(stiffness(youngs[k], poissons[k]));
}

// Explicit template Instantiation for Vec3Types
template class SOFA_COSSERAT_API BeamHookeLawForceField<Vec3Types>;

}  // namespace sofa::component::forcefield

using namespace sofa::defaulttype;

namespace Cosserat {

void registerBeamHookeLawForceField(sofa::core::ObjectFactory *factory) {
    factory->registerObjects(
        sofa::core::ObjectRegistrationData("This component is used to compute internal stress for "
                                           "torsion (along x) and bending (y and z)")
            .add<sofa::component::forcefield::BeamHookeLawForceField<sofa::defaulttype::Vec3Types>>(
                true)
            .add<sofa::component::forcefield::BeamHookeLawForceField<
                sofa::defaulttype::Vec6Types>>());
}

}  // namespace Cosserat
