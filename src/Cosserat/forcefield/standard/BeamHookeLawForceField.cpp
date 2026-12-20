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

#include <Cosserat/config.h>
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

    StiffnessMatrix k;
    if (d_useInertiaParams.getValue()) {
        msg_info() << "Pre-calculated inertia parameters are used for the computation of the "
                      "stiffness matrix.";

        k = StiffnessMatrix::fromInertia(d_GI.getValue(), d_EIy.getValue(), d_EIz.getValue(), d_EA.getValue(), d_GA.getValue());

        msg_warning_when(d_variantSections.getValue()) << "variantSections is not supported together with useInertiaParams: "
                             "the same inertia parameters are used for every section.";
    }else{
        k = StiffnessMatrix::fromYoungAndPoisson(this->d_youngModuluses.getValue()[0],
                                                 this->d_poissonRatios.getValue()[0],
                                                 J, Iy, Iz, m_crossSectionArea);
    }
    K.clear();
    if (!d_variantSections.getValue()) {
        K.resize(d_length.getValue().size(), k);
        return;
    }

    // Sections with their own Young's modulus and Poisson's ratio: one 6x6 matrix per section.
    const auto& youngs = d_youngModuluses.getValue();
    const auto& poissons = d_poissonRatios.getValue();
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
        K.emplace_back(StiffnessMatrix::fromYoungAndPoisson(youngs[k], poissons[k], J, Iy, Iz, m_crossSectionArea));
}

// Explicit template Instantiation for Vec3Types
template class SOFA_COSSERAT_API BeamHookeLawForceField<Vec3Types>;

}  // namespace sofa::component::forcefield

using namespace sofa::defaulttype;

namespace Cosserat {

void registerBeamHookeLawForceField(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(
        sofa::core::ObjectRegistrationData("This component is used to compute internal stress for "
                                           "torsion (along x) and bending (y and z)")
            .add<sofa::component::forcefield::BeamHookeLawForceField<sofa::defaulttype::Vec3Types>>(
                true)
            .add<sofa::component::forcefield::BeamHookeLawForceField<
                sofa::defaulttype::Vec6Types>>());
}

}  // namespace Cosserat
