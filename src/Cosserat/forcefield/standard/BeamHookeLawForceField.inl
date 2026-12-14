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
#pragma once
#include <Cosserat/forcefield/standard/BeamHookeLawForceField.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/helper/OptionsGroup.h>  // ??
#include <sofa/helper/accessor.h>
#include <sofa/linearalgebra/FullVector.h>

#include <sofa/core/behavior/ForceField.inl>

using sofa::core::VecCoordId;
using sofa::core::behavior::MechanicalState;
using sofa::core::objectmodel::BaseContext;
using sofa::helper::ReadAccessor;
using sofa::helper::WriteAccessor;

#include <iostream>
using std::cout;
using std::endl;

#include <algorithm>
#include <ctime>

namespace sofa::component::forcefield {

using sofa::core::behavior::BaseMechanicalState;
using sofa::core::behavior::MultiMatrixAccessor;
using sofa::helper::WriteAccessor;

template<typename DataTypes>
auto BeamHookeLawForceField<DataTypes>::StiffnessMatrix::fromInertia(Real GI, Real EIy, Real EIz, Real EA, Real GA)
    -> StiffnessMatrix
    requires (N == 6)
{
    StiffnessMatrix K;
    K.clear();
    K[0][0] = GI;
    K[1][1] = EIy;
    K[2][2] = EIz;

    K[3][3] = EA;
    K[4][4] = GA;
    K[5][5] = GA;
    return K;
}

template<typename DataTypes>
auto BeamHookeLawForceField<DataTypes>::StiffnessMatrix::fromYoungAndPoisson(Real E, Real nu, Real J, Real Iy, Real Iz, Real area)
    -> StiffnessMatrix
 requires (N == 6)
{
    const Real G = E / (2.0 * (1.0 + nu));
    return fromInertia(G * J, E * Iy, E * Iz, E * area, G * area);
}

template<typename DataTypes>
auto BeamHookeLawForceField<DataTypes>::StiffnessMatrix::fromInertia(Real GI, Real EIy, Real EIz)
    -> StiffnessMatrix
    requires (N == 3)
{
    StiffnessMatrix K;
    K.clear();
    K[0][0] = GI;
    K[1][1] = EIy;
    K[2][2] = EIz;
    return K;
}

template<typename DataTypes>
auto BeamHookeLawForceField<DataTypes>::StiffnessMatrix::fromYoungAndPoisson(Real E, Real nu, Real J, Real Iy, Real Iz)
    -> StiffnessMatrix
    requires (N == 3)
{
    const Real G = E / (2.0 * (1.0 + nu));
    return fromInertia(G * J, E * Iy, E * Iz);
}


template<typename DataTypes>
BeamHookeLawForceField<DataTypes>::BeamHookeLawForceField()
    : Inherit1(),
      d_variantSections(
          initData(&d_variantSections, false, "variantSections",
                   "In case we have variant beam sections this has to be set to true")),
      d_youngModuluses(initData(&d_youngModuluses, {1.0e9}, "youngModuluses",
                                "The list of Young modulus in case we have sections with "
                                "variable physical properties")),
      d_poissonRatios(initData(&d_poissonRatios, {0.45}, "poissonRatios",
                               "The list of poisson's ratio in case we have sections with "
                               "variable physical properties")),
      d_useInertiaParams(
          initData(&d_useInertiaParams, false, "useInertiaParams",
                   "If the inertia parameters are given by the user, there is no longer "
                   "any need to use @d_youngModulus and @d_poissonRatio.")),
      d_GI(initData(&d_GI, "GI", "The inertia parameter, GI")),
      d_GA(initData(&d_GA, "GA", "The inertia parameter, GA")),
      d_EA(initData(&d_EA, "EA", "The inertia parameter, EA")),
      d_EI(initData(&d_EI, "EI", "The inertia parameter, EI")),
      d_EIy(initData(&d_EIy, "EIy", "The inertia parameter, EIy")),
      d_EIz(initData(&d_EIz, "EIz", "The inertia parameter, EIz")),
      d_youngModulus(this, "26.12","26.12", "youngModulus", "use 'youngModuluses'"),
      d_poissonRatio(this, "26.12","26.12", "poissonRatio", "use 'poissonRatios'"),
      d_youngModulusList(this, "26.12","26.12", "youngModulusList", "use 'youngModuluses'"),
      d_poissonRatioList(this, "26.12","26.12", "poissonRatioList", "use 'poissonRatios'")
{
    compute_df = true;  // enable addDForce by default (was uninitialized before)
}

template<typename DataTypes>
BeamHookeLawForceField<DataTypes>::~BeamHookeLawForceField() = default;

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::doValidateParameters() const {
    if (d_youngModuluses.getValue().empty()) {
        msg_error() << "Empty set of young modulus. At lease one should be provided.";
        return;
    }

    if (d_poissonRatios.getValue().empty()) {
        msg_error() << "Empty set of poisson ratio. At lease one should be provided.";
        return;
    }

    if (std::ranges::all_of(d_youngModuluses.getValue(),
                            [](const Real& value) { return value <= 0; })) {
        msg_error() << "All young's modulus values must be positive. "
                    << d_youngModuluses.getValue();
        return;
    }

    if (std::ranges::all_of(d_poissonRatios.getValue(),
                            [](const Real& nu) { return nu <= -1.0 || nu >= 0.5; })) {
        msg_error() << "All poisson's ratio must be in range (-1, 0.5) "
                    << d_poissonRatios.getValue();
        return;
    }

    auto sl = this->d_length.getValue().size();
    auto spr = d_poissonRatios.getValue().size();
    auto sym = d_youngModuluses.getValue().size();
    if (d_poissonRatios.isSet() || d_youngModuluses.isSet()) {
        if (sl != spr || sl != sym) {
            msg_error() << "The size of the data length, youngModuluses and poissonRatios should "
                           "be the same. Got : "
                        << sl << ", " << spr << "," << sym;
            return;
        }
    }
}

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::init() {
    auto ratios = sofa::helper::getWriteAccessor(d_poissonRatios);
    auto moduluses = sofa::helper::getWriteAccessor(d_youngModuluses);

    auto sl = this->d_length.getValue().size();
    auto spr = ratios.size();
    auto sym = moduluses.size();
    if (sl != spr || sl != sym) {
        ratios.resize(sl, ratios[0]);
        moduluses.resize(sl, moduluses[0]);
    }
    Inherit1::init();
}

/*Cross-Section Properties Initialization: The reinit function begins by
   recalculating the properties related to the cross-section of the beams. It
   calculates the area moment of inertia (Iy and Iz), the polar moment of
   inertia (J), and the cross-sectional area (A). These calculations depend on
   the chosen cross-section shape, either circular or rectangular. The formulas
   used for these calculations are based on standard equations for these
   properties.*/
template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::reinit() {
    Inherit1::reinit();
    // if we are dealing with different physical properties : YM and PR
    if (!d_variantSections.getValue()) {
        StiffnessMatrix k;
        // TODO(dmarchal, 2026-12-07): it is unclear to me why we have this two cases.
        //     is it a kind of a hack or a real feature that is worth keeping through refactoring?
        if (!d_useInertiaParams.getValue()) {
            Real E = this->d_youngModuluses.getValue()[0];
            Real nu = this->d_poissonRatios.getValue()[0];
            k = StiffnessMatrix::fromYoungAndPoisson(E, nu, this->J, this->Iy, this->Iz);
        } else {
            msg_info() << "Pre-calculated inertia parameters are used for the computation "
                          "of the stiffness matrix.";
            // EI gives both bending directions when EIy or EIz is not set, as in the Python prefabs
            const Real EIy = d_EIy.isSet() ? d_EIy.getValue() : d_EI.getValue();
            const Real EIz = d_EIz.isSet() ? d_EIz.getValue() : d_EI.getValue();
            k = StiffnessMatrix::fromInertia(d_GI.getValue(), EIy, EIz);
        }
        K.resize(this->d_length.getValue().size(), k);
    } else {
        /*If the d_variantSections flag is set to true, it implies that
           multi-section beams are used for the simulation. In this case, the code
           calculates and initializes a list of stiffness matrices (m_K_sectionList)
           for each section. The properties of each section, such as Young's modulus
           and Poisson's ratio, are specified in the d_youngModulusList and
           d_poissonRatioList data.*/
        msg_info() << "Multi section beam are used for the simulation!";

        const auto szL = this->d_length.getValue().size();
        auto youngModuluses = d_youngModuluses.getValue();
        auto poissonRatios = d_poissonRatios.getValue();

        /*Stiffness Matrix Initialization: Next, the code initializes the stiffness
           matrix m_K_section based on the properties of the cross-section and the
           material's Young's modulus (E) and Poisson's ratio. The stiffness matrix
           is essential for computing forces and simulating beam behavior.*/
        K.clear();
        for (size_t i = 0; i < szL; i++) {
            K.emplace_back(StiffnessMatrix::fromYoungAndPoisson(youngModuluses[i], poissonRatios[i],
                                                                this->J, this->Iy, this->Iz));
        }
        msg_info() << "If you plan to use a multi section beam with (different "
                      "mechanical properties) and pre-calculated inertia parameters "
                      "(GI, GA, etc.), this is not yet supported.";
    }
}

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::addForce(const MechanicalParams* mparams, DataVecDeriv& d_f,
                                                 const DataVecCoord& d_x, const DataVecDeriv& d_v) {
    SOFA_UNUSED(d_v);
    SOFA_UNUSED(mparams);

    if (!this->getMState()) {
        msg_error() << "No Mechanical State found, no force will be computed..." << "\n";
        compute_df = false;
        return;
    }

    const auto x = sofa::helper::getReadAccessor(d_x);
    auto lengths = this->d_length.getValue();
    if (lengths.size() != x.size()) {
        msg_error() << " length should have the same size as x, got " << lengths.size() << " and "
                    << x.size();
        compute_df = false;
        return;
    }

    auto f = sofa::helper::getWriteOnlyAccessor(d_f);
    const auto x0 = sofa::helper::getReadAccessor(
        *(this->mstate->read(sofa::core::vec_id::read_access::restPosition)));

    f.resize(x.size());

    for (unsigned int i = 0; i < x.size(); i++) f[i] -= (K[i] * (x[i] - x0[i])) * lengths[i];
}

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::addDForce(const MechanicalParams* mparams,
                                                  DataVecDeriv& d_df, const DataVecDeriv& d_dx) {
    if (!compute_df) return;

    WriteAccessor<DataVecDeriv> df = d_df;
    ReadAccessor<DataVecDeriv> dx = d_dx;
    Real kFactor =
        (Real)mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue());

    auto& lengths = this->d_length.getValue();
    df.resize(dx.size());
    for (unsigned int i = 0; i < dx.size(); i++) df[i] -= (K[i] * dx[i]) * kFactor * lengths[i];
}

template<typename DataTypes>
double BeamHookeLawForceField<DataTypes>::getPotentialEnergy(const MechanicalParams* mparams,
                                                             const DataVecCoord& d_x) const {
    SOFA_UNUSED(mparams);
    if (!this->getMState()) return 0.0;

    const VecCoord& x = d_x.getValue();
    const VecCoord& x0 =
        this->mstate->read(sofa::core::vec_id::read_access::restPosition)->getValue();

    double energy = 0.0;

    auto& lengths = this->d_length.getValue();
    for (unsigned int i = 0; i < x.size(); i++) {
        const auto& strain = x[i] - x0[i];
        energy += 0.5 * dot(strain, K[i] * strain) * lengths[i];
    }
    return energy;
}

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::addKToMatrix(const MechanicalParams* mparams,
                                                     const MultiMatrixAccessor* matrix) {
    MultiMatrixAccessor::MatrixRef mref = matrix->getMatrix(this->mstate);
    BaseMatrix* mat = mref.matrix;
    unsigned int offset = mref.offset;
    Real kFact = (Real)mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue());

    // const VecCoord &pos =
    // this->mstate->read(core::vec_id::read_access::restPosition)->getValue();
    const VecCoord& pos = this->mstate->read(core::vec_id::read_access::position)->getValue();
    auto& lengths = this->d_length.getValue();
    constexpr int Dim = StiffnessMatrix::nbLines;
    for (unsigned int n = 0; n < pos.size(); n++) {
        for (unsigned int i = 0; i < Dim; i++)
            for (unsigned int j = 0; j < Dim; j++)
                mat->add(offset + i + Dim * n, offset + j + Dim * n,
                         -kFact * K[n][i][j] * lengths[n]);
    }
}

template<typename DataTypes>
typename BeamHookeLawForceField<DataTypes>::Real BeamHookeLawForceField<DataTypes>::getRadius() {
    return this->d_radius.getValue();
}

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::displayForces(const VecDeriv& forces,
                                                      const std::string& label) {
    msg_info() << label;
    for (size_t i = 0; i < forces.size(); ++i) {
        msg_info() << "Force at " << i << ": " << forces[i];
    }
}

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::displayDForces(const VecDeriv& dForces,
                                                       const std::string& label) {
    msg_info() << label;
    for (size_t i = 0; i < dForces.size(); ++i) {
        msg_info() << "Differential Force at " << i << ": " << dForces[i];
    }
}

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::displayKMatrix(const MultiMatrixAccessor* matrix,
                                                       const std::string& label) {
    msg_info() << label;
    MultiMatrixAccessor::MatrixRef mref = matrix->getMatrix(this->mstate);
    BaseMatrix* mat = mref.matrix;
    // Display matrix information - exact method depends on BaseMatrix implementation
    msg_info() << "Matrix size: " << mat->rows() << "x" << mat->cols();
}

template<typename DataTypes>
void BeamHookeLawForceField<DataTypes>::displaySectionMatrix(const Mat33& matrix,
                                                             const std::string& label) {
    msg_info() << label;
    msg_info() << "Matrix contents:";
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            msg_info() << matrix[i][j] << " ";
        }
        msg_info() << "\n";
    }
}

}  // namespace sofa::component::forcefield
