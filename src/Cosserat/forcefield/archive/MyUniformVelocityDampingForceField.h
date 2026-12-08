/******************************************************************************
 *                 SOFA, Simulation Open-Framework Architecture                *
 *                    (c) 2006 INRIA, USTL, UJF, CNRS, MGH                     *
 *                                                                             *
 * This program is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or (at     *
 * your option) any later version.                                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful, but WITHOUT *
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
 * for more details.                                                           *
 *                                                                             *
 * You should have received a copy of the GNU Lesser General Public License    *
 * along with this program. If not, see <http://www.gnu.org/licenses/>.        *
 *******************************************************************************
 * Authors: The SOFA Team and external contributors (see Authors.txt)          *
 *                                                                             *
 * Contact information: contact@sofa-framework.org                             *
 ******************************************************************************/
#pragma once
#include <Cosserat/config.h>
#include <sofa/core/behavior/ForceField.h>

namespace sofa::component::forcefield {
using sofa::core::MechanicalParams;
using sofa::core::behavior::ForceField;
using sofa::core::behavior::MultiMatrixAccessor;
using sofa::linearalgebra::BaseMatrix;
using sofa::type::Mat;
using sofa::type::Vec;
using sofa::type::vector;

/// Apply damping forces to given degrees of freedom.
template<class DataTypes>
class MyUniformVelocityDampingForceField : public core::behavior::ForceField<DataTypes> {
   public:
    SOFA_CLASS(SOFA_TEMPLATE(MyUniformVelocityDampingForceField, DataTypes),
               SOFA_TEMPLATE(core::behavior::ForceField, DataTypes));

    typedef core::behavior::ForceField<DataTypes> Inherit;
    typedef typename DataTypes::VecCoord VecCoord;
    typedef typename DataTypes::VecDeriv VecDeriv;
    typedef typename DataTypes::Coord Coord;
    typedef typename DataTypes::Deriv Deriv;
    typedef typename Coord::value_type Real;
    typedef type::vector<unsigned int> VecIndex;
    typedef core::objectmodel::Data<VecCoord> DataVecCoord;
    typedef core::objectmodel::Data<VecDeriv> DataVecDeriv;

    /// air drag coefficient.
    Data<Real> dampingCoefficient;
    Data<bool> d_implicit;  ///< should it generate damping matrix df/dv? (explicit otherwise, i.e.
                            ///< only generating a force)
    Data<type::vector<unsigned int> >
        d_indices;  /// The list of indices impacted by the velocity damping.

   protected:
    MyUniformVelocityDampingForceField();

   public:
    void addForce(const core::MechanicalParams *, DataVecDeriv &, const DataVecCoord &,
                  const DataVecDeriv &) override;

    void addDForce(const core::MechanicalParams *mparams, DataVecDeriv &d_df,
                   const DataVecDeriv &d_dx) override;

    void addKToMatrix(sofa::linearalgebra::BaseMatrix *, SReal, unsigned int &) override {}

    void addBToMatrix(sofa::linearalgebra::BaseMatrix *mat, SReal bFact,
                      unsigned int &offset) override;

    void addKToMatrix(const core::MechanicalParams *mparams,
                      const sofa::core::behavior::MultiMatrixAccessor *matrix) override;

    SReal getPotentialEnergy(const core::MechanicalParams *params,
                             const DataVecCoord &x) const override;
};

#if !defined(SOFA_COMPONENT_FORCEFIELD_UNIFORMVELOCITYDAMPINGFORCEFIELD_CPP)
extern template class SOFA_SOFABOUNDARYCONDITION_API
    MyUniformVelocityDampingForceField<defaulttype::Vec3Types>;
extern template class SOFA_SOFABOUNDARYCONDITION_API
    MyUniformVelocityDampingForceField<defaulttype::Vec2Types>;
extern template class SOFA_SOFABOUNDARYCONDITION_API
    MyUniformVelocityDampingForceField<defaulttype::Vec1Types>;
extern template class SOFA_SOFABOUNDARYCONDITION_API
    MyUniformVelocityDampingForceField<defaulttype::Vec6Types>;
extern template class SOFA_SOFABOUNDARYCONDITION_API
    MyUniformVelocityDampingForceField<defaulttype::Rigid3Types>;
extern template class SOFA_SOFABOUNDARYCONDITION_API
    MyUniformVelocityDampingForceField<defaulttype::Rigid2Types>;

#endif

}  // namespace sofa::component::forcefield
