/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture, development version     *
 *                (c) 2006-2019 INRIA, USTL, UJF, CNRS, MGH                    *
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

#include <Cosserat/mapping/BaseCosseratMapping.h>
#include <Cosserat/mapping/FrameBiasAcceleration.h>
#include <sofa/helper/ColorMap.h>

namespace Cosserat::mapping
{
namespace
{
using Mat3x6 = sofa::type::Mat<3, 6, SReal>;
using Mat6x3 = sofa::type::Mat<6, 3, SReal>;
using sofa::type::Mat4x4;
using sofa::type::Vec3;
using sofa::type::Vec6;
using sofa::type::Quat;
using sofa::Data;
}

/*!
 * \class DiscreteCosseratMapping
 * @brief Base class for Cosserat rod mappings in SOFA framework
 *
 * This class provides the foundation for implementing Cosserat rod mappings,
 * which are used to map between different representations of a Cosserat rod's
 * configuration and deformation.
 *
 * @tparam TIn1 The first input type for the mapping
 * @tparam TIn2 The second input type for the mapping
 * @tparam TOut The output type for the mapping
 */
template <class TIn1, class TIn2, class TOut>
class DiscreteCosseratMapping : public BaseCosseratMapping<TIn1, TIn2, TOut>, public FrameBiasAcceleration {
public:
    SOFA_CLASS(SOFA_TEMPLATE3(DiscreteCosseratMapping, TIn1, TIn2, TOut),
               SOFA_TEMPLATE3(Cosserat::mapping::BaseCosseratMapping, TIn1, TIn2, TOut));

    /// Input Model Type
    typedef TIn1 In1;
    typedef TIn2 In2;
    typedef TOut Out;



    using Coord1 = sofa::Coord_t<In1>;
    using Deriv1 = sofa::Deriv_t<In1>;
    using OutCoord = sofa::Coord_t<Out>;
    using OutDeriv = sofa::Deriv_t<Out>;

    //////////////////////////////////////////////////////////////////////
    /// @name Data Fields
    /// @{
    Data<int>   d_deformationAxis;
    Data<SReal> d_max;
    Data<SReal> d_min;
    Data<SReal> d_radius;
    Data<bool>  d_drawMapBeam;
    Data<sofa::type::RGBAColor> d_color;
    Data<vector<int>>  d_index;
    Data<unsigned int> d_baseIndex;
    /// Enables the PARTIAL geometric stiffness of applyDJT (off by default).
    Data<bool>  d_geometricStiffness;
    /// @}
    //////////////////////////////////////////////////////////////////////

public:
    //////////////////////////////////////////////////////////////////////
    /// The following methods are inherited from BaseObject
    /// @{
    void doBaseCosseratInit() final override;
    void draw(const sofa::core::visual::VisualParams *vparams) override;
    /// @}
    //////////////////////////////////////////////////////////////////////


    //////////////////////////////////////////////////////////////////////
    /// The following method are inherited from MultiMapping
    /// @{
    auto apply(const sofa::core::MechanicalParams* /* mparams */,
               const vector<sofa::DataVecCoord_t<Out>*>& dataVecOutPos,
               const vector<const sofa::DataVecCoord_t<In1>*>& dataVecIn1Pos,
               const vector<const sofa::DataVecCoord_t<In2>*>& dataVecIn2Pos) ->
        void override;

    void doApplyJacobianVectorProduct(
        const sofa::core::MechanicalParams* mparams,
        const sofa::type::vector< sofa::DataVecDeriv_t<Out>*>& dataVecTangentOut,
        const sofa::type::vector<const sofa::DataVecDeriv_t<In1>*>& dataVecTangentIn1,
        const sofa::type::vector<const sofa::DataVecDeriv_t<In2>*>& dataVecTangentIn2,
        const sofa::type::vector<const sofa::DataVecCoord_t<In1>*>& dataVecPositionIn1,
        const sofa::type::vector<const sofa::DataVecCoord_t<In2>*>& dataVecPositionIn2) override;

    void applyJT(const sofa::core::MechanicalParams * /* mparams */,
                 const vector<sofa::DataVecDeriv_t<In1> *> &dataVecOut1Force,
                 const vector<sofa::DataVecDeriv_t<In2> *> &dataVecOut2RootForce,
                 const vector<const sofa::DataVecDeriv_t<Out> *> &dataVecInForce) override;

    /// Geometric stiffness of the Cosserat mapping.
    ///
    /// Computes the directional derivative of J(q)^T f_x w.r.t. q, with f_x held
    /// constant (current child forces). This is the mapping contribution to the
    /// tangent stiffness that is missing when applyDJT is left empty:
    ///
    ///   [applyDJT(δq)]_k = B^T · T_k^T · ad(T_k B δξ_k)^T · F_tot_k  (node term)
    ///                     + B^T · T_s^T · ad(T_s B δξ_k)^T · node_F_s  (frame term)
    ///
    /// where F_tot_k is the accumulated wrench at section k, T_k is the tangent
    /// exponential, and B is the strain selector (angular-only for Vec3, identity for Vec6).
    ///
    /// This is only part of the exact derivative, and it makes implicit dynamics diverge at time steps
    /// that are stable without it: it is added only if the Data `geometricStiffness` is true.
    /// See docs/geometric_stiffness_mapping.md for the full derivation.
    void applyDJT(const sofa::core::MechanicalParams* mparams,
                  sofa::core::MultiVecDerivId inForce,
                  sofa::core::ConstMultiVecDerivId outForce) override;

    /// Jdot qdot of the frames, used by CosseratBiasForceField
    void computeBiasAcceleration(FrameVecDeriv &bias) override;

    /// Support for constraints.
    void applyJT(
            const sofa::core::ConstraintParams *cparams,
            const vector<sofa::DataMatrixDeriv_t<In1> *> &dataMatOut1Const,
            const vector<sofa::DataMatrixDeriv_t<In2> *> &dataMatOut2Const,
            const vector<const sofa::DataMatrixDeriv_t<Out> *> &dataMatInConst) override;
    /// @}
    /////////////////////////////////////////////////////////////////////////////


    void computeBBox(const sofa::core::ExecParams *params, bool onlyVisible) override;
    void computeLogarithm(const double &x, const Mat4x4 &gX, Mat4x4 &log_gX);

protected:
    ////////////////////////// Inherited attributes ////////////////////////////
    /// https://gcc.gnu.org/onlinedocs/gcc/Name-lookup.html
    /// Bring inherited attributes and function in the current lookup context.
    /// otherwise any access to the base::attribute would require
    /// the "this->" approach.
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_indicesVectors;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::d_curv_abs_section;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::d_curv_abs_frames;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_nodesTangExpVectors;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_nodesVelocityVectors;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_framesExponentialSE3Vectors;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_framesTangExpVectors;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_totalBeamForceVectors;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_nodesExponentialSE3Vectors;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::d_debug;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_vecTransform;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_nodeAdjointVectors;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_indexInput;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_indicesVectorsDraw;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::computeTheta;

    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_global_frames;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_strain_state;
    using BaseCosseratMapping<TIn1, TIn2, TOut>::m_rigid_base;

    //////////////////////////////////////////////////////////////////////////////

    sofa::helper::ColorMap m_colorMap;
protected:
    /// Projector taking a wrench from the frame of the first node to the world frame, from the rotation of
    /// the rigid base: the first output frame is not necessarily at that node.
    TangentTransform buildBaseProjector();

    DiscreteCosseratMapping();
    ~DiscreteCosseratMapping() override = default;
};

#if !defined(SOFA_COSSERAT_CPP_DiscreteCosseratMapping)
extern template class SOFA_COSSERAT_API DiscreteCosseratMapping<
        sofa::defaulttype::Vec3Types, sofa::defaulttype::Rigid3Types,
        sofa::defaulttype::Rigid3Types>;
extern template class SOFA_COSSERAT_API DiscreteCosseratMapping<
        sofa::defaulttype::Vec6Types, sofa::defaulttype::Rigid3Types,
        sofa::defaulttype::Rigid3Types>;
#endif

} // namespace Cosserat::mapping
