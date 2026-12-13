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
#include <Cosserat/mapping/DifferenceMultiMapping.h>
#include <sofa/core/objectmodel/BaseContext.h>
#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/AdvancedTimer.h>
#include <sofa/helper/logging/Message.h>
#include <sofa/type/RGBAColor.h>

#include <sofa/core/Multi2Mapping.inl>
#include <string>

namespace Cosserat::mapping {
using sofa::core::objectmodel::BaseContext;
using sofa::helper::AdvancedTimer;
using sofa::helper::WriteAccessor;
using sofa::type::RGBAColor;

template<class TIn1, class TIn2, class TOut>
DifferenceMultiMapping<TIn1, TIn2, TOut>::DifferenceMultiMapping()
    : d_direction(initData(&d_direction, "direction", "The list of directions of fix points .\n")),
      d_indices(initData(&d_indices, "indices", "Indices of fixe points of the cable")),
      d_radius(initData(&d_radius, 2.0, "radius", "The size of the cable")),
      d_color(initData(&d_color, sofa::type::Vec4f(1, 0, 0, 1), "color", "The color of the cable")),
      d_drawArrows(
          initData(&d_drawArrows, false, "drawArrows",
                   "Draw constraint arrows between FEM points and their projections on the cable")),
      d_lastPointIsFixed(
          initData(&d_lastPointIsFixed, true, "lastPointIsFixed",
                   "If true, the last point is treated as a fixed bilateral 3D constraint. "
                   "If false (needle mode), all points use proximity-based constraints.")),
      m_fromModel1(nullptr),
      m_fromModel2(nullptr),
      m_toModel(nullptr) {}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::initiateTopologies() {
    m_toModel = this->getToModels()[0];
    if (!m_toModel) {
        std::cout << " No output mechanical state found. Consider setting the "
                  << this->toModels.getName() << " attribute." << std::endl;
        return;
    }

    if (!d_direction.isSet()) msg_warning() << "No direction nor indices is given.";
}

// _________________________________________________________________________________________

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::init() {
    Inherit1::init();

    if (this->getFromModels1().empty()) {
        msg_error() << "Error while initializing ; input getFromModels1 not found";
        return;
    }

    if (this->getFromModels2().empty()) {
        msg_error() << "Error while initializing ; output getFromModels2 not found";
        return;
    }

    if (this->getToModels().empty()) {
        msg_error() << "Error while initializing ; output Model not found";
        // return;
    }
    m_fromModel1 = this->getFromModels1()[0];
    m_fromModel2 = this->getFromModels2()[0];
    m_toModel = this->getToModels()[0];

    initiateTopologies();
}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::bwdInit() {}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::reinit() {}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::reset() {
    reinit();
}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::apply(
    const sofa::core::MechanicalParams* /* mparams */,
    const vector<OutDataVecCoord*>& dataVecOutPos,
    const vector<const In1DataVecCoord*>& dataVecIn1Pos,
    const vector<const In2DataVecCoord*>& dataVecIn2Pos) {
    if (dataVecOutPos.empty() || dataVecIn1Pos.empty() || dataVecIn2Pos.empty()) return;

    const In1VecCoord& in1 = dataVecIn1Pos[0]->getValue();
    const In2VecCoord& in2 = dataVecIn2Pos[0]->getValue();

    // One output per point of input1. The state is resized, not only its positions: velocities,
    // forces and the solvers' vectors need the same size (applyJT would otherwise read past the end
    // of the force).
    this->toModels.get(0)->resize(in1.size());

    m_projections = projectOnCable(in1, in2, d_direction.getValue(), d_lastPointIsFixed.getValue());

    OutVecCoord& out = *dataVecOutPos[0]->beginEdit();
    out.resize(m_projections.size());

    for (size_t i = 0; i < m_projections.size(); i++) {
        const CableProjection& p = m_projections[i];
        const OutDeriv offset = p.toLocal(in1[i] - p.point);
        // Only a fixed point is constrained along the axis: the others slide on the cable
        out[i] = OutCoord(p.fixed ? offset[0] : 0.0, offset[1], offset[2]);
    }
    dataVecOutPos[0]->endEdit();
}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::applyJ(const sofa::core::MechanicalParams* mparams,
                                                      sofa::core::MultiVecDerivId outVel,
                                                      sofa::core::ConstMultiVecDerivId inVel) {
    // Not m_fromModel1 / m_fromModel2: Multi2Mapping::init() calls this before they are set.
    if (this->fromModels1.empty() || this->fromModels2.empty() || this->toModels.empty()) return;
    applyJ(mparams, {outVel[this->toModels.get(0)].write()},
           {inVel[this->fromModels1.get(0)].read()}, {inVel[this->fromModels2.get(0)].read()});
}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::applyJT(const sofa::core::MechanicalParams* mparams,
                                                       sofa::core::MultiVecDerivId inForce,
                                                       sofa::core::ConstMultiVecDerivId outForce) {
    if (this->fromModels1.empty() || this->fromModels2.empty() || this->toModels.empty()) return;
    applyJT(mparams, {inForce[this->fromModels1.get(0)].write()},
            {inForce[this->fromModels2.get(0)].write()}, {outForce[this->toModels.get(0)].read()});
}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::applyJ(
    const sofa::core::MechanicalParams* /* mparams */,
    const vector<OutDataVecDeriv*>& dataVecOutVel,
    const vector<const In1DataVecDeriv*>& dataVecIn1Vel,
    const vector<const In2DataVecDeriv*>& dataVecIn2Vel) {
    if (dataVecOutVel.empty() || dataVecIn1Vel.empty() || dataVecIn2Vel.empty() ||
        !dataVecOutVel[0])
        return;
    // A solver only allocates its vectors on the states of its own context. When the two inputs are
    // integrated by different solvers (needle and gel, cable and FEM), one of them has no vector
    // here: it is not an unknown of the calling solver, so its contribution is zero.
    const In1VecDeriv* in1 = dataVecIn1Vel[0] ? &dataVecIn1Vel[0]->getValue() : nullptr;
    const In2VecDeriv* in2 = dataVecIn2Vel[0] ? &dataVecIn2Vel[0]->getValue() : nullptr;
    const auto vel1 = [in1](size_t i) { return in1 ? (*in1)[i] : Deriv1(); };
    const auto vel2 = [in2](size_t i) { return in2 ? (*in2)[i] : Deriv2(); };
    OutVecDeriv& outVel = *dataVecOutVel[0]->beginEdit();

    outVel.resize(m_projections.size());

    for (size_t i = 0; i < m_projections.size(); i++) {
        const CableProjection& p = m_projections[i];
        const Real a = p.nodeWeight();
        outVel[i] = p.toLocal(vel1(i) - a * vel2(p.segment) - (1 - a) * vel2(p.segment + 1));
    }
    dataVecOutVel[0]->endEdit();
}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::applyJT(
    const sofa::core::MechanicalParams* /*mparams*/,
    const vector<In1DataVecDeriv*>& dataVecOut1Force,
    const vector<In2DataVecDeriv*>& dataVecOut2Force,
    const vector<const OutDataVecDeriv*>& dataVecInForce) {
    if (dataVecOut1Force.empty() || dataVecInForce.empty() || dataVecOut2Force.empty() ||
        !dataVecInForce[0])
        return;

    const OutVecDeriv& in = dataVecInForce[0]->getValue();
    if (in.empty()) return;

    // As in applyJ, an input outside the context of the calling solver has no force vector: skip
    // it.
    In1VecDeriv* out1 = dataVecOut1Force[0] ? dataVecOut1Force[0]->beginEdit() : nullptr;
    In2VecDeriv* out2 = dataVecOut2Force[0] ? dataVecOut2Force[0]->beginEdit() : nullptr;
    const auto add1 = [out1](size_t i, const Deriv1& f) {
        if (out1) (*out1)[i] += f;
    };
    const auto sub2 = [out2](size_t i, const Deriv2& f) {
        if (out2) (*out2)[i] -= f;
    };
    // Compute output forces
    for (size_t i = 0; i < m_projections.size(); i++) {
        const CableProjection& p = m_projections[i];
        const Real a = p.nodeWeight();
        const Deriv1 f = p.toGlobal(in[i]);
        add1(i, f);
        sub2(p.segment, a * f);
        sub2(p.segment + 1, (1 - a) * f);
    }
    if (out1) dataVecOut1Force[0]->endEdit();
    if (out2) dataVecOut2Force[0]->endEdit();
}

//___________________________________________________________________________
template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::applyJT(
    const sofa::core::ConstraintParams* /*cparams*/,
    const vector<In1DataMatrixDeriv*>& dataMatOut1Const,
    const vector<In2DataMatrixDeriv*>& dataMatOut2Const,
    const vector<const OutDataMatrixDeriv*>& dataMatInConst) {
    if (dataMatOut1Const.empty() || dataMatOut2Const.empty() || dataMatInConst.empty()) return;

    // We need only one input In model and input Root model (if present)
    In1MatrixDeriv& out1 =
        *dataMatOut1Const[0]->beginEdit();  // constraints on the FEM cable points
    In2MatrixDeriv& out2 =
        *dataMatOut2Const[0]->beginEdit();  // constraints on the frames cable points
    const OutMatrixDeriv& in =
        dataMatInConst[0]->getValue();  // input constraints defined on the mapped point
    const In1DataVecCoord* x1fromData =
        m_fromModel1->read(sofa::core::vec_id::read_access::position);
    const In1VecCoord x1from = x1fromData->getValue();

    typename OutMatrixDeriv::RowConstIterator rowIt = in.begin();
    typename OutMatrixDeriv::RowConstIterator rowItEnd = in.end();

    for (rowIt = in.begin(); rowIt != rowItEnd; ++rowIt) {
        typename OutMatrixDeriv::ColConstIterator colIt = rowIt.begin();
        typename OutMatrixDeriv::ColConstIterator colItEnd = rowIt.end();

        // Creates a constraints if the input constraint is not empty.
        if (colIt == colItEnd) {
            continue;
        }
        typename In1MatrixDeriv::RowIterator o1 =
            out1.writeLine(rowIt.index());  // we store the constraint number
        typename In2MatrixDeriv::RowIterator o2 = out2.writeLine(rowIt.index());

        // With lastPointIsFixed, the formula follows the number of the row, not the point: rows
        // from 2 * (size - 1) use the node segment + 1 only, whatever the point
        const bool lastPointRow =
            d_lastPointIsFixed.getValue() && !((rowIt.index() / 2) < (int)(x1from.size() - 1));

        for (; colIt != colItEnd; ++colIt) {
            const int childIndex = colIt.index();
            const CableProjection& p = m_projections[childIndex];
            const Deriv1 h = p.toGlobal(colIt.val());

            o1.addCol(childIndex, h);
            if (lastPointRow) {
                o2.addCol(p.segment + 1, -h);
            } else {
                o2.addCol(p.segment, -(p.alpha * h));
                o2.addCol(p.segment + 1, -((1.0 - p.alpha) * h));
            }
        }
    }
    dataMatOut1Const[0]->endEdit();
    dataMatOut2Const[0]->endEdit();
}

template<class TIn1, class TIn2, class TOut>
void DifferenceMultiMapping<TIn1, TIn2, TOut>::draw(
    const sofa::core::visual::VisualParams* vparams) {
    /// draw cable
    if (!vparams->displayFlags().getShowInteractionForceFields()) return;

    typedef sofa::type::RGBAColor RGBAColor;
    vparams->drawTool()->saveLastState();
    vparams->drawTool()->disableLighting();

    std::vector<Vec3> vertices;
    RGBAColor color = RGBAColor::magenta();

    if (d_drawArrows.getValue() && d_lastPointIsFixed.getValue()) {
        for (size_t i = 0; i < m_projections.size(); i++) {
            color = RGBAColor::green();
            vertices.push_back(m_projections[i].point);
            vertices.push_back(m_projections[i].query);
            vparams->drawTool()->drawLines(vertices, 4.0, color);
            if (i == (m_projections.size() - 1)) {
                Coord2 P1 = m_projections[i].query;
                Real radius_arrow = 0.30;
                Coord2 x = m_projections[i].axis * 5.0;
                Coord2 y = m_projections[i].t1 * 5.0;
                Coord2 z = m_projections[i].t2 * 5.0;

                vparams->drawTool()->drawArrow(P1, P1 + x, radius_arrow, RGBAColor::red());
                vparams->drawTool()->drawArrow(P1, P1 + y, radius_arrow, RGBAColor::green());
                vparams->drawTool()->drawArrow(P1, P1 + z, radius_arrow, RGBAColor::blue());
            } else {
                Coord2 P1 = m_projections[i].query;
                Real radius_arrow = 0.30;
                Coord2 y = m_projections[i].t1 * 5.0;
                Coord2 z = m_projections[i].t2 * 5.0;
                vparams->drawTool()->drawArrow(P1, P1 + y, radius_arrow, RGBAColor::blue());
                vparams->drawTool()->drawArrow(P1, P1 + z, radius_arrow, RGBAColor::blue());
            }
        }
        const In1DataVecDeriv* xDestData =
            m_fromModel1->read(sofa::core::vec_id::read_access::position);
        const In1VecCoord& fromPos = xDestData[0].getValue();
        vparams->drawTool()->draw3DText_Indices(fromPos, 6, RGBAColor(0.0, 1.0, 0.0, 1.0));
    }
    vparams->drawTool()->restoreLastState();
}

}  // namespace Cosserat::mapping
