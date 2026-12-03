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
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/LinearStrainElementMapping.h>
#include <Cosserat/mapping/SofaLieGroupsUtils.h>
#include <sofa/core/Multi2Mapping.inl>
#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/logging/Message.h>
#include <sofa/helper/visual/DrawTool.h>

#include <cmath>

namespace Cosserat::mapping {

	// ──────────────────────────────────────────────────────────────────────────
	// Constructor
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn1, class TIn2, class TOut>
	LinearStrainElementMapping<TIn1, TIn2, TOut>::LinearStrainElementMapping()
		: d_elements(initData(&d_elements, "elements",
							  "Node pairs (a, b) of each element, indices in the pose (first input) state."))
		, d_lengths(initData(&d_lengths, "lengths",
							 "Reference length of each element. If empty, the chord length of the initial "
							 "poses is used (give the arc length for initially curved elements)."))
		, d_color(initData(&d_color, sofa::type::RGBAColor(40 / 255.0, 104 / 255.0, 137 / 255.0, 0.8), "color",
						   "Colour used to draw the elements.")) {}

	// ──────────────────────────────────────────────────────────────────────────
	// init
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn1, class TIn2, class TOut>
	void LinearStrainElementMapping<TIn1, TIn2, TOut>::init() {
		using sofa::core::objectmodel::ComponentState;
		this->d_componentState.setValue(ComponentState::Invalid);

		if (this->fromModels1.empty() || this->fromModels2.empty() || this->toModels.empty()) {
			msg_error() << "Three states are required: nodal poses (input1), strain slopes (input2) "
						   "and mean strains (output).";
			return;
		}

		const auto &poses = this->fromModels1[0]->read(sofa::core::vec_id::read_access::position)->getValue();
		const auto &elements = d_elements.getValue();
		const std::size_t nbElements = elements.size();

		if (nbElements == 0) {
			msg_error() << "'elements' is empty: give the node pairs of the rod elements.";
			return;
		}
		for (std::size_t e = 0; e < nbElements; ++e) {
			const unsigned int a = elements[e][0], b = elements[e][1];
			if (a >= poses.size() || b >= poses.size() || a == b) {
				msg_error() << "Element " << e << " = (" << a << ", " << b << ") is invalid for " << poses.size()
							<< " nodal poses.";
				return;
			}
		}
		if (this->fromModels2[0]->getSize() != nbElements) {
			msg_error() << "The slope state must hold one Vec6 per element: " << nbElements << " expected, got "
						<< this->fromModels2[0]->getSize() << ".";
			return;
		}

		// Element lengths: given, or chord length of the initial poses.
		m_lengths.assign(nbElements, 0.0);
		const auto &lengths = d_lengths.getValue();
		if (!lengths.empty() && lengths.size() != nbElements) {
			msg_error() << "'lengths' must be empty or hold one value per element (" << nbElements << "), got "
						<< lengths.size() << ".";
			return;
		}
		for (std::size_t e = 0; e < nbElements; ++e) {
			const double h = lengths.empty() ? (poses[elements[e][1]].getCenter() - poses[elements[e][0]].getCenter()).norm()
											 : static_cast<double>(lengths[e]);
			if (!(h > 1e-12)) {
				msg_error() << "Element " << e << " has a non-positive length (" << h << ").";
				return;
			}
			m_lengths[e] = h;
		}

		this->toModels[0]->resize(nbElements);

		// Multi2Mapping::init() calls apply() and applyJ(): the component must already be usable.
		this->d_componentState.setValue(ComponentState::Valid);
		Inherit::init();
		this->d_componentState.setValue(ComponentState::Valid);
	}

	template<class TIn1, class TIn2, class TOut>
	bool LinearStrainElementMapping<TIn1, TIn2, TOut>::isReady(std::size_t nbNodes, const char *caller) const {
		if (this->d_componentState.getValue() != sofa::core::objectmodel::ComponentState::Valid)
			return false;
		const std::size_t n = getNbElements();
		if (m_lengths.size() != n || m_elements.size() != n || m_nbNodes != nbNodes) {
			msg_error() << caller << ": the cached kinematics do not match the current state sizes "
						<< "(apply() must run first).";
			return false;
		}
		return true;
	}

	// ──────────────────────────────────────────────────────────────────────────
	// apply — ξ̄_e = A⁻¹ Log(g_a⁻¹ g_b)
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn1, class TIn2, class TOut>
	void LinearStrainElementMapping<TIn1, TIn2, TOut>::apply(
			const sofa::core::MechanicalParams * /*mparams*/,
			const sofa::type::vector<sofa::DataVecCoord_t<Out> *> &dataVecOutPos,
			const sofa::type::vector<const sofa::DataVecCoord_t<In1> *> &dataVecIn1Pos,
			const sofa::type::vector<const sofa::DataVecCoord_t<In2> *> &dataVecIn2Pos) {
		if (this->d_componentState.getValue() != sofa::core::objectmodel::ComponentState::Valid)
			return;
		if (dataVecOutPos.empty() || dataVecIn1Pos.empty() || dataVecIn2Pos.empty())
			return;

		const auto &poses = dataVecIn1Pos[0]->getValue();
		const auto &slopes = dataVecIn2Pos[0]->getValue();
		const auto &elements = d_elements.getValue();
		const std::size_t n = elements.size();
		if (slopes.size() != n || m_lengths.size() != n)
			return;

		std::vector<SE3Lie> g(poses.size());
		for (std::size_t i = 0; i < poses.size(); ++i)
			g[i] = rigidCoordToSE3(poses[i]);
		m_nbNodes = poses.size();

		m_elements.resize(n);
		m_slopeJacobians.resize(n);
		auto &strains = *dataVecOutPos[0]->beginEdit();
		strains.resize(n);
		for (std::size_t e = 0; e < n; ++e) {
			const unsigned int a = elements[e][0], b = elements[e][1];
			const LSE::Kinematics k = LSE::evaluate(g[a], g[b], toVec6(slopes[e]), m_lengths[e]);
			m_elements[e] = TwoNodeElement::make(a, b, k, g[a].rotation().matrix(), g[b].rotation().matrix());
			m_slopeJacobians[e] = k.J3;
			fromVec6(k.xiBar, strains[e]);
		}
		dataVecOutPos[0]->endEdit();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// applyJ — ξ̄̇_e = J_a v_a + J_b v_b + J₃ β̇_e
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn1, class TIn2, class TOut>
	void LinearStrainElementMapping<TIn1, TIn2, TOut>::applyJ(
			const sofa::core::MechanicalParams * /*mparams*/,
			const sofa::type::vector<sofa::DataVecDeriv_t<Out> *> &dataVecOutVel,
			const sofa::type::vector<const sofa::DataVecDeriv_t<In1> *> &dataVecIn1Vel,
			const sofa::type::vector<const sofa::DataVecDeriv_t<In2> *> &dataVecIn2Vel) {
		if (dataVecOutVel.empty() || dataVecIn1Vel.empty() || dataVecIn2Vel.empty())
			return;

		const auto &v1 = dataVecIn1Vel[0]->getValue();
		const auto &v2 = dataVecIn2Vel[0]->getValue();
		if (!isReady(v1.size(), "applyJ"))
			return;

		const std::size_t n = getNbElements();
		if (v2.size() != n)
			return;

		auto &out = *dataVecOutVel[0]->beginEdit();
		out.resize(n);
		for (std::size_t e = 0; e < n; ++e)
			fromVec6(m_elements[e].strainRate(v1) + m_slopeJacobians[e] * toVec6(v2[e]), out[e]);
		dataVecOutVel[0]->endEdit();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// applyJT (forces) — f_a += J_aᵀ λ, f_b += J_bᵀ λ, f_β += J₃ᵀ λ
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn1, class TIn2, class TOut>
	void LinearStrainElementMapping<TIn1, TIn2, TOut>::applyJT(
			const sofa::core::MechanicalParams * /*mparams*/,
			const sofa::type::vector<sofa::DataVecDeriv_t<In1> *> &dataVecOut1Force,
			const sofa::type::vector<sofa::DataVecDeriv_t<In2> *> &dataVecOut2Force,
			const sofa::type::vector<const sofa::DataVecDeriv_t<Out> *> &dataVecInForce) {
		if (dataVecOut1Force.empty() || dataVecOut2Force.empty() || dataVecInForce.empty())
			return;

		auto &f1 = *dataVecOut1Force[0]->beginEdit();
		auto &f2 = *dataVecOut2Force[0]->beginEdit();
		const auto &lambdas = dataVecInForce[0]->getValue();

		const std::size_t n = getNbElements();
		if (isReady(f1.size(), "applyJT") && f2.size() == n && lambdas.size() == n) {
			for (std::size_t e = 0; e < n; ++e) {
				const Vec6 lambda = toVec6(lambdas[e]);
				m_elements[e].addForces(lambda, f1);
				const Vec6 fBeta = m_slopeJacobians[e].transpose() * lambda;
				for (int j = 0; j < 6; ++j)
					f2[e][j] += fBeta[j];
			}
		}
		dataVecOut1Force[0]->endEdit();
		dataVecOut2Force[0]->endEdit();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// applyJT (constraints)
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn1, class TIn2, class TOut>
	void LinearStrainElementMapping<TIn1, TIn2, TOut>::applyJT(
			const sofa::core::ConstraintParams * /*cparams*/,
			const sofa::type::vector<sofa::DataMatrixDeriv_t<In1> *> &dataMatOut1Const,
			const sofa::type::vector<sofa::DataMatrixDeriv_t<In2> *> &dataMatOut2Const,
			const sofa::type::vector<const sofa::DataMatrixDeriv_t<Out> *> &dataMatInConst) {
		if (dataMatOut1Const.empty() || dataMatOut2Const.empty() || dataMatInConst.empty())
			return;
		if (this->d_componentState.getValue() != sofa::core::objectmodel::ComponentState::Valid)
			return;

		sofa::MatrixDeriv_t<In1> &out1 = *dataMatOut1Const[0]->beginEdit();
		sofa::MatrixDeriv_t<In2> &out2 = *dataMatOut2Const[0]->beginEdit();
		const sofa::MatrixDeriv_t<Out> &in = dataMatInConst[0]->getValue();

		if (isReady(m_nbNodes, "applyJT(constraint)")) {
			for (auto rowIt = in.begin(); rowIt != in.end(); ++rowIt) {
				auto colIt = rowIt.begin();
				if (colIt == rowIt.end())
					continue;

				typename sofa::MatrixDeriv_t<In1>::RowIterator o1 = out1.writeLine(rowIt.index());
				typename sofa::MatrixDeriv_t<In2>::RowIterator o2 = out2.writeLine(rowIt.index());

				for (; colIt != rowIt.end(); ++colIt) {
					const std::size_t e = colIt.index();
					if (e >= m_elements.size())
						continue;
					const Vec6 lambda = toVec6(colIt.val());
					m_elements[e].addConstraint(lambda, o1);
					sofa::type::Vec<6, SReal> fBeta;
					fromVec6(m_slopeJacobians[e].transpose() * lambda, fBeta);
					o2.addCol(e, fBeta);
				}
			}
		}
		dataMatOut1Const[0]->endEdit();
		dataMatOut2Const[0]->endEdit();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// applyDJT — no-op by design (Gauss–Newton tangent, Eq. 30 of the reference)
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn1, class TIn2, class TOut>
	void LinearStrainElementMapping<TIn1, TIn2, TOut>::applyDJT(const sofa::core::MechanicalParams * /*mparams*/,
																sofa::core::MultiVecDerivId /*inForce*/,
																sofa::core::ConstMultiVecDerivId /*outForce*/) {
		// The reference formulation keeps the Jacobians J₁, J₂, J₃ constant in the tangent
		// (Gauss–Newton). The mapping term ∂(Jᵀf)/∂q is proportional to the strain residual and
		// vanishes at the rest strain; it is the missing exact-Hessian part the paper mentions.
	}

	// ──────────────────────────────────────────────────────────────────────────
	// draw
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn1, class TIn2, class TOut>
	void LinearStrainElementMapping<TIn1, TIn2, TOut>::draw(const sofa::core::visual::VisualParams *vparams) {
		if (!vparams->displayFlags().getShowMechanicalMappings() || this->fromModels1.empty())
			return;
		if (this->d_componentState.getValue() != sofa::core::objectmodel::ComponentState::Valid)
			return;

		const auto stateLifeCycle = vparams->drawTool()->makeStateLifeCycle();
		const auto &poses = this->fromModels1[0]->read(sofa::core::vec_id::read_access::position)->getValue();
		const sofa::type::RGBAColor color = d_color.getValue();
		for (const auto &edge : d_elements.getValue()) {
			if (edge[0] < poses.size() && edge[1] < poses.size())
				vparams->drawTool()->drawLine(poses[edge[0]].getCenter(), poses[edge[1]].getCenter(), color);
		}
	}

} // namespace Cosserat::mapping
