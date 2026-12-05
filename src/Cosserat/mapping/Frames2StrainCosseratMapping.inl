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

#include <Cosserat/mapping/Frames2StrainCosseratMapping.h>
#include <Cosserat/mapping/SofaLieGroupsUtils.h>
#include <sofa/core/Mapping.inl>
#include <sofa/core/objectmodel/BaseContext.h>
#include <sofa/core/visual/VisualParams.h>
#include <sofa/gl/template.h>
#include <sofa/helper/AdvancedTimer.h>
#include <sofa/helper/logging/Message.h>
#include <sofa/helper/visual/DrawTool.h>
#include <sofa/type/Quat.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>
#include <string>

namespace Cosserat::mapping {

	using sofa::core::objectmodel::BaseContext;
	using sofa::helper::AdvancedTimer;
	using sofa::helper::WriteAccessor;
	using sofa::type::RGBAColor;
	using sofa::type::vector;
	using namespace sofa::component::cosserat::liegroups;


	// ──────────────────────────────────────────────────────────────────────────
	// Constructor
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	Frames2StrainCosseratMapping<TIn, TOut>::Frames2StrainCosseratMapping()
		: sofa::core::Mapping<TIn, TOut>()
		, CosseratBeamGeometry<TOut>()
		, d_deformationAxis(initData(&d_deformationAxis, (int)1, "deformationAxis",
									 "Axis to colour-map for the strain visualisation, "
									 "limited to the components of the strain."))
		, d_max(initData(&d_max, (SReal)1.0e-2, "max", "Maximum strain value for the colormap."))
		, d_min(initData(&d_min, (SReal)0.0, "min", "Minimum strain value for the colormap."))
		, d_radius(initData(&d_radius, (SReal)0.05, "radius", "Cylinder radius for the beam visualisation."))
		, d_drawMapBeam(initData(&d_drawMapBeam, true, "nonColored",
								 "If false, the beam is rendered using the strain colormap."))
		, d_color(initData(&d_color,
						   sofa::type::RGBAColor(40 / 255.0, 104 / 255.0, 137 / 255.0, 0.8),
						   "color", "Default beam colour."))
		, d_index(initData(&d_index, "index",
						   "Optional list of section indices to highlight."))
	{
		// Register the Data members owned by the CosseratBeamGeometry mixin
		// (the standard initData() pattern doesn't apply here — see
		// CosseratGeometryMapping.inl for the rationale).
		this->d_curv_abs_section.setName("curv_abs_input");
		this->d_curv_abs_section.setHelp("Curvilinear abscissa of the input sections along the rod");
		this->addData(&this->d_curv_abs_section);

		this->d_curv_abs_frames.setName("curv_abs_output");
		this->d_curv_abs_frames.setHelp("Curvilinear abscissa of the output frames along the rod");
		this->addData(&this->d_curv_abs_frames);

		this->d_debug.setName("debug");
		this->d_debug.setHelp("Enable debug output");
		this->d_debug.setValue(false);
		this->addData(&this->d_debug);

		// Update callback for runtime changes to the discretisation
		this->addUpdateCallback("updateFrames",
			{&this->d_curv_abs_section, &this->d_curv_abs_frames, &this->d_debug},
			[this](const sofa::core::DataTracker &t) {
				SOFA_UNUSED(t);
				msg_info() << "Frames2StrainCosseratMapping updateFrames callback called";
				this->updateGeometryInfo();
				msg_info_when(this->d_debug.getValue()) << "====> Update Callback <====";
				return sofa::core::objectmodel::ComponentState::Valid;
			},
			{});
	}

	// ──────────────────────────────────────────────────────────────────────────
	// init() — bind mechanical states then build geometry
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	void Frames2StrainCosseratMapping<TIn, TOut>::init() {
		msg_info() << "Frames2StrainCosseratMapping init() called";

		m_input  = this->fromModel.get();
		m_output = this->toModel.get();

		if (m_input == nullptr) {
			msg_error() << "Input (frames) mechanical state not found";
			return;
		}
		if (m_output == nullptr) {
			msg_error() << "Output (strain) mechanical state not found";
			return;
		}

		// IMPORTANT ordering note:
		//   updateGeometryInfo() writes into m_frame_properties[i], so we must
		//   seed it with empty entries BEFORE calling it. The legacy code did
		//   this via the derived-class `initialization()` hook on the parent
		//   CosseratGeometryMapping; the new single-input flow seeds inline.
		const auto xfromData = m_input->read(sofa::core::vec_id::read_access::position);
		const auto &frames   = xfromData->getValue();
		this->m_frame_properties.clear();
		this->m_frame_properties.reserve(frames.size());
		for (size_t i = 0; i < frames.size(); ++i) {
			this->m_frame_properties.emplace_back();
		}

		// Build the per-frame topology (frame ↔ section mapping)
		this->updateGeometryInfo();

		// Initialise section properties with zero strain (real values will be
		// computed in apply()).
		typename Out::VecCoord zero_strain;
		const auto &curv_abs_section = this->d_curv_abs_section.getValue();
		if (curv_abs_section.size() >= 2) {
			zero_strain.resize(curv_abs_section.size() - 1);
		}
		this->initializeSectionProperties(zero_strain);

		// Initialise colourmap for the draw() output.
		// (SOFA deleted setColorScheme/reinit; build the palette via the
		//  string constructor instead.)
		m_colorMap = sofa::helper::ColorMap(256, "Blue to Red");

		// Parent init
		Inherit::init();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// computeSections() — constant strain element between the end frames of each section
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	auto Frames2StrainCosseratMapping<TIn, TOut>::computeSections(const sofa::VecCoord_t<In> &frames) const
			-> Sections {
		const auto &curv_abs_sections = this->d_curv_abs_section.getValue();
		const auto &curv_abs_frames   = this->d_curv_abs_frames.getValue();
		const std::size_t nbFrames    = std::min<std::size_t>(frames.size(), curv_abs_frames.size());

		// Frames ordered by abscissa, so that the frames bounding a section are found by bisection.
		std::vector<std::pair<double, unsigned int>> byAbscissa(nbFrames);
		for (std::size_t j = 0; j < nbFrames; ++j)
			byAbscissa[j] = {curv_abs_frames[j], static_cast<unsigned int>(j)};
		std::sort(byAbscissa.begin(), byAbscissa.end());

		// Last frame (in input order) at abscissa s.
		const auto frameAt = [&byAbscissa](const double s) {
			std::optional<unsigned int> found;
			auto it = std::lower_bound(byAbscissa.begin(), byAbscissa.end(), std::make_pair(s - 2e-12, 0u));
			for (; it != byAbscissa.end() && it->first <= s + 2e-12; ++it) {
				if (std::abs(it->first - s) < 1e-12)
					found = std::max(found.value_or(0u), it->second);
			}
			return found;
		};

		Sections sections(curv_abs_sections.empty() ? 0 : curv_abs_sections.size() - 1);
		for (std::size_t i = 0; i < sections.size(); ++i) {
			const double section_start = curv_abs_sections[i];
			const double section_end   = curv_abs_sections[i + 1];

			// The frames bounding the section: others may lie inside it.
			const std::optional<unsigned int> a = frameAt(section_start), b = frameAt(section_end);
			if (!a || !b)
				continue;

			const SE3Types ga = rigidCoordToSE3(frames[*a]);
			const SE3Types gb = rigidCoordToSE3(frames[*b]);
			// Linear strain element with a zero slope: ξ = log(g_a⁻¹ g_b) / h
			const auto k = Element::Kernel::evaluate(ga, gb, Element::Vec6::Zero(), section_end - section_start);
			sections[i] = Section{k.xiBar,
								  Element::make(*a, *b, k, ga.rotation().matrix(), gb.rotation().matrix())};
		}
		return sections;
	}

	template<class TIn, class TOut>
	auto Frames2StrainCosseratMapping<TIn, TOut>::sectionsAt(const sofa::VecCoord_t<In> &frames)
			-> const Sections & {
		const auto &curv_abs_sections = this->d_curv_abs_section.getValue();
		const auto &curv_abs_frames   = this->d_curv_abs_frames.getValue();
		const bool sameFrames =
				frames.size() == m_sectionsFrames.size() &&
				(frames.empty() || std::memcmp(frames.data(), m_sectionsFrames.data(),
											   frames.size() * sizeof(sofa::Coord_t<In>)) == 0);
		if (!sameFrames || curv_abs_sections != m_sectionsCurvAbsInput ||
			curv_abs_frames != m_sectionsCurvAbsOutput) {
			m_sections                = computeSections(frames);
			m_sectionsFrames          = frames;
			m_sectionsCurvAbsInput    = curv_abs_sections;
			m_sectionsCurvAbsOutput   = curv_abs_frames;
		}
		return m_sections;
	}

	// ──────────────────────────────────────────────────────────────────────────
	// apply() — ξ_k = log(g_a⁻¹ · g_b) / h_k
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	void Frames2StrainCosseratMapping<TIn, TOut>::apply(
			const sofa::core::MechanicalParams * /*mparams*/,
			sofa::DataVecCoord_t<Out> &dataVecOut,
			const sofa::DataVecCoord_t<In> &dataVecIn) {

		msg_info_when(this->d_debug.getValue()) << " ########## Apply Function ########";

		if (this->d_componentState.getValue() != sofa::core::objectmodel::ComponentState::Valid)
			return;

		const Sections &sections = sectionsAt(dataVecIn.getValue());

		sofa::VecCoord_t<Out> &strains = *dataVecOut.beginEdit();
		strains.resize(sections.size());
		for (std::size_t i = 0; i < sections.size(); ++i) {
			strains[i].clear();
			if (sections[i]) {
				fromVec6(sections[i]->strain, strains[i]);
			} else {
				msg_warning() << "Could not find boundary frames for section " << i;
			}
		}
		dataVecOut.endEdit();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// applyJ — ξ̇_k = J_a·v_a + J_b·v_b
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	void Frames2StrainCosseratMapping<TIn, TOut>::applyJ(
			const sofa::core::MechanicalParams * /*mparams*/,
			sofa::DataVecDeriv_t<Out> &dataVecOut,
			const sofa::DataVecDeriv_t<In> &dataVecIn) {

		if (this->d_componentState.getValue() != sofa::core::objectmodel::ComponentState::Valid)
			return;

		msg_info_when(this->d_debug.getValue())
			<< " ########## Frames2StrainCosseratMapping ApplyJ Function ########";

		const sofa::VecDeriv_t<In> &frame_vel = dataVecIn.getValue();
		const Sections &sections =
				sectionsAt(m_input->read(sofa::core::vec_id::read_access::position)->getValue());

		sofa::VecDeriv_t<Out> &strain_vel = *dataVecOut.beginEdit();
		strain_vel.resize(sections.size());
		for (std::size_t i = 0; i < sections.size(); ++i) {
			strain_vel[i].clear();
			if (sections[i])
				fromVec6(sections[i]->element.strainRate(frame_vel), strain_vel[i]);
		}
		dataVecOut.endEdit();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// applyJT — propagate strain forces back to frame forces
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	void Frames2StrainCosseratMapping<TIn, TOut>::applyJT(
			const sofa::core::MechanicalParams * /*mparams*/,
			sofa::DataVecDeriv_t<In> &dataVecOut,
			const sofa::DataVecDeriv_t<Out> &dataVecIn) {

		if (this->d_componentState.getValue() != sofa::core::objectmodel::ComponentState::Valid)
			return;

		msg_info_when(this->d_debug.getValue())
			<< " ########## Frames2StrainCosseratMapping ApplyJT Force Function ########";

		const sofa::VecDeriv_t<Out> &strainForces = dataVecIn.getValue();
		const sofa::VecCoord_t<In> &framePositions =
				m_input->read(sofa::core::vec_id::read_access::position)->getValue();
		const Sections &sections = sectionsAt(framePositions);

		sofa::VecDeriv_t<In> &frameForces = *dataVecOut.beginEdit();
		frameForces.resize(framePositions.size());
		for (std::size_t i = 0; i < sections.size() && i < strainForces.size(); ++i) {
			if (sections[i])
				sections[i]->element.addForces(toVec6(strainForces[i]), frameForces);
		}
		dataVecOut.endEdit();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// applyJT — constraint version
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	void Frames2StrainCosseratMapping<TIn, TOut>::applyJT(
			const sofa::core::ConstraintParams * /*cparams*/,
			sofa::DataMatrixDeriv_t<In> &dataMatOut,
			const sofa::DataMatrixDeriv_t<Out> &dataMatIn) {

		if (this->d_componentState.getValue() != sofa::core::objectmodel::ComponentState::Valid)
			return;

		msg_info_when(this->d_debug.getValue())
			<< " ########## Frames2StrainCosseratMapping ApplyJT Constraint Function ########";

		const sofa::MatrixDeriv_t<Out> &in = dataMatIn.getValue();
		const Sections &sections =
				sectionsAt(m_input->read(sofa::core::vec_id::read_access::position)->getValue());

		sofa::MatrixDeriv_t<In> &out = *dataMatOut.beginEdit();
		for (auto rowIt = in.begin(); rowIt != in.end(); ++rowIt) {
			if (rowIt.begin() == rowIt.end())
				continue;

			typename sofa::MatrixDeriv_t<In>::RowIterator o = out.writeLine(rowIt.index());
			for (auto colIt = rowIt.begin(); colIt != rowIt.end(); ++colIt) {
				const std::size_t i = colIt.index();
				if (i < sections.size() && sections[i])
					sections[i]->element.addConstraint(toVec6(colIt.val()), o);
			}
		}
		dataMatOut.endEdit();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// applyDJT — geometric stiffness (not yet implemented)
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	void Frames2StrainCosseratMapping<TIn, TOut>::applyDJT(
			const sofa::core::MechanicalParams * /*mparams*/,
			sofa::core::MultiVecDerivId          /*inForce*/,
			sofa::core::ConstMultiVecDerivId     /*outForce*/) {
		static thread_local bool s_warned = false;
		if (!s_warned) {
			s_warned = true;
			msg_warning() << "applyDJT() is not implemented for Frames2StrainCosseratMapping. "
							 "Geometric stiffness is missing — implicit solvers may converge poorly "
							 "on large deformations.";
		}
	}

	// ──────────────────────────────────────────────────────────────────────────
	// computeBBox / draw
	// ──────────────────────────────────────────────────────────────────────────
	template<class TIn, class TOut>
	void Frames2StrainCosseratMapping<TIn, TOut>::computeBBox(
			const sofa::core::ExecParams *params, bool onlyVisible) {
		Inherit::computeBBox(params, onlyVisible);
	}

	template<class TIn, class TOut>
	void Frames2StrainCosseratMapping<TIn, TOut>::draw(const sofa::core::visual::VisualParams *vparams) {
		if (!vparams->displayFlags().getShowMechanicalMappings())
			return;

		const auto stateLifeCycle = vparams->drawTool()->makeStateLifeCycle();

		// Strain output (for colourmap)
		const auto strainData = m_output->read(sofa::core::vec_id::read_access::position);
		const auto xPos       = strainData->getValue();

		// Frames input (positions to draw the rod)
		const auto framesData = m_input->read(sofa::core::vec_id::read_access::position);
		const auto xData      = framesData->getValue();

		vector<sofa::type::Vec3> positions;
		positions.reserve(xData.size());
		for (unsigned int i = 0; i < xData.size(); ++i)
			positions.push_back(xData[i].getCenter());

		RGBAColor drawColor = d_color.getValue();
		for (unsigned int i = 0; i + 1 < positions.size(); ++i)
			vparams->drawTool()->drawCylinder(positions[i], positions[i + 1], d_radius.getValue(), drawColor);

		SReal min = d_min.getValue();
		SReal max = d_max.getValue();
		sofa::helper::ColorMap::evaluator<SReal> _eval = m_colorMap.getEvaluator(min, max);

		glLineWidth(d_radius.getValue());
		glBegin(GL_LINES);
		if (d_drawMapBeam.getValue()) {
			RGBAColor colorL = drawColor;
			glColor4f(colorL[0], colorL[1], colorL[2], colorL[3]);
			for (unsigned int i = 0; i + 1 < positions.size(); ++i) {
				vparams->drawTool()->drawLine(positions[i], positions[i + 1], colorL);
			}
		} else {
			for (unsigned int i = 0; i + 1 < positions.size(); ++i) {
				int j = (i < this->m_frame_to_section_indices.size())
								? static_cast<int>(this->m_frame_to_section_indices[i]) - 1
								: 0;
				if (j >= 0 && j < static_cast<int>(xPos.size())) {
					const int axis = std::clamp(d_deformationAxis.getValue(), 0,
												static_cast<int>(Out::deriv_total_size) - 1);
					RGBAColor color = _eval(xPos[j][axis]);
					vparams->drawTool()->drawLine(positions[i], positions[i + 1], color);
				}
			}
		}
		glLineWidth(1);
		glEnd();
	}

} // namespace Cosserat::mapping
