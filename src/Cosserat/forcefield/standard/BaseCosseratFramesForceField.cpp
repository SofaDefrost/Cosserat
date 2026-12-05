#include <Cosserat/forcefield/standard/BaseCosseratFramesForceField.h>
#include <Cosserat/forcefield/standard/BeamSectionStiffness.h>
#include <Cosserat/mapping/TwoNodeElement.h>

#include <sofa/core/behavior/BaseLinearSolver.h>
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/logging/Message.h>
#include <sofa/helper/visual/DrawTool.h>

#include <cmath>
#include <cstdlib>
#include <string>

namespace sofa::component::forcefield {

	using Cosserat::mapping::rigidCoordToSE3;
	using Cosserat::mapping::toVec6;
	namespace vec_id = sofa::core::vec_id;

	namespace {
		/// [v ; w] -> Tᵀ [v ; w] = [v ; w + d × v]: wrench at b moved to a.
		Eigen::Matrix<double, 6, 1> transportWrench(const Eigen::Matrix<double, 6, 1> &y, const Eigen::Vector3d &d) {
			Eigen::Matrix<double, 6, 1> r = y;
			r.tail<3>() += d.cross(y.head<3>());
			return r;
		}
	} // namespace

	BaseCosseratFramesForceField::BaseCosseratFramesForceField()
		: d_elements(initData(&d_elements, "elements",
							  "Frame pairs (a, b) of the elements. Empty: the chain (0,1), (1,2), ..."))
		, d_restStrain(initData(&d_restStrain, "restStrain",
								"Rest strains [kappa ; nu], one per element or a single one. Empty: computed from "
								"the rest positions of the frames."))
		, d_variantSections(initData(&d_variantSections, false, "variantSections",
									 "One Young's modulus and Poisson's ratio per element."))
		, d_youngModulusList(initData(&d_youngModulusList, "youngModulusList", "Young's modulus of each element."))
		, d_poissonRatioList(initData(&d_poissonRatioList, "poissonRatioList", "Poisson's ratio of each element."))
		, d_useInertiaParams(initData(&d_useInertiaParams, false, "useInertiaParams",
									  "Use GI, EIy, EIz, EA and GA instead of the material and the section."))
		, d_GI(initData(&d_GI, "GI", "Torsional rigidity"))
		, d_GA(initData(&d_GA, "GA", "Shear rigidity"))
		, d_EA(initData(&d_EA, "EA", "Axial rigidity"))
		, d_EIy(initData(&d_EIy, "EIy", "Bending rigidity around y"))
		, d_EIz(initData(&d_EIz, "EIz", "Bending rigidity around z"))
		, d_strain(initData(&d_strain, "strain", "Output: strain of each element at the last force computation."))
		, d_color(initData(&d_color, sofa::type::RGBAColor(40 / 255.0, 104 / 255.0, 137 / 255.0, 0.8), "color",
						   "Colour used to draw the elements.")) {
		d_strain.setReadOnly(true);
	}

	// ──────────────────────────────────────────────────────────────────────────
	// Initialisation
	// ──────────────────────────────────────────────────────────────────────────
	void BaseCosseratFramesForceField::init() {
		m_ready = false;
		// binds the state, validates the material, then calls reinit()
		Inherit::init();
		if (!m_ready)
			this->d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
	}

	void BaseCosseratFramesForceField::reinit() {
		using sofa::core::objectmodel::ComponentState;
		Inherit::reinit(); // cross-section properties
		m_linearised = false;
		m_ready = setupElements() && setupStiffness() && initElementData();
		if (m_ready) {
			updateRestStrains(true);
			checkLinearSolver();
		}
		this->d_componentState.setValue(m_ready ? ComponentState::Valid : ComponentState::Invalid);
	}

	void BaseCosseratFramesForceField::reset() {
		m_linearised = false;
	}

	bool BaseCosseratFramesForceField::setupElements() {
		if (!this->mstate) {
			msg_error() << "No Rigid3 mechanical state found.";
			return false;
		}
		const VecCoord &x0 = this->mstate->read(vec_id::read_access::restPosition)->getValue();
		m_nbNodes = x0.size();

		sofa::type::vector<Edge> edges = d_elements.getValue();
		if (edges.empty())
			for (unsigned int i = 0; i + 1 < m_nbNodes; ++i)
				edges.push_back(Edge{i, i + 1});
		if (edges.empty()) {
			msg_error() << "No element: at least two frames are required.";
			return false;
		}

		const auto &lengths = this->d_length.getValue();
		if (!lengths.empty() && lengths.size() != edges.size()) {
			msg_error() << "'length' must be empty or hold one value per element (" << edges.size() << "), got "
						<< lengths.size() << ".";
			return false;
		}

		m_elements.assign(edges.size(), Element());
		for (std::size_t e = 0; e < edges.size(); ++e) {
			Element &element = m_elements[e];
			element.a = edges[e][0];
			element.b = edges[e][1];
			if (element.a >= m_nbNodes || element.b >= m_nbNodes || element.a == element.b) {
				msg_error() << "Element " << e << " = (" << element.a << ", " << element.b << ") is invalid for "
							<< m_nbNodes << " frames.";
				return false;
			}
			element.length = lengths.empty() ? (x0[element.b].getCenter() - x0[element.a].getCenter()).norm()
											 : static_cast<double>(lengths[e]);
			if (!(element.length > 1e-12)) {
				msg_error() << "Element " << e << " has a non-positive length (" << element.length << ").";
				return false;
			}
		}
		m_tangents.assign(m_elements.size(), ElementTangent());
		return true;
	}

	bool BaseCosseratFramesForceField::setupStiffness() {
		const std::size_t n = m_elements.size();
		const bool variant = d_variantSections.getValue();
		const bool inertia = d_useInertiaParams.getValue();
		if (variant && inertia)
			msg_warning() << "variantSections is not supported together with useInertiaParams: "
							 "the same inertia parameters are used for every element.";
		const auto &youngs = d_youngModulusList.getValue();
		const auto &poissons = d_poissonRatioList.getValue();
		const bool useLists = variant && !inertia && youngs.size() == n && poissons.size() == n;
		if (variant && !inertia && !useLists)
			msg_error() << "variantSections: youngModulusList (" << youngs.size() << ") and poissonRatioList ("
						<< poissons.size() << ") must hold one value per element (" << n
						<< "). The common youngModulus and poissonRatio are used.";

		for (std::size_t e = 0; e < n; ++e) {
			const SofaMat66 K =
					inertia ? beamInertiaStiffness66<Real>(d_GI.getValue(), d_EIy.getValue(), d_EIz.getValue(),
														   d_EA.getValue(), d_GA.getValue())
							: beamSectionStiffness66<Real>(useLists ? youngs[e] : this->d_youngModulus.getValue(),
														   useLists ? poissons[e] : this->d_poissonRatio.getValue(),
														   this->J, this->Iy, this->Iz, this->m_crossSectionArea);
			for (int i = 0; i < 6; ++i)
				for (int j = 0; j < 6; ++j)
					m_elements[e].stiffness(i, j) = K[i][j];
		}
		return true;
	}

	void BaseCosseratFramesForceField::updateRestStrains(bool force) {
		const auto *restData = this->mstate->read(vec_id::read_access::restPosition);
		const int restPositionCounter = restData->getCounter();
		const int restStrainCounter = d_restStrain.getCounter();
		if (!force && restPositionCounter == m_restPositionCounter && restStrainCounter == m_restStrainCounter)
			return;
		m_restPositionCounter = restPositionCounter;
		m_restStrainCounter = restStrainCounter;

		const auto &given = d_restStrain.getValue();
		const std::size_t n = m_elements.size();
		if (given.size() == n || given.size() == 1) {
			for (std::size_t e = 0; e < n; ++e)
				m_elements[e].restStrain = toVec6(given[given.size() == 1 ? 0 : e]);
			return;
		}
		msg_error_when(!given.empty()) << "'restStrain' must be empty or hold 1 or " << n << " values, got "
									   << given.size() << ". The rest positions are used.";
		const VecCoord &x0 = restData->getValue();
		if (x0.size() != m_nbNodes)
			return;
		for (std::size_t e = 0; e < n; ++e)
			m_elements[e].restStrain = restStrainFromPoses(e, rigidCoordToSE3(x0[m_elements[e].a]),
														   rigidCoordToSE3(x0[m_elements[e].b]));
	}

	void BaseCosseratFramesForceField::checkLinearSolver() {
		const auto *solver =
				this->sofa::core::objectmodel::BaseObject::getContext()->get<sofa::core::behavior::BaseLinearSolver>();
		if (!solver || solver->getTemplateName().find("BTD") == std::string::npos)
			return;
		for (const Element &element : m_elements) {
			if (std::abs(static_cast<int>(element.a) - static_cast<int>(element.b)) != 1) {
				msg_error() << "Element (" << element.a << ", " << element.b << ") does not join consecutive frames: "
							<< "the block tridiagonal solver '" << solver->getName()
							<< "' cannot hold this matrix. Use a sparse solver.";
				m_ready = false;
				return;
			}
		}
	}

	// ──────────────────────────────────────────────────────────────────────────
	// Evaluation
	// ──────────────────────────────────────────────────────────────────────────
	bool BaseCosseratFramesForceField::samePositions(const VecCoord &x, const VecCoord &y) {
		if (x.size() != y.size())
			return false;
		for (std::size_t i = 0; i < x.size(); ++i) {
			for (int k = 0; k < 3; ++k)
				if (x[i].getCenter()[k] != y[i].getCenter()[k])
					return false;
			for (int k = 0; k < 4; ++k)
				if (x[i].getOrientation()[k] != y[i].getOrientation()[k])
					return false;
		}
		return true;
	}

	void BaseCosseratFramesForceField::evaluate(const VecCoord &x, const VecDeriv &v) {
		beginEvaluation(x, v);
		m_poses.resize(x.size());
		for (std::size_t i = 0; i < x.size(); ++i)
			m_poses[i] = rigidCoordToSE3(x[i]);
		// independent elements
		for (std::size_t e = 0; e < m_elements.size(); ++e) {
			const unsigned int a = m_elements[e].a, b = m_elements[e].b;
			ElementTangent &tangent = m_tangents[e];
			tangent.lever = m_poses[b].translation() - m_poses[a].translation();
			computeElement(e, m_poses[a], m_poses[b], tangent);
		}
		m_linearised = true;
		endEvaluation();
	}

	bool BaseCosseratFramesForceField::ensureLinearised() {
		if (!m_ready)
			return false;
		if (m_linearised)
			return true;
		const VecCoord &x = this->mstate->read(vec_id::read_access::position)->getValue();
		if (x.size() != m_nbNodes)
			return false;
		updateRestStrains(false);
		evaluate(x, this->mstate->read(vec_id::read_access::velocity)->getValue());
		return true;
	}

	// ──────────────────────────────────────────────────────────────────────────
	// ForceField
	// ──────────────────────────────────────────────────────────────────────────
	void BaseCosseratFramesForceField::addForce(const sofa::core::MechanicalParams * /*mparams*/, DataVecDeriv &d_f,
												const DataVecCoord &d_x, const DataVecDeriv &d_v) {
		if (!m_ready)
			return;
		const VecCoord &x = d_x.getValue();
		if (x.size() != m_nbNodes) {
			msg_error() << "The number of frames changed from " << m_nbNodes << " to " << x.size() << ".";
			return;
		}
		updateRestStrains(false);
		evaluate(x, d_v.getValue());

		auto f = sofa::helper::getWriteAccessor(d_f);
		f.resize(x.size());
		for (std::size_t e = 0; e < m_elements.size(); ++e) {
			const ElementTangent &tangent = m_tangents[e];
			const Vector6 fa = transportWrench(tangent.wrench, tangent.lever);
			Deriv &a = f[m_elements[e].a];
			Deriv &b = f[m_elements[e].b];
			for (int k = 0; k < 6; ++k) {
				a[k] += fa[k];
				b[k] -= tangent.wrench[k];
			}
		}

		auto strain = sofa::helper::getWriteOnlyAccessor(d_strain);
		strain.resize(m_elements.size());
		for (std::size_t e = 0; e < m_elements.size(); ++e)
			Cosserat::mapping::fromVec6(m_tangents[e].strain, strain[e]);
	}

	void BaseCosseratFramesForceField::addDForce(const sofa::core::MechanicalParams *mparams, DataVecDeriv &d_df,
												 const DataVecDeriv &d_dx) {
		const double k = static_cast<double>(mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue()));
		if (!ensureLinearised())
			return;
		tangentUsed();
		const VecDeriv &dx = d_dx.getValue();
		if (dx.size() != m_nbNodes)
			return;
		auto df = sofa::helper::getWriteAccessor(d_df);
		df.resize(dx.size());
		for (std::size_t e = 0; e < m_elements.size(); ++e) {
			const ElementTangent &tangent = m_tangents[e];
			const unsigned int a = m_elements[e].a, b = m_elements[e].b;
			const Vector6 y = k * (tangent.stiffness * relativeTwist(toVec6(dx[a]), toVec6(dx[b]), tangent.lever));
			const Vector6 ya = transportWrench(y, tangent.lever);
			for (int i = 0; i < 6; ++i) {
				df[a][i] += ya[i];
				df[b][i] -= y[i];
			}
		}
	}

	template<class AddBlock>
	void BaseCosseratFramesForceField::forEachStiffnessBlock(AddBlock &&add) {
		// The diagonal blocks are summed here, so that the matrix receives each block only once.
		m_diagonalBlocks.assign(m_nbNodes, Matrix6::Zero());
		m_hasElement.assign(m_nbNodes, 0);
		for (std::size_t e = 0; e < m_elements.size(); ++e) {
			const ElementTangent &tangent = m_tangents[e];
			const unsigned int a = m_elements[e].a, b = m_elements[e].b;
			const Matrix6 &M = tangent.stiffness;
			const Matrix3 D = Cosserat::mapping::SE3Lie::SO3Type::hat(tangent.lever);

			// X = Tᵀ M, and Tᵀ M T = X T
			Matrix6 X = M;
			X.template bottomRows<3>().noalias() += D * M.template topRows<3>();
			Matrix6 Kaa = X;
			Kaa.template rightCols<3>().noalias() -= X.template leftCols<3>() * D;

			add(a, b, X); // −K_ab = Tᵀ M
			add(b, a, Matrix6(X.transpose()));
			m_diagonalBlocks[a] -= Kaa;
			m_diagonalBlocks[b] -= M;
			m_hasElement[a] = m_hasElement[b] = 1;
		}
		for (std::size_t i = 0; i < m_nbNodes; ++i)
			if (m_hasElement[i])
				add(static_cast<unsigned int>(i), static_cast<unsigned int>(i), m_diagonalBlocks[i]);
	}

	namespace {
		sofa::type::Mat<6, 6, SReal> toSofa(const Eigen::Matrix<double, 6, 6> &m, double factor) {
			sofa::type::Mat<6, 6, SReal> r;
			for (int i = 0; i < 6; ++i)
				for (int j = 0; j < 6; ++j)
					r[i][j] = static_cast<SReal>(factor * m(i, j));
			return r;
		}
	} // namespace

	void BaseCosseratFramesForceField::buildStiffnessMatrix(sofa::core::behavior::StiffnessMatrix *matrix) {
		if (!ensureLinearised())
			return;
		tangentUsed();
		auto dfdx = matrix->getForceDerivativeIn(this->mstate.get()).withRespectToPositionsIn(this->mstate.get());
		forEachStiffnessBlock([&dfdx](unsigned int i, unsigned int j, const Matrix6 &block) {
			dfdx(6 * i, 6 * j) += toSofa(block, 1.0);
		});
	}

	void BaseCosseratFramesForceField::addKToMatrix(sofa::linearalgebra::BaseMatrix *matrix, SReal kFact,
													unsigned int &offset) {
		if (!ensureLinearised())
			return;
		tangentUsed();
		const unsigned int start = offset;
		forEachStiffnessBlock([matrix, kFact, start](unsigned int i, unsigned int j, const Matrix6 &block) {
			matrix->add(start + 6 * i, start + 6 * j, toSofa(block, kFact));
		});
	}

	SReal BaseCosseratFramesForceField::getPotentialEnergy(const sofa::core::MechanicalParams * /*mparams*/,
														   const DataVecCoord &d_x) const {
		const VecCoord &x = d_x.getValue();
		if (!m_ready || x.size() != m_nbNodes)
			return 0.0;
		beginEnergy(x);
		double energy = 0.0;
		for (std::size_t e = 0; e < m_elements.size(); ++e)
			energy += computeElementEnergy(e, rigidCoordToSE3(x[m_elements[e].a]), rigidCoordToSE3(x[m_elements[e].b]));
		return static_cast<SReal>(energy);
	}

	void BaseCosseratFramesForceField::draw(const sofa::core::visual::VisualParams *vparams) {
		if (!m_ready || !vparams->displayFlags().getShowForceFields())
			return;
		const auto stateLifeCycle = vparams->drawTool()->makeStateLifeCycle();
		const VecCoord &x = this->mstate->read(vec_id::read_access::position)->getValue();
		for (const Element &element : m_elements)
			if (element.a < x.size() && element.b < x.size())
				vparams->drawTool()->drawLine(x[element.a].getCenter(), x[element.b].getCenter(), d_color.getValue());
	}

} // namespace sofa::component::forcefield
