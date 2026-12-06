#include <Cosserat/forcefield/standard/LinearStrainElementForceField.h>
#include <Cosserat/mapping/TwoNodeElement.h>

#include <sofa/core/ObjectFactory.h>
#include <sofa/helper/logging/Message.h>
#include <sofa/simulation/events/AnimateBeginEvent.h>
#include <sofa/simulation/events/AnimateEndEvent.h>

#include <Eigen/Geometry>

#include <cmath>
#include <string>

namespace sofa::component::forcefield {

	using Cosserat::mapping::fromVec6;
	using Cosserat::mapping::toVec6;
	namespace vec_id = sofa::core::vec_id;

	namespace {
		using LSE = LinearStrainElementForceField::LSE;

		/// LSE::evaluate restricted to ξ̄, J₂ and J₃, with the inverse of A = h I − h³/12 ad_β written out: A is
		/// block lower triangular, [[P, 0], [Q, P]]. The generic 6x6 solves took most of the element time.
		struct ElementKinematics {
			Eigen::Matrix<double, 6, 1> xiBar;
			Eigen::Matrix<double, 6, 6> J2;
			Eigen::Matrix<double, 6, 6> J3;
		};

		ElementKinematics elementKinematics(const LSE::SE3Type &ga, const LSE::SE3Type &gb,
											const Eigen::Matrix<double, 6, 1> &beta, double h) {
			const LSE::Mat6 A = LSE::computeA(beta, h);
			const Eigen::Matrix3d Pi = A.block<3, 3>(0, 0).inverse();
			LSE::Mat6 inverse;
			inverse.block<3, 3>(0, 0) = Pi;
			inverse.block<3, 3>(3, 3) = Pi;
			inverse.block<3, 3>(0, 3).setZero();
			inverse.block<3, 3>(3, 0).noalias() = -Pi * (A.block<3, 3>(3, 0) * Pi);

			const LSE::Vec6 omega = ga.inverse().compose(gb).log();
			ElementKinematics k;
			k.xiBar.noalias() = inverse * omega;
			const LSE::Mat6 jrInverse = LSE::SE3Type::rightJacobianInverse(omega);
			k.J2.noalias() = inverse * jrInverse;
			const LSE::Mat6 adjoint = LSE::SE3Type::ad(k.xiBar);
			k.J3.noalias() = -(h * h * h / 12.0) * (inverse * adjoint);
			return k;
		}

		/// Solves H X = B in place, H symmetric positive definite (Cholesky, fixed size: the loops unroll).
		template<int Columns>
		void solveSymmetricPositive(const Eigen::Matrix<double, 6, 6> &H,
									Eigen::Matrix<double, 6, Columns, Eigen::RowMajor> &B) {
			double L[6][6], inverseDiagonal[6];
			for (int i = 0; i < 6; ++i) {
				for (int j = 0; j <= i; ++j) {
					double value = H(i, j);
					for (int k = 0; k < j; ++k)
						value -= L[i][k] * L[j][k];
					if (i == j) {
						L[i][i] = std::sqrt(value);
						inverseDiagonal[i] = 1.0 / L[i][i];
					} else {
						L[i][j] = value * inverseDiagonal[j];
					}
				}
			}
			for (int i = 0; i < 6; ++i) {
				for (int k = 0; k < i; ++k)
					B.row(i) -= L[i][k] * B.row(k);
				B.row(i) *= inverseDiagonal[i];
			}
			for (int i = 5; i >= 0; --i) {
				for (int k = i + 1; k < 6; ++k)
					B.row(i) -= L[k][i] * B.row(k);
				B.row(i) *= inverseDiagonal[i];
			}
		}

		/// d = p_b − p_a
		Eigen::Vector3d rigidLever(const sofa::defaulttype::Rigid3Types::VecCoord &x, unsigned int a, unsigned int b) {
			const auto d = x[b].getCenter() - x[a].getCenter();
			return Eigen::Vector3d(d[0], d[1], d[2]);
		}

		/// World increment [Δp ; log(q q₀*)] that takes the frame x0 to x, as applied by SOFA to a Rigid3.
		Eigen::Matrix<double, 6, 1> frameIncrement(const sofa::defaulttype::Rigid3Types::Coord &x0,
												   const sofa::defaulttype::Rigid3Types::Coord &x) {
			const auto quaternion = [](const sofa::defaulttype::Rigid3Types::Coord &c) {
				const auto &q = c.getOrientation();
				return Eigen::Quaterniond(q[3], q[0], q[1], q[2]);
			};
			const Eigen::AngleAxisd rotation(quaternion(x) * quaternion(x0).conjugate());
			Eigen::Matrix<double, 6, 1> result;
			for (int k = 0; k < 3; ++k)
				result[k] = x.getCenter()[k] - x0.getCenter()[k];
			result.tail<3>() = rotation.angle() * rotation.axis();
			return result;
		}
	} // namespace

	LinearStrainElementForceField::LinearStrainElementForceField()
		: d_slopes(initData(&d_slopes, "slopes",
							"State: strain slope of each element. Initial value, then updated at each step. "
							"Empty: zero."))
		, d_restSlopes(initData(&d_restSlopes, "restSlopes",
								"Rest strain slope of each element. Empty: zero.")) {
		this->f_listening.setValue(true);
	}

	void LinearStrainElementForceField::init() {
		Inherit::init();
		m_initialSlopes = d_slopes.getValue();
		this->f_listening.setValue(true);
	}

	void LinearStrainElementForceField::reset() {
		Inherit::reset();
		d_slopes.setValue(m_initialSlopes);
		m_slopeRate.assign(getNbElements(), Vector6::Zero());
		m_solveOpen = false;
		m_currentIsNew = false;
	}

	bool LinearStrainElementForceField::initElementData() {
		const std::size_t n = getNbElements();
		for (auto *data : {&d_slopes, &d_restSlopes}) {
			if (data->getValue().empty()) {
				data->setValue(sofa::type::vector<SofaVec6>(n, SofaVec6()));
			} else if (data->getValue().size() != n) {
				msg_error() << "'" << data->getName() << "' must be empty or hold one value per element (" << n
							<< "), got " << data->getValue().size() << ".";
				return false;
			}
		}
		m_current.slopes.assign(n, Slope());
		m_committed.slopes.assign(n, Slope());
		m_slopeRate.assign(n, Vector6::Zero());
		m_committedTwist.assign(n, Vector6::Zero());
		m_evaluationBeta.assign(n, Vector6::Zero());
		m_energyBeta.assign(n, Vector6::Zero());
		m_restBeta.resize(n);
		for (std::size_t e = 0; e < n; ++e)
			m_restBeta[e] = toVec6(d_restSlopes.getValue()[e]);
		m_solveOpen = false;
		m_currentIsNew = false;
		m_schemeChecked = false;
		return true;
	}

	LinearStrainElementForceField::Vector6
	LinearStrainElementForceField::restStrainFromPoses(std::size_t e, const SE3Type &ga, const SE3Type &gb) const {
		return LSE::meanStrain(ga, gb, m_restBeta[e], elements()[e].length);
	}

	// ──────────────────────────────────────────────────────────────────────────
	// Evaluation and condensation
	// ──────────────────────────────────────────────────────────────────────────
	void LinearStrainElementForceField::beginEvaluation(const VecCoord &x, const VecDeriv &v) {
		const std::size_t n = getNbElements();
		const auto &restSlopes = d_restSlopes.getValue();
		if (restSlopes.size() == n)
			for (std::size_t e = 0; e < n; ++e)
				m_restBeta[e] = toVec6(restSlopes[e]);

		const bool moved = m_solveOpen && !samePositions(x, m_committed.x);
		const auto &slopes = d_slopes.getValue();
		for (std::size_t e = 0; e < n; ++e) {
			if (moved)
				m_evaluationBeta[e] = recoverSlope(e, x, v);
			else if (m_solveOpen)
				m_evaluationBeta[e] = m_committed.slopes[e].beta;
			else
				m_evaluationBeta[e] = slopes.size() == n ? toVec6(slopes[e]) : Vector6::Zero().eval();
		}
		m_current.x = x;
		m_current.v = v;
		m_current.slopes.resize(n);
	}

	void LinearStrainElementForceField::computeElement(std::size_t e, const SE3Type &ga, const SE3Type &gb,
													   ElementTangent &out) {
		const Element &element = elements()[e];
		const double h = element.length;
		const double slopeWeight = h * h * h / 12.0;
		const Matrix6 &K = element.stiffness;
		const Vector6 &beta = m_evaluationBeta[e];

		const ElementKinematics k = elementKinematics(ga, gb, beta, h);
		const Vector6 Ke = K * (k.xiBar - element.restStrain);
		const Matrix6 C = h * k.J3.transpose() * K;
		const Matrix6 H = C * k.J3 + slopeWeight * K;
		const Vector6 g = h * k.J3.transpose() * Ke + slopeWeight * (K * (beta - m_restBeta[e]));

		// [X | y] = H⁻¹ [C | g]; H is symmetric positive definite: K is, and J₃ᵀKJ₃ is positive
		Eigen::Matrix<double, 6, 7, Eigen::RowMajor> solved;
		solved << C, g;
		solveSymmetricPositive(H, solved);
		const Matrix6 X = solved.leftCols<6>();
		const Vector6 y = solved.col(6);

		const Matrix6 Jb = worldJacobian(k.J2, gb.rotation().matrix());
		const Matrix6 effective = h * K - C.transpose() * X;
		const Vector6 sigma = h * Ke - C.transpose() * y;

		out.strain = k.xiBar;
		out.wrench.noalias() = Jb.transpose() * sigma;
		const Matrix6 CJ = effective * Jb;
		out.stiffness.noalias() = Jb.transpose() * CJ;

		Slope &slope = m_current.slopes[e];
		slope.beta = beta;
		slope.y = y;
		slope.Z.noalias() = X * Jb;
	}

	// ──────────────────────────────────────────────────────────────────────────
	// Slope state
	// ──────────────────────────────────────────────────────────────────────────
	double LinearStrainElementForceField::timeStep() const {
		return m_dt > 0.0 ? m_dt : this->sofa::core::objectmodel::BaseObject::getContext()->getDt();
	}

	LinearStrainElementForceField::Integration LinearStrainElementForceField::readIntegration() {
		using sofa::core::behavior::BaseIntegrationScheme;
		auto *scheme = this->sofa::core::objectmodel::BaseObject::getContext()->get<BaseIntegrationScheme>();

		Integration result;
		result.dt = timeStep();
		double schemeRayleigh = 0.0;
		bool firstOrder = false;
		if (scheme) {
			result.isStatic = scheme->getVelocityIntegrationFactor() == 0;
			if (const auto *data = dynamic_cast<const sofa::Data<SReal> *>(scheme->findData("rayleighStiffness")))
				schemeRayleigh = data->getValue();
			if (const auto *data = dynamic_cast<const sofa::Data<bool> *>(scheme->findData("firstOrder")))
				firstOrder = data->getValue();
		}
		if (!m_schemeChecked) {
			m_schemeChecked = true;
			const std::string name = scheme ? scheme->getClassName() : std::string();
			msg_warning_when(name != "EulerImplicitIntegrationScheme" && name != "StaticEquilibriumIntegrationScheme")
					<< "The slopes are updated as for an implicit Euler step; the integration scheme '" << name
					<< "' is not supported.";
		}
		if (!result.isStatic && !firstOrder) {
			const double own = this->rayleighStiffness.getValue();
			const double tau = result.dt + schemeRayleigh + own;
			if (tau > 0.0) {
				result.gamma = result.dt / tau;
				result.lambda = own / tau;
			}
		}
		return result;
	}

	LinearStrainElementForceField::Vector6
	LinearStrainElementForceField::recoverSlope(std::size_t e, const VecCoord &x, const VecDeriv &v) const {
		const Element &element = elements()[e];
		const Slope &slope = m_committed.slopes[e];
		const unsigned int a = element.a, b = element.b;
		if (a >= x.size() || b >= x.size() || a >= v.size() || b >= v.size())
			return slope.beta;

		const Integration &step = m_integration;
		const Vector3 lever = rigidLever(m_committed.x, a, b);
		const Vector6 qa = step.isStatic ? frameIncrement(m_committed.x[a], x[a]) : Vector6(step.dt * toVec6(v[a]));
		const Vector6 qb = step.isStatic ? frameIncrement(m_committed.x[b], x[b]) : Vector6(step.dt * toVec6(v[b]));

		Vector6 beta = slope.beta - step.gamma * slope.y - slope.Z * relativeTwist(qa, qb, lever);
		if (step.lambda != 0.0)
			beta += step.lambda * step.dt * (m_slopeRate[e] + slope.Z * m_committedTwist[e]);
		return beta;
	}

	void LinearStrainElementForceField::writeSlopes(const std::vector<Slope> &slopes) {
		auto data = sofa::helper::getWriteOnlyAccessor(d_slopes);
		data.resize(slopes.size());
		for (std::size_t e = 0; e < slopes.size(); ++e)
			fromVec6(slopes[e].beta, data[e]);
	}

	void LinearStrainElementForceField::tangentUsed() {
		if (!m_currentIsNew)
			return;
		const std::size_t n = getNbElements();
		const double dt = timeStep();
		// a previous system was built since the last end of step (sub-steps, Newton iterations)
		if (m_solveOpen && dt > 0.0)
			for (std::size_t e = 0; e < n; ++e)
				m_slopeRate[e] = (m_current.slopes[e].beta - m_committed.slopes[e].beta) / dt;

		std::swap(m_committed, m_current);
		m_integration = readIntegration();
		for (std::size_t e = 0; e < n; ++e) {
			const Element &element = elements()[e];
			m_committedTwist[e] = relativeTwist(toVec6(m_committed.v[element.a]), toVec6(m_committed.v[element.b]),
												rigidLever(m_committed.x, element.a, element.b));
		}
		writeSlopes(m_committed.slopes);
		m_currentIsNew = false;
		m_solveOpen = true;
	}

	void LinearStrainElementForceField::handleEvent(sofa::core::objectmodel::Event *event) {
		if (sofa::simulation::AnimateBeginEvent::checkEventType(event)) {
			m_dt = static_cast<sofa::simulation::AnimateBeginEvent *>(event)->getDt();
			return;
		}
		if (!sofa::simulation::AnimateEndEvent::checkEventType(event) || !m_solveOpen || !isReady())
			return;

		const VecCoord &x = this->mstate->read(vec_id::read_access::position)->getValue();
		const VecDeriv &v = this->mstate->read(vec_id::read_access::velocity)->getValue();
		const std::size_t n = getNbElements();
		const double dt = m_integration.dt;
		std::vector<Slope> updated(n);
		for (std::size_t e = 0; e < n; ++e) {
			updated[e].beta = recoverSlope(e, x, v);
			if (dt > 0.0)
				m_slopeRate[e] = (updated[e].beta - m_committed.slopes[e].beta) / dt;
		}
		writeSlopes(updated);
		m_solveOpen = false;
		m_currentIsNew = false;
		invalidateLinearisation();
	}

	// ──────────────────────────────────────────────────────────────────────────
	// Energy
	// ──────────────────────────────────────────────────────────────────────────
	void LinearStrainElementForceField::beginEnergy(const VecCoord &x) const {
		const std::size_t n = getNbElements();
		const bool moved = m_solveOpen && !samePositions(x, m_committed.x);
		const VecDeriv &v = this->mstate->read(vec_id::read_access::velocity)->getValue();
		const auto &slopes = d_slopes.getValue();
		for (std::size_t e = 0; e < n; ++e) {
			if (moved)
				m_energyBeta[e] = recoverSlope(e, x, v);
			else if (m_solveOpen)
				m_energyBeta[e] = m_committed.slopes[e].beta;
			else
				m_energyBeta[e] = slopes.size() == n ? toVec6(slopes[e]) : Vector6::Zero().eval();
		}
	}

	double LinearStrainElementForceField::computeElementEnergy(std::size_t e, const SE3Type &ga,
															   const SE3Type &gb) const {
		const Element &element = elements()[e];
		const Vector6 &beta = m_energyBeta[e];
		const Vector6 xiBar = LSE::meanStrain(ga, gb, beta, element.length);
		return LSE::energy(xiBar, element.restStrain, beta - m_restBeta[e], element.stiffness, element.length);
	}

} // namespace sofa::component::forcefield

namespace Cosserat {

	void registerLinearStrainElementForceField(sofa::core::ObjectFactory *factory) {
		factory->registerObjects(
				sofa::core::ObjectRegistrationData(
						"Linear strain Cosserat rod elements acting directly on Rigid3 frames, the strain slopes being "
						"condensed element by element (same model as LinearStrainElementMapping).")
						.add<sofa::component::forcefield::LinearStrainElementForceField>());
	}

} // namespace Cosserat
