#include <Cosserat/forcefield/standard/CosseratFramesForceField.h>

#include <sofa/core/ObjectFactory.h>

namespace sofa::component::forcefield {

	namespace {
		/// Log(g_a⁻¹ g_b)
		Eigen::Matrix<double, 6, 1> relativeLog(const Cosserat::mapping::SE3Lie &ga,
												const Cosserat::mapping::SE3Lie &gb) {
			return ga.inverse().compose(gb).log();
		}
	} // namespace

	CosseratFramesForceField::Vector6
	CosseratFramesForceField::restStrainFromPoses(std::size_t e, const SE3Type &ga, const SE3Type &gb) const {
		return relativeLog(ga, gb) / elements()[e].length;
	}

	void CosseratFramesForceField::computeElement(std::size_t e, const SE3Type &ga, const SE3Type &gb,
												  ElementTangent &out) {
		const Element &element = elements()[e];
		const double h = element.length;
		const Vector6 omega = relativeLog(ga, gb);
		out.strain = omega / h;
		// J₂ = Jr⁻¹(Ω) / h: the linear strain element of liegroups with a zero slope
		const Matrix6 J2 = SE3Type::rightJacobianInverse(omega) / h;
		const Matrix6 Jb = worldJacobian(J2, gb.rotation().matrix());
		const Matrix6 hK = h * element.stiffness;
		out.wrench.noalias() = Jb.transpose() * (hK * (out.strain - element.restStrain));
		const Matrix6 CJ = hK * Jb;
		out.stiffness.noalias() = Jb.transpose() * CJ;
	}

	double CosseratFramesForceField::computeElementEnergy(std::size_t e, const SE3Type &ga, const SE3Type &gb) const {
		const Element &element = elements()[e];
		const Vector6 d = relativeLog(ga, gb) / element.length - element.restStrain;
		return 0.5 * element.length * d.dot(element.stiffness * d);
	}

} // namespace sofa::component::forcefield

namespace Cosserat {
	void registerCosseratFramesForceField(sofa::core::ObjectFactory *factory) {
		factory->registerObjects(
				sofa::core::ObjectRegistrationData(
						"Constant-strain Cosserat rod acting directly on Rigid3 frames, without mapping: same "
						"energy and tangent as Frames2StrainCosseratMapping with BeamHookeLawForceField, assembled "
						"element by element (block tridiagonal for a chain).")
						.add<sofa::component::forcefield::CosseratFramesForceField>());
	}
} // namespace Cosserat
