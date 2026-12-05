#include <Cosserat/forcefield/standard/BaseBeamForceField.inl>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
namespace sofa::component::forcefield {

	template class SOFA_COSSERAT_API BaseBeamForceField<defaulttype::Vec3Types>;
	template class SOFA_COSSERAT_API BaseBeamForceField<defaulttype::Vec6Types>;
	template class SOFA_COSSERAT_API BaseBeamForceField<defaulttype::Rigid3Types>;

} // namespace sofa::component::forcefield
