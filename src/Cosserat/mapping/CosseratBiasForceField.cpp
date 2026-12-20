#include <Cosserat/config.h>
#include <Cosserat/mapping/CosseratBiasForceField.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/objectmodel/BaseContext.h>

namespace Cosserat::mapping {

CosseratBiasForceField::CosseratBiasForceField()
    : l_mapping(initLink("mapping",
                         "The mapping whose Jdot qdot is used (default: the one of this node)")),
      l_masses(initLink(
          "masses",
          "The masses of the frames (default: all those acting on them, in this node and below)")),
      d_scale(initData(&d_scale, 1.0, "scale", "Factor on the bias force (1 = exact, 0 = off)")) {}

void CosseratBiasForceField::bwdInit() {
    Inherit::bwdInit();
    this->d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
    auto* context = this->getContext();

    if (!l_mapping) {
        sofa::type::vector<sofa::core::BaseMapping*> mappings;
        context->get<sofa::core::BaseMapping>(&mappings,
                                              sofa::core::objectmodel::BaseContext::Local);
        for (auto* mapping : mappings)
            if (dynamic_cast<FrameBiasAcceleration*>(mapping)) {
                l_mapping.set(mapping);
                break;
            }
    }
    m_bias = dynamic_cast<FrameBiasAcceleration*>(l_mapping.get());

    if (l_masses.size() == 0) {
        sofa::type::vector<Mass*> masses;
        context->get<Mass>(&masses, sofa::core::objectmodel::BaseContext::SearchDown);
        for (auto* mass : masses)
            if (mass->getMState() == this->getMState()) l_masses.add(mass);
    }

    if (!m_bias || l_masses.size() == 0) {
        msg_error() << "needs a Strain -> Frames Cosserat mapping (link 'mapping') and a mass on "
                       "the frames "
                       "(link 'masses').";
        return;
    }
    this->d_componentState.setValue(sofa::core::objectmodel::ComponentState::Valid);
}

void CosseratBiasForceField::addForce(const sofa::core::MechanicalParams* mparams, DataVecDeriv& f,
                                      const DataVecCoord&, const DataVecDeriv&) {
    if (!this->isComponentStateValid() || d_scale.getValue() == 0.0) return;
    DataVecDeriv bias;
    m_bias->computeBiasAcceleration(*bias.beginEdit());
    bias.endEdit();
    if (bias.getValue().size() != f.getValue().size()) return;
    for (std::size_t i = 0; i < l_masses.size(); ++i)
        l_masses.get(i)->addMDx(mparams, f, bias,
                                -d_scale.getValue());  // f -= scale * M (Jdot qdot)
}

}  // namespace Cosserat::mapping

namespace Cosserat {
void registerCosseratBiasForceField(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(sofa::core::ObjectRegistrationData(
                                 "Inertial force -M (Jdot qdot) on the frames of "
                                 "Strain2FramesCosseratMapping or DiscreteCosseratMapping: "
                                 "with the mapped mass it completes the exact dynamics (J^T M J) "
                                 "qddot = J^T (f - M Jdot qdot).")
                                 .add<mapping::CosseratBiasForceField>());
}
}  // namespace Cosserat
