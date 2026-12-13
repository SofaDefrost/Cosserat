/******************************************************************************
 * Cosserat Plugin — inertia parameters of BeamHookeLawForceField            *
 *                                                                            *
 * With useInertiaParams, the stiffness of a section is given by the scene:   *
 * diag(GI, EIy, EIz, EA, GA, GA) for Vec6, diag(GI, EIy, EIz) for Vec3, and  *
 * the force is -length * K * (strain - rest strain). Vec3 also accepts EI,   *
 * for both bending directions.                                               *
 * (EIy and EIz were not registered: the values of the scene were ignored.)    *
 ******************************************************************************/

#include <Cosserat/forcefield/standard/BeamHookeLawForceField.h>
#include <gtest/gtest.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/simpleapi/SimpleApi.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/testing/BaseTest.h>

#include <array>
#include <map>
#include <string>

namespace {

using sofa::defaulttype::Vec3Types;
using sofa::defaulttype::Vec6Types;
using ForceField = sofa::component::forcefield::BeamHookeLawForceField<Vec6Types>;

class BeamHookeLawForceFieldInertiaTest : public sofa::testing::BaseTest {
   public:
    sofa::simulation::Node::SPtr root;

    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
    }
};

TEST_F(BeamHookeLawForceFieldInertiaTest, ForceUsesTheStiffnessGivenByTheScene) {
    using namespace sofa::simpleapi;
    root = createRootNode(sofa::simulation::MainSimulation::getSimulation(), "root");
    for (const auto* plugin : {"Sofa.Component.StateContainer", "Cosserat"}) importPlugin(plugin);

    // Two sections of different lengths, every strain component off its rest value
    auto beam = createChild(root, "beam");
    createObject(beam, "MechanicalObject",
                 {{"template", "Vec6d"},
                  {"position", "0.1 0.2 0.3 0.4 0.5 0.6  -0.6 0.5 -0.4 0.3 -0.2 0.1"},
                  {"rest_position", "0 0 0 0 0 0  0 0 0 0 0 0"}});
    // Distinct values, so that a missing or swapped one is seen
    createObject(beam, "BeamHookeLawForceField",
                 {{"template", "Vec6d"},
                  {"length", "0.1 0.25"},
                  {"useInertiaParams", "true"},
                  {"GI", "2"},
                  {"EIy", "3"},
                  {"EIz", "5"},
                  {"EA", "7"},
                  {"GA", "11"}});
    sofa::simulation::node::initRoot(root.get());

    auto* forceField = beam->get<ForceField>();
    auto* state = beam->get<sofa::core::behavior::MechanicalState<Vec6Types>>();
    ASSERT_NE(forceField, nullptr);
    ASSERT_NE(state, nullptr);

    const auto& x = *state->read(sofa::core::vec_id::read_access::position);
    const auto& v = *state->read(sofa::core::vec_id::read_access::velocity);
    sofa::Data<Vec6Types::VecDeriv> dataF;
    forceField->addForce(sofa::core::mechanicalparams::defaultInstance(), dataF, x, v);

    const std::array<double, 6> stiffness{2., 3., 5., 7., 11., 11.};
    const std::array<double, 2> lengths{0.1, 0.25};
    const auto& strain = x.getValue();
    const auto& force = dataF.getValue();
    ASSERT_EQ(force.size(), 2u);
    for (std::size_t section = 0; section < 2; ++section)
        for (std::size_t i = 0; i < 6; ++i)
            EXPECT_NEAR(force[section][i], -lengths[section] * stiffness[i] * strain[section][i],
                        1e-12)
                << "section " << section << ", component " << i;
}

/// Force of one Vec3 section of length 0.5, with the given bending parameters
Vec3Types::Deriv vec3Force(const sofa::simulation::Node::SPtr& root,
                           const std::map<std::string, std::string>& bending) {
    using namespace sofa::simpleapi;
    for (const auto* plugin : {"Sofa.Component.StateContainer", "Cosserat"}) importPlugin(plugin);

    auto beam = createChild(root, "beam");
    createObject(beam, "MechanicalObject",
                 {{"template", "Vec3d"}, {"position", "0.1 0.2 0.3"}, {"rest_position", "0 0 0"}});
    std::map<std::string, std::string> parameters{
        {"template", "Vec3d"}, {"length", "0.5"}, {"useInertiaParams", "true"}, {"GI", "2"}};
    parameters.insert(bending.begin(), bending.end());
    createObject(beam, "BeamHookeLawForceField", parameters);
    sofa::simulation::node::initRoot(root.get());

    auto* forceField = beam->get<sofa::component::forcefield::BeamHookeLawForceField<Vec3Types>>();
    auto* state = beam->get<sofa::core::behavior::MechanicalState<Vec3Types>>();
    sofa::Data<Vec3Types::VecDeriv> dataF;
    forceField->addForce(sofa::core::mechanicalparams::defaultInstance(), dataF,
                         *state->read(sofa::core::vec_id::read_access::position),
                         *state->read(sofa::core::vec_id::read_access::velocity));
    return dataF.getValue()[0];
}

TEST_F(BeamHookeLawForceFieldInertiaTest, Vec3UsesEIyAndEIz) {
    root =
        sofa::simpleapi::createRootNode(sofa::simulation::MainSimulation::getSimulation(), "root");
    const auto force = vec3Force(root, {{"EIy", "3"}, {"EIz", "5"}});

    EXPECT_NEAR(force[0], -0.5 * 2. * 0.1, 1e-12);
    EXPECT_NEAR(force[1], -0.5 * 3. * 0.2, 1e-12);
    EXPECT_NEAR(force[2], -0.5 * 5. * 0.3, 1e-12);
}

// The Python prefabs give EI only
TEST_F(BeamHookeLawForceFieldInertiaTest, Vec3FallsBackOnEI) {
    root =
        sofa::simpleapi::createRootNode(sofa::simulation::MainSimulation::getSimulation(), "root");
    const auto force = vec3Force(root, {{"EI", "7"}});

    EXPECT_NEAR(force[1], -0.5 * 7. * 0.2, 1e-12);
    EXPECT_NEAR(force[2], -0.5 * 7. * 0.3, 1e-12);
}

}  // namespace
