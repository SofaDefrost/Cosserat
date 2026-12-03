/******************************************************************************
 * Cosserat Plugin — kinematics of the Strain -> Frames mappings              *
 *                                                                            *
 * Strain2FramesCosseratMapping and DiscreteCosseratMapping, Vec3 and Vec6    *
 * strains, curved rod, moving base:                                          *
 *   - applyJ is the time derivative of apply (finite differences);           *
 *   - applyJT is the transpose of applyJ and accumulates in the parents;     *
 *   - applyJT of a constraint row matches applyJT of the same forces;        *
 *   - the layouts include several frames per section and frames separated by *
 *     several sections.                                                      *
 ******************************************************************************/

#include <Cosserat/mapping/CosseratBiasForceField.h>
#include <Cosserat/mapping/DiscreteCosseratMapping.h>
#include <Cosserat/mapping/Strain2FramesCosseratMapping.h>

#include <gtest/gtest.h>

#include <sofa/component/statecontainer/MechanicalObject.h>
#include <sofa/core/ConstraintParams.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/VecId.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/testing/BaseTest.h>

#include <Cosserat/mapping/RigidBodyMass.h> // needs MechanicalParams.h before it

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

namespace
{

using sofa::component::statecontainer::MechanicalObject;
using sofa::defaulttype::Rigid3Types;
using sofa::defaulttype::Vec3Types;
using sofa::defaulttype::Vec6Types;
using Quat = sofa::type::Quat<SReal>;
using Vec3 = sofa::type::Vec3;

namespace vec_id = sofa::core::vec_id;

/// Abscissae of the section ends and of the output frames
struct Layout
{
    const char *name;
    std::vector<double> sections;
    std::vector<double> frames;
};

const std::vector<Layout> &layouts()
{
    static const std::vector<Layout> list{
        {"one frame per section end", {0., 0.7, 1.5, 2.1, 3.0}, {0., 0.7, 1.5, 2.1, 3.0}},
        {"several frames per section", {0., 0.7, 1.5, 2.1, 3.0}, {0., 0.2, 0.45, 0.7, 1.0, 1.5, 1.8, 2.1, 2.6, 3.0}},
        {"sections without frame", {0., 0.5, 1.0, 1.5, 2.0, 2.5, 3.0}, {0., 0.3, 2.8}},
    };
    return list;
}

template<class TMapping>
struct Rig
{
    using In1 = typename TMapping::In1;
    using StrainState = MechanicalObject<In1>;
    using RigidState = MechanicalObject<Rigid3Types>;
    static constexpr unsigned int N = In1::deriv_total_size;

    sofa::simulation::Node::SPtr root;
    typename StrainState::SPtr strain;
    typename RigidState::SPtr base;
    typename RigidState::SPtr frames;
    typename TMapping::SPtr mapping;
    std::size_t nbSections = 0;
    std::size_t nbFrames = 0;

    std::mt19937 generator{12345};

    double random(const double amplitude)
    {
        return std::uniform_real_distribution<double>(-amplitude, amplitude)(generator);
    }

    explicit Rig(const Layout &layout)
    {
        nbSections = layout.sections.size() - 1;
        nbFrames = layout.frames.size();

        root = sofa::simulation::getSimulation()->createNewNode("root");
        auto strainNode = root->createChild("strain");
        auto baseNode = root->createChild("base");
        auto frameNode = root->createChild("frames");
        strain = sofa::core::objectmodel::New<StrainState>();
        strainNode->addObject(strain);
        base = sofa::core::objectmodel::New<RigidState>();
        baseNode->addObject(base);
        frames = sofa::core::objectmodel::New<RigidState>();
        frameNode->addObject(frames);
        mapping = sofa::core::objectmodel::New<TMapping>();
        frameNode->addObject(mapping);
        mapping->addInputModel1(strain.get());
        mapping->addInputModel2(base.get());
        mapping->addOutputModel(frames.get());

        setAbscissae("curv_abs_input", layout.sections);
        setAbscissae("curv_abs_output", layout.frames);

        strain->resize(nbSections);
        base->resize(1);
        frames->resize(nbFrames);
        {
            auto q = sofa::helper::getWriteAccessor(*strain->write(vec_id::write_access::position));
            for (std::size_t i = 0; i < nbSections; ++i)
                for (unsigned int j = 0; j < N; ++j)
                    q[i][j] = random(j < 3 ? 0.9 : 0.15);
            auto x = sofa::helper::getWriteAccessor(*base->write(vec_id::write_access::position));
            Quat orientation(0.2, -0.4, 0.3, 0.8);
            orientation.normalize();
            x[0] = Rigid3Types::Coord(Vec3(0.3, -0.2, 0.5), orientation);
        }
        mapping->init();
        apply();
    }

    ~Rig() { sofa::simulation::node::unload(root); }

    void setAbscissae(const char *name, const std::vector<double> &values)
    {
        auto *data = dynamic_cast<sofa::Data<sofa::type::vector<double>> *>(mapping->findData(name));
        ASSERT_NE(data, nullptr) << name;
        data->setValue(sofa::type::vector<double>(values.begin(), values.end()));
    }

    void apply()
    {
        mapping->apply(sofa::core::mechanicalparams::defaultInstance(),
                       {frames->write(vec_id::write_access::position)},
                       {strain->read(vec_id::read_access::position)},
                       {base->read(vec_id::read_access::position)});
    }

    void setRandomVelocities()
    {
        auto v = sofa::helper::getWriteAccessor(*strain->write(vec_id::write_access::velocity));
        for (std::size_t i = 0; i < nbSections; ++i)
            for (unsigned int j = 0; j < N; ++j)
                v[i][j] = random(j < 3 ? 0.7 : 0.2);
        auto w = sofa::helper::getWriteAccessor(*base->write(vec_id::write_access::velocity));
        for (unsigned int j = 0; j < 6; ++j)
            w[0][j] = random(0.6);
    }

    typename Rigid3Types::VecDeriv applyJ()
    {
        mapping->applyJ(sofa::core::mechanicalparams::defaultInstance(),
                        {frames->write(vec_id::write_access::velocity)},
                        {strain->read(vec_id::read_access::velocity)},
                        {base->read(vec_id::read_access::velocity)});
        return frames->read(vec_id::read_access::velocity)->getValue();
    }

    /// Moves the parents by t along their current velocities (base: world linear and angular velocity), then apply().
    void move(const typename In1::VecCoord &q0, const Rigid3Types::Coord &x0, const double t)
    {
        {
            auto q = sofa::helper::getWriteAccessor(*strain->write(vec_id::write_access::position));
            const auto &v = strain->read(vec_id::read_access::velocity)->getValue();
            for (std::size_t i = 0; i < nbSections; ++i)
                for (unsigned int j = 0; j < N; ++j)
                    q[i][j] = q0[i][j] + t * v[i][j];
            auto x = sofa::helper::getWriteAccessor(*base->write(vec_id::write_access::position));
            const auto &w = base->read(vec_id::read_access::velocity)->getValue()[0];
            const Vec3 linear(w[0], w[1], w[2]);
            const Vec3 rotation = Vec3(w[3], w[4], w[5]) * t;
            Quat orientation = Quat::createQuaterFromEuler(Vec3(0, 0, 0));
            if (rotation.norm() > 0.0)
                orientation = Quat(rotation / rotation.norm(), rotation.norm());
            x[0] = Rigid3Types::Coord(x0.getCenter() + linear * t, orientation * x0.getOrientation());
        }
        apply();
    }

    /// Forces of the parents produced by applyJT from the frame forces, starting from the given parent forces.
    void applyJT(const Rigid3Types::VecDeriv &frameForces, typename In1::VecDeriv &strainForces,
                 Rigid3Types::VecDeriv &baseForces)
    {
        frames->write(vec_id::write_access::force)->setValue(frameForces);
        strain->write(vec_id::write_access::force)->setValue(strainForces);
        base->write(vec_id::write_access::force)->setValue(baseForces);
        mapping->applyJT(sofa::core::mechanicalparams::defaultInstance(),
                         {strain->write(vec_id::write_access::force)},
                         {base->write(vec_id::write_access::force)},
                         {frames->read(vec_id::read_access::force)});
        strainForces = strain->read(vec_id::read_access::force)->getValue();
        baseForces = base->read(vec_id::read_access::force)->getValue();
    }

    Rigid3Types::VecDeriv randomFrameForces()
    {
        Rigid3Types::VecDeriv f(nbFrames);
        for (std::size_t i = 0; i < nbFrames; ++i)
            for (unsigned int j = 0; j < 6; ++j)
                f[i][j] = random(1.0);
        return f;
    }
};

template<class TMapping>
class CosseratMappingKinematicsTest : public sofa::testing::BaseTest
{
};

using Mappings = ::testing::Types<
    Cosserat::mapping::Strain2FramesCosseratMapping<Vec3Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::Strain2FramesCosseratMapping<Vec6Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::DiscreteCosseratMapping<Vec3Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::DiscreteCosseratMapping<Vec6Types, Rigid3Types, Rigid3Types>>;
TYPED_TEST_SUITE(CosseratMappingKinematicsTest, Mappings);

TYPED_TEST(CosseratMappingKinematicsTest, VelocityIsTheDerivativeOfThePositions)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        rig.setRandomVelocities();
        const auto velocity = rig.applyJ();

        const auto q0 = rig.strain->read(vec_id::read_access::position)->getValue();
        const auto x0 = rig.base->read(vec_id::read_access::position)->getValue()[0];
        constexpr double DT = 1e-6;
        rig.move(q0, x0, DT);
        const auto after = rig.frames->read(vec_id::read_access::position)->getValue();
        rig.move(q0, x0, -DT);
        const auto before = rig.frames->read(vec_id::read_access::position)->getValue();

        for (std::size_t i = 0; i < rig.nbFrames; ++i)
        {
            const Vec3 linear = (after[i].getCenter() - before[i].getCenter()) / (2 * DT);
            Quat turn = after[i].getOrientation() * before[i].getOrientation().inverse();
            if (turn[3] < 0)
                turn *= -1.0;
            const Vec3 angular = Vec3(turn[0], turn[1], turn[2]) / DT; // 2 * vector part / (2 DT)
            for (unsigned int j = 0; j < 3; ++j)
            {
                EXPECT_NEAR(velocity[i][j], linear[j], 1e-6) << "frame " << i << " linear " << j;
                EXPECT_NEAR(velocity[i][j + 3], angular[j], 1e-6) << "frame " << i << " angular " << j;
            }
        }
    }
}

TYPED_TEST(CosseratMappingKinematicsTest, BiasAccelerationIsTheDerivativeOfTheVelocities)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        rig.setRandomVelocities();
        rig.applyJ();
        Rigid3Types::VecDeriv bias;
        rig.mapping->computeBiasAcceleration(bias);
        ASSERT_EQ(bias.size(), rig.nbFrames);

        const auto q0 = rig.strain->read(vec_id::read_access::position)->getValue();
        const auto x0 = rig.base->read(vec_id::read_access::position)->getValue()[0];
        constexpr double DT = 1e-5;
        rig.move(q0, x0, DT);
        const auto after = rig.applyJ();
        rig.move(q0, x0, -DT);
        const auto before = rig.applyJ();

        double largest = 0.0;
        for (std::size_t i = 0; i < rig.nbFrames; ++i)
            for (unsigned int j = 0; j < 6; ++j)
            {
                const double expected = (after[i][j] - before[i][j]) / (2 * DT);
                EXPECT_NEAR(bias[i][j], expected, 1e-6) << "frame " << i << " component " << j;
                largest = std::max(largest, std::abs(expected));
            }
        EXPECT_GT(largest, 0.1);
    }
}

TYPED_TEST(CosseratMappingKinematicsTest, PartialGeometricStiffnessIsOptIn)
{
    Rig<TypeParam> rig(layouts()[1]);
    sofa::core::MechanicalParams parameters;
    parameters.setKFactor(1.0);
    rig.frames->write(vec_id::write_access::force)->setValue(rig.randomFrameForces());
    {
        auto dx = sofa::helper::getWriteAccessor(*rig.strain->write(vec_id::write_access::dx));
        dx.resize(rig.nbSections);
        for (std::size_t i = 0; i < rig.nbSections; ++i)
            for (unsigned int j = 0; j < Rig<TypeParam>::N; ++j)
                dx[i][j] = rig.random(1.0);
    }
    const auto largestProduct = [&]()
    {
        rig.strain->write(vec_id::write_access::force)->setValue(typename TypeParam::In1::VecDeriv(rig.nbSections));
        rig.mapping->applyDJT(&parameters, vec_id::write_access::force, vec_id::read_access::force);
        double largest = 0.0;
        for (const auto &f : rig.strain->read(vec_id::read_access::force)->getValue())
            for (unsigned int j = 0; j < Rig<TypeParam>::N; ++j)
                largest = std::max(largest, std::abs(f[j]));
        return largest;
    };
    rig.setRandomVelocities();
    rig.applyJ();
    EXPECT_EQ(largestProduct(), 0.0);
    rig.mapping->d_geometricStiffness.setValue(true);
    EXPECT_GT(largestProduct(), 1e-6);
}

TYPED_TEST(CosseratMappingKinematicsTest, BiasForceFieldUsesTheMassesOfTheFrames)
{
    using Cosserat::mapping::CosseratBiasForceField;
    using Cosserat::mapping::RigidBodyMass;
    Rig<TypeParam> rig(layouts()[1]);
    rig.setRandomVelocities();
    rig.applyJ();

    // one mass beside the force field and one in a child node, both on the frames
    auto *frameNode = dynamic_cast<sofa::simulation::Node *>(rig.frames->getContext());
    ASSERT_NE(frameNode, nullptr);
    const auto beside = sofa::core::objectmodel::New<RigidBodyMass>();
    frameNode->addObject(beside);
    const auto below = sofa::core::objectmodel::New<RigidBodyMass>();
    frameNode->createChild("mass")->addObject(below);
    sofa::core::objectmodel::BaseObjectDescription description;
    const std::string framesPath = "@" + rig.frames->getPathName();
    description.setAttribute("mstate", framesPath.c_str());
    below->parse(&description);
    below->d_mass.setValue({3.0});
    const auto field = sofa::core::objectmodel::New<CosseratBiasForceField>();
    frameNode->addObject(field);
    beside->init();
    below->init();
    field->init();
    field->bwdInit();
    ASSERT_TRUE(field->isComponentStateValid());
    EXPECT_EQ(field->l_masses.size(), 2u);

    const auto *parameters = sofa::core::mechanicalparams::defaultInstance();
    sofa::Data<Rigid3Types::VecDeriv> force, expected, bias;
    force.setValue(Rigid3Types::VecDeriv(rig.nbFrames));
    expected.setValue(Rigid3Types::VecDeriv(rig.nbFrames));
    rig.mapping->computeBiasAcceleration(*bias.beginEdit());
    bias.endEdit();
    field->addForce(parameters, force, *rig.frames->read(vec_id::read_access::position),
                    *rig.frames->read(vec_id::read_access::velocity));
    beside->addMDx(parameters, expected, bias, -1.0);
    below->addMDx(parameters, expected, bias, -1.0);

    double largest = 0.0;
    for (std::size_t i = 0; i < rig.nbFrames; ++i)
        for (unsigned int j = 0; j < 6; ++j)
        {
            EXPECT_NEAR(force.getValue()[i][j], expected.getValue()[i][j], 1e-12);
            largest = std::max(largest, std::abs(force.getValue()[i][j]));
        }
    EXPECT_GT(largest, 0.1);
}

TYPED_TEST(CosseratMappingKinematicsTest, FramePoseDoesNotDependOnTheOtherFrames)
{
    const std::vector<double> sections{0., 0.5, 1.0, 1.5, 2.0, 2.5, 3.0};
    Rig<TypeParam> all({"all", sections, {0., 0.3, 0.5, 1.0, 1.5, 2.0, 2.5, 2.8, 3.0}});
    Rig<TypeParam> few({"few", sections, {0., 0.3, 2.8}});
    const auto &reference = all.frames->read(vec_id::read_access::position)->getValue();
    const auto &sparse = few.frames->read(vec_id::read_access::position)->getValue();

    const std::vector<std::pair<std::size_t, std::size_t>> common{{0, 0}, {1, 1}, {7, 2}};
    for (const auto &[inAll, inFew] : common)
    {
        EXPECT_LT((reference[inAll].getCenter() - sparse[inFew].getCenter()).norm(), 1e-12) << "frame " << inFew;
        for (unsigned int j = 0; j < 4; ++j)
            EXPECT_NEAR(reference[inAll].getOrientation()[j], sparse[inFew].getOrientation()[j], 1e-12);
    }
}

TYPED_TEST(CosseratMappingKinematicsTest, ForceMappingIsTheTransposeOfTheVelocityMapping)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        rig.setRandomVelocities();
        const auto velocity = rig.applyJ();
        const auto frameForces = rig.randomFrameForces();

        typename TypeParam::In1::VecDeriv strainForces(rig.nbSections);
        Rigid3Types::VecDeriv baseForces(1);
        rig.applyJT(frameForces, strainForces, baseForces);

        double childPower = 0.0;
        for (std::size_t i = 0; i < rig.nbFrames; ++i)
            childPower += velocity[i] * frameForces[i];
        const auto &strainRate = rig.strain->read(vec_id::read_access::velocity)->getValue();
        double parentPower = rig.base->read(vec_id::read_access::velocity)->getValue()[0] * baseForces[0];
        for (std::size_t i = 0; i < rig.nbSections; ++i)
            parentPower += strainRate[i] * strainForces[i];

        EXPECT_NEAR(parentPower, childPower, 1e-9 * (1.0 + std::abs(childPower)));
    }
}

TYPED_TEST(CosseratMappingKinematicsTest, ForceMappingAccumulatesInTheParents)
{
    const auto &layout = layouts()[1];
    Rig<TypeParam> rig(layout);
    const auto frameForces = rig.randomFrameForces();

    typename TypeParam::In1::VecDeriv once(rig.nbSections);
    Rigid3Types::VecDeriv baseOnce(1);
    rig.applyJT(frameForces, once, baseOnce);
    auto twice = once;
    auto baseTwice = baseOnce;
    rig.applyJT(frameForces, twice, baseTwice);

    double largest = 0.0;
    for (std::size_t i = 0; i < rig.nbSections; ++i)
        for (unsigned int j = 0; j < Rig<TypeParam>::N; ++j)
        {
            EXPECT_NEAR(twice[i][j], 2 * once[i][j], 1e-12);
            largest = std::max(largest, std::abs(once[i][j]));
        }
    EXPECT_GT(largest, 1e-3);
    for (unsigned int j = 0; j < 6; ++j)
        EXPECT_NEAR(baseTwice[0][j], 2 * baseOnce[0][j], 1e-12);
}

TYPED_TEST(CosseratMappingKinematicsTest, ConstraintMappingMatchesForceMapping)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        const auto frameForces = rig.randomFrameForces();

        typename TypeParam::In1::VecDeriv strainForces(rig.nbSections);
        Rigid3Types::VecDeriv baseForces(1);
        rig.applyJT(frameForces, strainForces, baseForces);

        {
            auto *data = rig.frames->write(vec_id::write_access::constraintJacobian);
            auto &matrix = *data->beginEdit();
            matrix.clear();
            auto row = matrix.writeLine(0);
            for (std::size_t i = 0; i < rig.nbFrames; ++i)
                row.addCol(i, frameForces[i]);
            data->endEdit();
        }
        rig.mapping->applyJT(sofa::core::constraintparams::defaultInstance(),
                             {rig.strain->write(vec_id::write_access::constraintJacobian)},
                             {rig.base->write(vec_id::write_access::constraintJacobian)},
                             {rig.frames->read(vec_id::read_access::constraintJacobian)});

        typename TypeParam::In1::VecDeriv fromRow(rig.nbSections);
        const auto &strainRows = rig.strain->read(vec_id::read_access::constraintJacobian)->getValue();
        for (auto row = strainRows.begin(); row != strainRows.end(); ++row)
            for (auto column = row.begin(); column != row.end(); ++column)
                fromRow[column.index()] += column.val();
        Rigid3Types::Deriv baseFromRow;
        const auto &baseRows = rig.base->read(vec_id::read_access::constraintJacobian)->getValue();
        for (auto row = baseRows.begin(); row != baseRows.end(); ++row)
            for (auto column = row.begin(); column != row.end(); ++column)
                baseFromRow += column.val();

        for (std::size_t i = 0; i < rig.nbSections; ++i)
            for (unsigned int j = 0; j < Rig<TypeParam>::N; ++j)
                EXPECT_NEAR(fromRow[i][j], strainForces[i][j], 1e-9) << "section " << i << " component " << j;
        for (unsigned int j = 0; j < 6; ++j)
            EXPECT_NEAR(baseFromRow[j], baseForces[0][j], 1e-9) << "base component " << j;
    }
}

} // namespace
