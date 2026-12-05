/******************************************************************************
 * Cosserat Plugin — kinematics of the Frames -> Strain mapping               *
 *                                                                            *
 * Frames2StrainCosseratMapping, Vec3 and Vec6 strains, curved rod:           *
 *   - apply returns the strain of each section;                              *
 *   - applyJ is the time derivative of apply (finite differences);           *
 *   - applyJT is the transpose of applyJ and accumulates in the parent;      *
 *   - applyJT of a constraint row matches applyJT of the same forces;        *
 *   - the layouts include output frames lying inside the sections.           *
 ******************************************************************************/

#include <Cosserat/mapping/Frames2StrainCosseratMapping.h>
#include <liegroups/SE3.h>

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

#include <array>
#include <cmath>
#include <random>
#include <vector>

namespace
{

using sofa::component::statecontainer::MechanicalObject;
using sofa::defaulttype::Rigid3Types;
using sofa::defaulttype::Vec3Types;
using sofa::defaulttype::Vec6Types;
using SE3 = sofa::component::cosserat::liegroups::SE3<double>;
using Quat = sofa::type::Quat<SReal>;
using Vec3 = sofa::type::Vec3;

namespace vec_id = sofa::core::vec_id;

/// Abscissae of the section ends and of the input frames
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
        {"frames inside the sections", {0., 0.7, 1.5, 2.1, 3.0}, {0., 0.2, 0.45, 0.7, 1.0, 1.5, 1.8, 2.1, 2.6, 3.0}},
    };
    return list;
}

template<class TOut>
struct Rig
{
    using Mapping = Cosserat::mapping::Frames2StrainCosseratMapping<Rigid3Types, TOut>;
    using StrainState = MechanicalObject<TOut>;
    using RigidState = MechanicalObject<Rigid3Types>;
    static constexpr unsigned int N = TOut::deriv_total_size;

    sofa::simulation::Node::SPtr root;
    typename StrainState::SPtr strain;
    typename RigidState::SPtr frames;
    typename Mapping::SPtr mapping;
    std::size_t nbSections = 0;
    std::size_t nbFrames = 0;
    /// Strain of each section used to place the frames, [angular ; linear], full se(3) strain
    std::vector<SE3::TangentVector> expected;

    std::mt19937 generator{12345};

    double random(const double amplitude)
    {
        return std::uniform_real_distribution<double>(-amplitude, amplitude)(generator);
    }

    explicit Rig(const Layout &layout)
    {
        nbSections = layout.sections.size() - 1;
        nbFrames = layout.frames.size();

        for (std::size_t k = 0; k < nbSections; ++k)
        {
            SE3::TangentVector xi;
            xi << random(0.9), random(0.9), random(0.9), 1.0 + random(0.1), random(0.1), random(0.1);
            expected.push_back(xi);
        }

        root = sofa::simulation::getSimulation()->createNewNode("root");
        auto frameNode = root->createChild("frames");
        auto strainNode = frameNode->createChild("strain");
        frames = sofa::core::objectmodel::New<RigidState>();
        frameNode->addObject(frames);
        strain = sofa::core::objectmodel::New<StrainState>();
        strainNode->addObject(strain);
        mapping = sofa::core::objectmodel::New<Mapping>();
        strainNode->addObject(mapping);
        mapping->setModels(frames.get(), strain.get());

        setAbscissae("curv_abs_input", layout.sections);
        setAbscissae("curv_abs_output", layout.frames);

        frames->resize(nbFrames);
        strain->resize(nbSections);
        {
            Quat orientation(0.2, -0.4, 0.3, 0.8);
            orientation.normalize();
            const SE3 base(SE3::SO3Type(Eigen::Quaterniond(orientation[3], orientation[0], orientation[1],
                                                           orientation[2])
                                                .toRotationMatrix()),
                           SE3::Vector3(0.3, -0.2, 0.5));
            auto x = sofa::helper::getWriteAccessor(*frames->write(vec_id::write_access::position));
            for (std::size_t i = 0; i < nbFrames; ++i)
            {
                const double s = layout.frames[i];
                SE3 g = base;
                for (std::size_t k = 0; k < nbSections && s > layout.sections[k]; ++k)
                {
                    const double length = std::min(s, layout.sections[k + 1]) - layout.sections[k];
                    g = g * SE3::exp(SE3::TangentVector(expected[k] * length));
                }
                const Eigen::Quaterniond q(g.rotation().matrix());
                x[i] = Rigid3Types::Coord(Vec3(g.translation()[0], g.translation()[1], g.translation()[2]),
                                          Quat(q.x(), q.y(), q.z(), q.w()));
            }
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
        mapping->apply(sofa::core::mechanicalparams::defaultInstance(), *strain->write(vec_id::write_access::position),
                       *frames->read(vec_id::read_access::position));
    }

    void setRandomVelocities()
    {
        auto v = sofa::helper::getWriteAccessor(*frames->write(vec_id::write_access::velocity));
        for (std::size_t i = 0; i < nbFrames; ++i)
            for (unsigned int j = 0; j < 6; ++j)
                v[i][j] = random(0.6);
    }

    typename TOut::VecDeriv applyJ()
    {
        mapping->applyJ(sofa::core::mechanicalparams::defaultInstance(), *strain->write(vec_id::write_access::velocity),
                        *frames->read(vec_id::read_access::velocity));
        return strain->read(vec_id::read_access::velocity)->getValue();
    }

    /// Moves the frames by t along their current velocities (world linear and angular velocity), then apply().
    typename TOut::VecCoord strainsAfter(const Rigid3Types::VecCoord &x0, const double t)
    {
        {
            auto x = sofa::helper::getWriteAccessor(*frames->write(vec_id::write_access::position));
            const auto &v = frames->read(vec_id::read_access::velocity)->getValue();
            for (std::size_t i = 0; i < nbFrames; ++i)
            {
                const Vec3 linear(v[i][0], v[i][1], v[i][2]);
                const Vec3 rotation = Vec3(v[i][3], v[i][4], v[i][5]) * t;
                Quat orientation(0, 0, 0, 1);
                if (rotation.norm() > 0.0)
                    orientation = Quat(rotation / rotation.norm(), rotation.norm());
                x[i] = Rigid3Types::Coord(x0[i].getCenter() + linear * t, orientation * x0[i].getOrientation());
            }
        }
        apply();
        return strain->read(vec_id::read_access::position)->getValue();
    }

    typename TOut::VecDeriv randomStrainForces()
    {
        typename TOut::VecDeriv f(nbSections);
        for (std::size_t i = 0; i < nbSections; ++i)
            for (unsigned int j = 0; j < N; ++j)
                f[i][j] = random(1.0);
        return f;
    }

    /// Forces of the frames produced by applyJT from the strain forces, starting from the given frame forces.
    void applyJT(const typename TOut::VecDeriv &strainForces, Rigid3Types::VecDeriv &frameForces)
    {
        strain->write(vec_id::write_access::force)->setValue(strainForces);
        frames->write(vec_id::write_access::force)->setValue(frameForces);
        mapping->applyJT(sofa::core::mechanicalparams::defaultInstance(), *frames->write(vec_id::write_access::force),
                         *strain->read(vec_id::read_access::force));
        frameForces = frames->read(vec_id::read_access::force)->getValue();
    }
};

template<class TOut>
class Frames2StrainCosseratMappingTest : public sofa::testing::BaseTest
{
};

using StrainTypes = ::testing::Types<Vec3Types, Vec6Types>;
TYPED_TEST_SUITE(Frames2StrainCosseratMappingTest, StrainTypes);

TYPED_TEST(Frames2StrainCosseratMappingTest, PositionsAreTheSectionStrains)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        const auto &strains = rig.strain->read(vec_id::read_access::position)->getValue();
        ASSERT_EQ(strains.size(), rig.nbSections);
        for (std::size_t i = 0; i < rig.nbSections; ++i)
            for (unsigned int j = 0; j < Rig<TypeParam>::N; ++j)
                EXPECT_NEAR(strains[i][j], rig.expected[i][j], 1e-9) << "section " << i << " component " << j;
    }
}

TYPED_TEST(Frames2StrainCosseratMappingTest, VelocityIsTheDerivativeOfThePositions)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        rig.setRandomVelocities();
        const auto velocity = rig.applyJ();
        ASSERT_EQ(velocity.size(), rig.nbSections);

        const Rigid3Types::VecCoord x0 = rig.frames->read(vec_id::read_access::position)->getValue();
        const double h = 1e-6;
        const auto after = rig.strainsAfter(x0, h);
        const auto before = rig.strainsAfter(x0, -h);
        for (std::size_t i = 0; i < rig.nbSections; ++i)
            for (unsigned int j = 0; j < Rig<TypeParam>::N; ++j)
                EXPECT_NEAR(velocity[i][j], (after[i][j] - before[i][j]) / (2 * h), 1e-6)
                        << "section " << i << " component " << j;
    }
}

TYPED_TEST(Frames2StrainCosseratMappingTest, VelocityMappingFollowsTheFramesWithoutApply)
{
    const auto &layout = layouts()[1];
    Rig<TypeParam> rig(layout);
    rig.setRandomVelocities();
    const auto initial = rig.applyJ();

    {
        auto x = sofa::helper::getWriteAccessor(*rig.frames->write(vec_id::write_access::position));
        for (std::size_t i = 0; i < rig.nbFrames; ++i)
        {
            Quat turn(Vec3(0., 0., 1.), 0.1 * static_cast<double>(i));
            x[i].getOrientation() = turn * x[i].getOrientation();
        }
    }
    const auto moved = rig.applyJ();
    rig.apply();
    const auto expected = rig.applyJ();

    double change = 0.0;
    for (std::size_t i = 0; i < rig.nbSections; ++i)
        for (unsigned int j = 0; j < Rig<TypeParam>::N; ++j)
        {
            EXPECT_NEAR(moved[i][j], expected[i][j], 1e-12) << "section " << i << " component " << j;
            change = std::max(change, std::abs(moved[i][j] - initial[i][j]));
        }
    EXPECT_GT(change, 1e-3);
}

TYPED_TEST(Frames2StrainCosseratMappingTest, ForceMappingIsTheTransposeOfTheVelocityMapping)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        rig.setRandomVelocities();
        const auto velocity = rig.applyJ();
        const auto strainForces = rig.randomStrainForces();

        Rigid3Types::VecDeriv frameForces(rig.nbFrames);
        rig.applyJT(strainForces, frameForces);

        double childPower = 0.0;
        for (std::size_t i = 0; i < rig.nbSections; ++i)
            childPower += velocity[i] * strainForces[i];
        const auto &frameVelocity = rig.frames->read(vec_id::read_access::velocity)->getValue();
        double parentPower = 0.0;
        for (std::size_t i = 0; i < rig.nbFrames; ++i)
            parentPower += frameVelocity[i] * frameForces[i];

        EXPECT_NEAR(parentPower, childPower, 1e-9 * (1.0 + std::abs(childPower)));
    }
}

TYPED_TEST(Frames2StrainCosseratMappingTest, ForceMappingAccumulatesInTheParent)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        const auto strainForces = rig.randomStrainForces();

        Rigid3Types::VecDeriv once(rig.nbFrames);
        rig.applyJT(strainForces, once);
        auto twice = once;
        rig.applyJT(strainForces, twice);

        double largest = 0.0;
        for (std::size_t i = 0; i < rig.nbFrames; ++i)
            for (unsigned int j = 0; j < 6; ++j)
            {
                EXPECT_NEAR(twice[i][j], 2 * once[i][j], 1e-12);
                largest = std::max(largest, std::abs(once[i][j]));
            }
        EXPECT_GT(largest, 1e-3);
    }
}

TYPED_TEST(Frames2StrainCosseratMappingTest, ConstraintMappingMatchesForceMapping)
{
    for (const auto &layout : layouts())
    {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        const auto strainForces = rig.randomStrainForces();

        Rigid3Types::VecDeriv frameForces(rig.nbFrames);
        rig.applyJT(strainForces, frameForces);

        {
            auto *data = rig.strain->write(vec_id::write_access::constraintJacobian);
            auto &matrix = *data->beginEdit();
            matrix.clear();
            auto row = matrix.writeLine(0);
            for (std::size_t i = 0; i < rig.nbSections; ++i)
                row.addCol(i, strainForces[i]);
            data->endEdit();
        }
        rig.mapping->applyJT(sofa::core::constraintparams::defaultInstance(),
                             *rig.frames->write(vec_id::write_access::constraintJacobian),
                             *rig.strain->read(vec_id::read_access::constraintJacobian));

        Rigid3Types::VecDeriv fromRow(rig.nbFrames);
        const auto &rows = rig.frames->read(vec_id::read_access::constraintJacobian)->getValue();
        for (auto row = rows.begin(); row != rows.end(); ++row)
            for (auto column = row.begin(); column != row.end(); ++column)
                fromRow[column.index()] += column.val();

        for (std::size_t i = 0; i < rig.nbFrames; ++i)
            for (unsigned int j = 0; j < 6; ++j)
                EXPECT_NEAR(fromRow[i][j], frameForces[i][j], 1e-9) << "frame " << i << " component " << j;
    }
}

} // namespace
