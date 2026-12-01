/******************************************************************************
 * Cosserat Plugin — Frames2StrainCosseratMapping, Vec3 and Vec6 strains      *
 *                                                                            *
 * One frame on each section end, placed by composing the exponentials of the  *
 * section twists [kappa ; e_x + gamma]. The mapping must give back these     *
 * twists (Vec6), or their curvature part (Vec3). Velocities are checked      *
 * against finite differences, forces and constraints against velocities.    *
 *                                                                            *
 * With a Vec3 strain the mapping must not access more than three components:  *
 * run the test with AddressSanitizer to check it.                            *
 ******************************************************************************/

#include <Cosserat/mapping/Frames2StrainCosseratMapping.h>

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

#include <Eigen/Geometry>

#include <cmath>
#include <vector>

namespace
{

using sofa::component::statecontainer::MechanicalObject;
using sofa::defaulttype::Rigid3Types;
using sofa::defaulttype::Vec3Types;
using sofa::defaulttype::Vec6Types;

namespace vec_id = sofa::core::vec_id;

using Twist = Eigen::Matrix<double, 6, 1>;

/// Abscissae of the section ends, which are also those of the frames
const std::vector<double> abscissae{0., 1., 1.8, 3.};

/// Twist of section i: [kappa ; e_x + gamma]. gamma is zero for an unshearable and inextensible rod.
Twist sectionTwist(const std::size_t i, const bool shearAndStretch)
{
    const double k = static_cast<double>(i);
    Twist xi;
    xi.head<3>() = Eigen::Vector3d(std::sin(1.0 + k), std::cos(2.0 * k), std::sin(3.0 + 2.0 * k)) * 0.6;
    xi.tail<3>() = Eigen::Vector3d::UnitX();
    if (shearAndStretch)
        xi.tail<3>() += Eigen::Vector3d(std::cos(1.0 + k), std::sin(2.0 + k), std::cos(3.0 * k)) * 0.2;
    return xi;
}

/// exp(length * twist)
Eigen::Isometry3d sectionExponential(const Twist &xi, const double length)
{
    const Eigen::Vector3d w = xi.head<3>() * length;
    const Eigen::Vector3d v = xi.tail<3>() * length;
    const double angle = w.norm();
    Eigen::Matrix3d K;
    K << 0, -w.z(), w.y(), w.z(), 0, -w.x(), -w.y(), w.x(), 0;
    Eigen::Isometry3d g = Eigen::Isometry3d::Identity();
    g.linear() = Eigen::AngleAxisd(angle, w / angle).toRotationMatrix();
    g.translation() = v + (1 - std::cos(angle)) / (angle * angle) * K * v +
                      (angle - std::sin(angle)) / (angle * angle * angle) * K * K * v;
    return g;
}

template<class TOut>
class Frames2StrainStrainTypeTest : public sofa::testing::BaseTest
{
public:
    using Mapping = Cosserat::mapping::Frames2StrainCosseratMapping<Rigid3Types, TOut>;
    using FrameState = MechanicalObject<Rigid3Types>;
    using StrainState = MechanicalObject<TOut>;
    static constexpr unsigned int N = TOut::deriv_total_size;

    sofa::simulation::Node::SPtr root;
    typename FrameState::SPtr frames;
    typename StrainState::SPtr strain;
    typename Mapping::SPtr mapping;
    Rigid3Types::VecCoord poses;

    void doSetUp() override
    {
        root = sofa::simulation::getSimulation()->createNewNode("root");
        frames = sofa::core::objectmodel::New<FrameState>();
        strain = sofa::core::objectmodel::New<StrainState>();
        mapping = sofa::core::objectmodel::New<Mapping>();
        root->addObject(frames);
        auto strainNode = root->createChild("strain");
        strainNode->addObject(strain);
        strainNode->addObject(mapping);
        mapping->setModels(frames.get(), strain.get());

        for (const char *name : {"curv_abs_input", "curv_abs_output"})
        {
            auto *data = dynamic_cast<sofa::Data<sofa::type::vector<double>> *>(mapping->findData(name));
            ASSERT_NE(data, nullptr) << name;
            data->setValue(sofa::type::vector<double>(abscissae.begin(), abscissae.end()));
        }
    }

    void doTearDown() override
    {
        if (root)
            sofa::simulation::node::unload(root);
    }

    static std::size_t nbSections() { return abscissae.size() - 1; }

    /// Places the frames, then initialises the mapping and applies it
    void build(const bool shearAndStretch)
    {
        poses.resize(abscissae.size());
        Eigen::Isometry3d g = Eigen::Isometry3d::Identity();
        g.linear() = Eigen::Quaterniond(0.8, 0.2, -0.4, 0.3).normalized().toRotationMatrix();
        g.translation() = Eigen::Vector3d(0.3, -0.2, 0.5);
        for (std::size_t i = 0; i < abscissae.size(); ++i)
        {
            const Eigen::Quaterniond q(g.linear());
            poses[i] = Rigid3Types::Coord({g.translation().x(), g.translation().y(), g.translation().z()},
                                          {q.x(), q.y(), q.z(), q.w()});
            if (i < nbSections())
                g = g * sectionExponential(sectionTwist(i, shearAndStretch), abscissae[i + 1] - abscissae[i]);
        }
        frames->resize(poses.size());
        strain->resize(nbSections());
        frames->write(vec_id::write_access::position)->setValue(poses);
        mapping->init();
        strain->write(vec_id::write_access::position)->setValue(strainsAt(poses));
    }

    typename TOut::VecCoord strainsAt(const Rigid3Types::VecCoord &x)
    {
        sofa::Data<Rigid3Types::VecCoord> in;
        sofa::Data<typename TOut::VecCoord> out;
        in.setValue(x);
        mapping->apply(sofa::core::mechanicalparams::defaultInstance(), out, in);
        return out.getValue();
    }

    /// Linear velocity of the center of each frame and angular velocity, both in the world frame
    Rigid3Types::VecDeriv frameVelocities() const
    {
        Rigid3Types::VecDeriv velocity(poses.size());
        for (std::size_t f = 0; f < poses.size(); ++f)
        {
            const double k = static_cast<double>(f);
            for (unsigned int j = 0; j < 3; ++j)
            {
                velocity[f][j] = std::sin(1.0 + 3.0 * k + j);
                velocity[f][j + 3] = std::cos(2.0 + k + 2.0 * j);
            }
        }
        return velocity;
    }

    Rigid3Types::VecCoord moved(const Rigid3Types::VecDeriv &velocity, const double step) const
    {
        Rigid3Types::VecCoord x = poses;
        for (std::size_t f = 0; f < x.size(); ++f)
        {
            const Eigen::Vector3d w(velocity[f][3], velocity[f][4], velocity[f][5]);
            const auto &q = poses[f].getOrientation();
            const Eigen::Quaterniond rotated = Eigen::Quaterniond(Eigen::AngleAxisd(step * w.norm(), w.normalized())) *
                                               Eigen::Quaterniond(q[3], q[0], q[1], q[2]);
            for (unsigned int j = 0; j < 3; ++j)
                x[f].getCenter()[j] += step * velocity[f][j];
            x[f].getOrientation() = {rotated.x(), rotated.y(), rotated.z(), rotated.w()};
        }
        return x;
    }

    static typename TOut::VecDeriv strainForces()
    {
        typename TOut::VecDeriv forces(nbSections());
        for (std::size_t i = 0; i < nbSections(); ++i)
            for (unsigned int j = 0; j < N; ++j)
                forces[i][j] = std::cos(1.0 + 2.0 * static_cast<double>(i) + 3.0 * j);
        return forces;
    }

    typename TOut::VecDeriv velocitiesOf(const Rigid3Types::VecDeriv &velocity)
    {
        sofa::Data<Rigid3Types::VecDeriv> in;
        sofa::Data<typename TOut::VecDeriv> out;
        in.setValue(velocity);
        mapping->applyJ(sofa::core::mechanicalparams::defaultInstance(), out, in);
        return out.getValue();
    }

    Rigid3Types::VecDeriv forcesOf(const typename TOut::VecDeriv &lambda)
    {
        sofa::Data<typename TOut::VecDeriv> in;
        sofa::Data<Rigid3Types::VecDeriv> out;
        in.setValue(lambda);
        mapping->applyJT(sofa::core::mechanicalparams::defaultInstance(), out, in);
        return out.getValue();
    }
};

using OutTypes = ::testing::Types<Vec3Types, Vec6Types>;
TYPED_TEST_SUITE(Frames2StrainStrainTypeTest, OutTypes);

TYPED_TEST(Frames2StrainStrainTypeTest, StrainsAreTheFirstComponentsOfTheTwist)
{
    this->build(true);
    const auto strains = this->strainsAt(this->poses);
    ASSERT_EQ(strains.size(), this->nbSections());
    for (std::size_t i = 0; i < strains.size(); ++i)
    {
        const Twist xi = sectionTwist(i, true);
        for (unsigned int j = 0; j < this->N; ++j)
            EXPECT_NEAR(strains[i][j], xi[j], 1e-9) << "section " << i << ", component " << j;
    }
}

TYPED_TEST(Frames2StrainStrainTypeTest, VelocitiesMatchFiniteDifferences)
{
    for (const bool shearAndStretch : {false, true})
    {
        SCOPED_TRACE(shearAndStretch ? "sheared and stretched rod" : "unshearable and inextensible rod");
        this->doTearDown();
        this->doSetUp();
        this->build(shearAndStretch);

        const auto velocity = this->frameVelocities();
        const auto rate = this->velocitiesOf(velocity);
        const double step = 1e-6;
        const auto plus = this->strainsAt(this->moved(velocity, step));
        const auto minus = this->strainsAt(this->moved(velocity, -step));
        ASSERT_EQ(rate.size(), this->nbSections());
        for (std::size_t i = 0; i < rate.size(); ++i)
            for (unsigned int j = 0; j < this->N; ++j)
                EXPECT_NEAR(rate[i][j], (plus[i][j] - minus[i][j]) / (2 * step), 1e-6)
                        << "section " << i << ", component " << j;
    }
}

TYPED_TEST(Frames2StrainStrainTypeTest, ForcesAreTheTransposeOfVelocities)
{
    this->build(true);
    const auto velocity = this->frameVelocities();
    const auto lambda = this->strainForces();
    const auto rate = this->velocitiesOf(velocity);
    const auto forces = this->forcesOf(lambda);
    ASSERT_EQ(forces.size(), this->poses.size());

    double strainPower = 0., framePower = 0.;
    for (std::size_t i = 0; i < rate.size(); ++i)
        for (unsigned int j = 0; j < this->N; ++j)
            strainPower += lambda[i][j] * rate[i][j];
    for (std::size_t f = 0; f < forces.size(); ++f)
        for (unsigned int j = 0; j < 6; ++j)
            framePower += forces[f][j] * velocity[f][j];
    EXPECT_NEAR(strainPower, framePower, 1e-10);
}

TYPED_TEST(Frames2StrainStrainTypeTest, ConstraintsMatchForces)
{
    this->build(true);
    const auto lambda = this->strainForces();
    const auto forces = this->forcesOf(lambda);

    sofa::Data<typename TypeParam::MatrixDeriv> in;
    {
        auto matrix = sofa::helper::getWriteAccessor(in);
        auto row = matrix->writeLine(0);
        for (std::size_t i = 0; i < lambda.size(); ++i)
            row.addCol(i, lambda[i]);
    }
    sofa::Data<Rigid3Types::MatrixDeriv> out;
    this->mapping->applyJT(sofa::core::constraintparams::defaultInstance(), out, in);

    const auto &matrix = out.getValue();
    const auto row = matrix.begin();
    ASSERT_NE(row, matrix.end());
    std::size_t nbColumns = 0;
    for (auto column = row.begin(); column != row.end(); ++column, ++nbColumns)
        for (unsigned int j = 0; j < 6; ++j)
            EXPECT_NEAR(column.val()[j], forces[column.index()][j], 1e-10)
                    << "frame " << column.index() << ", component " << j;
    EXPECT_EQ(nbColumns, this->poses.size());
}

} // namespace
