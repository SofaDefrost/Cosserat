/******************************************************************************
 * Cosserat Plugin — layouts of the output frames                             *
 *                                                                            *
 * The output frames of Strain2FramesCosseratMapping and                      *
 * DiscreteCosseratMapping may start anywhere along the rod, and two of them  *
 * may share an abscissa. For such layouts, Vec3 and Vec6 strains:            *
 *   - apply gives the exact composition of the section exponentials;          *
 *   - applyJ is the time derivative of apply, base and strains moving;        *
 *   - applyJT is the transpose of applyJ, for the strains and for the base;   *
 *   - applyJT of a constraint row matches applyJT of the same forces;         *
 *   - a frame without force at the base does not change applyDJT.             *
 *                                                                            *
 * The base is not the first rigid of its state, to check baseIndex too.      *
 ******************************************************************************/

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

#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {

using sofa::component::statecontainer::MechanicalObject;
using sofa::defaulttype::Rigid3Types;
using sofa::defaulttype::Vec3Types;
using sofa::defaulttype::Vec6Types;

namespace vec_id = sofa::core::vec_id;

/// Abscissae of the section ends and of the output frames
struct Layout {
    const char *name;
    std::vector<double> sections;
    std::vector<double> frames;
};

const std::vector<Layout> &layouts() {
    static const std::vector<Layout> list{
        {"first frame at the base", {0., 1., 2., 3.}, {0., 0.5, 1.5, 3.}},
        {"first frame inside the first section", {0., 1., 2., 3.}, {0.4, 1., 2.5, 3.}},
        {"no frame before the third section", {0., 1., 2., 3.}, {2.4, 3.}},
        {"a single frame, at the tip", {0., 1., 2., 3.}, {3.}},
        {"two frames at the base", {0., 1., 2., 3.}, {0., 0., 1.5, 3.}},
        {"frames sharing an abscissa", {0., 1., 2., 3.}, {0., 1.5, 1.5, 2., 2., 3.}},
        {"negative abscissae, frames sharing one", {-2., -1., 0., 1.}, {-2., -2., -0.5, -0.5, 1.}},
    };
    return list;
}

/// Deterministic strain of section i: large rotation on every section, small shear and elongation
Eigen::Matrix<double, 6, 1> sectionStrain(const std::size_t i, const bool withLinearStrain) {
    const double k = static_cast<double>(i);
    Eigen::Matrix<double, 6, 1> xi = Eigen::Matrix<double, 6, 1>::Zero();
    xi.head<3>() =
        Eigen::Vector3d(std::sin(1.0 + k), std::cos(2.0 * k), std::sin(3.0 + 2.0 * k)) * 0.8;
    if (withLinearStrain)
        xi.tail<3>() =
            Eigen::Vector3d(std::cos(1.0 + k), std::sin(2.0 + k), std::cos(3.0 * k)) * 0.1;
    return xi;
}

/// exp(length * [kappa ; e_x + gamma])
Eigen::Isometry3d sectionExponential(const Eigen::Matrix<double, 6, 1> &xi, const double length) {
    const Eigen::Vector3d w = xi.head<3>() * length;
    const Eigen::Vector3d v = (xi.tail<3>() + Eigen::Vector3d::UnitX()) * length;
    const double angle = w.norm();
    Eigen::Isometry3d g = Eigen::Isometry3d::Identity();
    if (angle < 1e-12) {
        g.translation() = v;
        return g;
    }
    Eigen::Matrix3d K;
    K << 0, -w.z(), w.y(), w.z(), 0, -w.x(), -w.y(), w.x(), 0;
    g.linear() = Eigen::AngleAxisd(angle, w / angle).toRotationMatrix();
    g.translation() = v + (1 - std::cos(angle)) / (angle * angle) * K * v +
                      (angle - std::sin(angle)) / (angle * angle * angle) * K * K * v;
    return g;
}

/// A mapping with its three states, for one layout
template<class TMapping>
struct Rig {
    using In1 = typename TMapping::In1;
    static constexpr unsigned int N = In1::deriv_total_size;
    static constexpr unsigned int baseIndex = 1;

    /// Velocities or forces of the two parents: the strains and the base
    struct Parents {
        std::vector<double> strain;
        std::vector<double> base;
    };

    Layout layout;
    std::size_t nbSections, nbFrames;
    sofa::simulation::Node::SPtr root;
    typename MechanicalObject<In1>::SPtr strain;
    typename MechanicalObject<Rigid3Types>::SPtr base, frames;
    typename TMapping::SPtr mapping;
    sofa::core::MechanicalParams params = *sofa::core::mechanicalparams::defaultInstance();
    const Eigen::Quaterniond baseRotation = Eigen::Quaterniond(0.8, 0.2, -0.4, 0.3).normalized();
    const Eigen::Vector3d basePosition{0.3, -0.2, 0.5};

    explicit Rig(const Layout &l)
        : layout(l), nbSections(l.sections.size() - 1), nbFrames(l.frames.size()) {
        root = sofa::simulation::getSimulation()->createNewNode("root");
        strain = sofa::core::objectmodel::New<MechanicalObject<In1>>();
        base = sofa::core::objectmodel::New<MechanicalObject<Rigid3Types>>();
        frames = sofa::core::objectmodel::New<MechanicalObject<Rigid3Types>>();
        mapping = sofa::core::objectmodel::New<TMapping>();
        root->createChild("strain")->addObject(strain);
        root->createChild("base")->addObject(base);
        auto frameNode = root->createChild("frames");
        frameNode->addObject(frames);
        frameNode->addObject(mapping);
        mapping->addInputModel1(strain.get());
        mapping->addInputModel2(base.get());
        mapping->addOutputModel(frames.get());

        const auto setAbscissae = [&](const char *name, const std::vector<double> &values) {
            auto *data =
                dynamic_cast<sofa::Data<sofa::type::vector<double>> *>(mapping->findData(name));
            data->setValue(sofa::type::vector<double>(values.begin(), values.end()));
        };
        setAbscissae("curv_abs_input", layout.sections);
        setAbscissae("curv_abs_output", layout.frames);
        dynamic_cast<sofa::Data<unsigned int> *>(mapping->findData("baseIndex"))
            ->setValue(baseIndex);

        strain->resize(nbSections);
        base->resize(baseIndex + 1);
        frames->resize(nbFrames);
        setPositions({std::vector<double>(nbSections * N, 0.), std::vector<double>(6, 0.)}, 0.);
        mapping->init();
        apply();
    }

    ~Rig() { sofa::simulation::node::unload(root); }

    /// Strains and base moved by `step` times a velocity of the parents
    void setPositions(const Parents &velocity, const double step) {
        auto q = sofa::helper::getWriteAccessor(*strain->write(vec_id::write_access::position));
        for (std::size_t i = 0; i < nbSections; ++i) {
            const auto xi = sectionStrain(i, N == 6);
            for (unsigned int j = 0; j < N; ++j)
                q[i][j] = xi[j] + step * velocity.strain[i * N + j];
        }
        const Eigen::Vector3d v(velocity.base[0], velocity.base[1], velocity.base[2]);
        const Eigen::Vector3d w(velocity.base[3], velocity.base[4], velocity.base[5]);
        Eigen::Quaterniond rotation = baseRotation;
        if (w.norm() > 0)
            rotation = Eigen::Quaterniond(Eigen::AngleAxisd(step * w.norm(), w.normalized())) *
                       baseRotation;
        const Eigen::Vector3d position = basePosition + step * v;
        auto x = sofa::helper::getWriteAccessor(*base->write(vec_id::write_access::position));
        x[baseIndex] = Rigid3Types::Coord({position.x(), position.y(), position.z()},
                                          {rotation.x(), rotation.y(), rotation.z(), rotation.w()});
    }

    void apply() {
        mapping->apply(&params, {frames->write(vec_id::write_access::position)},
                       {strain->read(vec_id::read_access::position)},
                       {base->read(vec_id::read_access::position)});
    }

    Rigid3Types::VecDeriv applyJ(const Parents &velocity) {
        {
            auto s = sofa::helper::getWriteAccessor(*strain->write(vec_id::write_access::velocity));
            s.resize(nbSections);
            for (std::size_t i = 0; i < nbSections; ++i)
                for (unsigned int j = 0; j < N; ++j) s[i][j] = velocity.strain[i * N + j];
            auto b = sofa::helper::getWriteAccessor(*base->write(vec_id::write_access::velocity));
            b.resize(baseIndex + 1);
            for (unsigned int j = 0; j < 6; ++j) b[baseIndex][j] = velocity.base[j];
        }
        mapping->applyJ(&params, {frames->write(vec_id::write_access::velocity)},
                        {strain->read(vec_id::read_access::velocity)},
                        {base->read(vec_id::read_access::velocity)});
        return frames->read(vec_id::read_access::velocity)->getValue();
    }

    static double force(const std::size_t frame, const unsigned int j) {
        return std::cos(1.0 + 2.0 * static_cast<double>(frame) + 3.0 * j);
    }

    void zeroParentForces() {
        auto s = sofa::helper::getWriteAccessor(*strain->write(vec_id::write_access::force));
        s.resize(nbSections);
        for (auto &f : s) f.clear();
        auto b = sofa::helper::getWriteAccessor(*base->write(vec_id::write_access::force));
        b.resize(baseIndex + 1);
        for (auto &f : b) f.clear();
    }

    /// Forces of the frames; the first one is skipped (left null) when asked
    void setFrameForces(const std::size_t nbNull = 0) {
        auto f = sofa::helper::getWriteAccessor(*frames->write(vec_id::write_access::force));
        f.resize(nbFrames);
        for (std::size_t k = 0; k < nbFrames; ++k)
            for (unsigned int j = 0; j < 6; ++j) f[k][j] = k < nbNull ? 0. : force(k - nbNull, j);
    }

    Parents parentForces() {
        Parents result;
        for (const auto &f : strain->read(vec_id::read_access::force)->getValue())
            for (unsigned int j = 0; j < N; ++j) result.strain.push_back(f[j]);
        const auto &b = base->read(vec_id::read_access::force)->getValue();
        for (unsigned int j = 0; j < 6; ++j) result.base.push_back(b[baseIndex][j]);
        // the other rigid of the base state receives nothing
        for (unsigned int j = 0; j < 6; ++j) EXPECT_EQ(b[0][j], 0.);
        return result;
    }

    Parents applyJT() {
        zeroParentForces();
        setFrameForces();
        mapping->applyJT(&params, {strain->write(vec_id::write_access::force)},
                         {base->write(vec_id::write_access::force)},
                         {frames->read(vec_id::read_access::force)});
        return parentForces();
    }

    Parents applyJTConstraint() {
        sofa::Data<Rigid3Types::MatrixDeriv> childRows;
        sofa::Data<typename In1::MatrixDeriv> strainRows;
        sofa::Data<Rigid3Types::MatrixDeriv> baseRows;
        {
            auto matrix = sofa::helper::getWriteAccessor(childRows);
            auto row = matrix->writeLine(0);
            for (std::size_t k = 0; k < nbFrames; ++k) {
                Rigid3Types::Deriv value;
                for (unsigned int j = 0; j < 6; ++j) value[j] = force(k, j);
                row.addCol(k, value);
            }
        }
        mapping->applyJT(sofa::core::constraintparams::defaultInstance(), {&strainRows},
                         {&baseRows}, {&childRows});

        Parents result{std::vector<double>(nbSections * N, 0.), std::vector<double>(6, 0.)};
        for (auto row = strainRows.getValue().begin(); row != strainRows.getValue().end(); ++row)
            for (auto column = row.begin(); column != row.end(); ++column)
                for (unsigned int j = 0; j < N; ++j)
                    result.strain[column.index() * N + j] += column.val()[j];
        for (auto row = baseRows.getValue().begin(); row != baseRows.getValue().end(); ++row)
            for (auto column = row.begin(); column != row.end(); ++column) {
                EXPECT_EQ(static_cast<unsigned int>(column.index()), baseIndex);
                for (unsigned int j = 0; j < 6; ++j) result.base[j] += column.val()[j];
            }
        return result;
    }

    /// Geometric stiffness on the strains, for a fixed strain displacement
    std::vector<double> applyDJT(const std::size_t nbNullForces) {
        {
            auto d = sofa::helper::getWriteAccessor(*strain->write(vec_id::write_access::dx));
            d.resize(nbSections);
            for (std::size_t i = 0; i < nbSections; ++i)
                for (unsigned int j = 0; j < N; ++j)
                    d[i][j] = std::sin(2.0 + 3.0 * static_cast<double>(i) + j);
        }
        zeroParentForces();
        setFrameForces(nbNullForces);
        params.setKFactor(1.0);
        mapping->applyDJT(&params, vec_id::write_access::force, vec_id::read_access::force);
        return parentForces().strain;
    }

    Parents parentVelocities() const {
        Parents velocity;
        for (std::size_t k = 0; k < nbSections * N; ++k)
            velocity.strain.push_back(std::sin(1.0 + 3.0 * static_cast<double>(k)));
        for (unsigned int j = 0; j < 6; ++j) velocity.base.push_back(std::cos(2.0 + 2.0 * j));
        return velocity;
    }
};

template<class TMapping>
class CosseratFrameLayoutTest : public sofa::testing::BaseTest {};

using Mappings = ::testing::Types<
    Cosserat::mapping::Strain2FramesCosseratMapping<Vec3Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::Strain2FramesCosseratMapping<Vec6Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::DiscreteCosseratMapping<Vec3Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::DiscreteCosseratMapping<Vec6Types, Rigid3Types, Rigid3Types>>;
TYPED_TEST_SUITE(CosseratFrameLayoutTest, Mappings);

TYPED_TEST(CosseratFrameLayoutTest, FramesMatchTheExactComposition) {
    for (const auto &layout : layouts()) {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        const auto &result = rig.frames->read(vec_id::read_access::position)->getValue();
        ASSERT_EQ(result.size(), rig.nbFrames);
        for (std::size_t f = 0; f < rig.nbFrames; ++f) {
            Eigen::Isometry3d expected = Eigen::Isometry3d::Identity();
            expected.linear() = rig.baseRotation.toRotationMatrix();
            expected.translation() = rig.basePosition;
            for (std::size_t i = 0; i < rig.nbSections; ++i) {
                const double length =
                    std::min(layout.frames[f], layout.sections[i + 1]) - layout.sections[i];
                if (length > 0)
                    expected = expected *
                               sectionExponential(sectionStrain(i, Rig<TypeParam>::N == 6), length);
            }
            const auto center = result[f].getCenter();
            const auto &q = result[f].getOrientation();
            const Eigen::Quaterniond rotation(q[3], q[0], q[1], q[2]);
            EXPECT_LT(
                (Eigen::Vector3d(center[0], center[1], center[2]) - expected.translation()).norm(),
                1e-10)
                << "frame " << f;
            EXPECT_LT((rotation.toRotationMatrix() - expected.linear()).norm(), 1e-9)
                << "frame " << f;
        }
    }
}

TYPED_TEST(CosseratFrameLayoutTest, VelocitiesMatchFiniteDifferences) {
    for (const auto &layout : layouts()) {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        const auto velocity = rig.parentVelocities();
        const auto result = rig.applyJ(velocity);
        ASSERT_EQ(result.size(), rig.nbFrames);

        const double step = 1e-6;
        const auto framesAt = [&](const double s) {
            rig.setPositions(velocity, s);
            rig.apply();
            return rig.frames->read(vec_id::read_access::position)->getValue();
        };
        const auto plus = framesAt(step);
        const auto minus = framesAt(-step);
        for (std::size_t f = 0; f < rig.nbFrames; ++f) {
            for (unsigned int j = 0; j < 3; ++j)
                EXPECT_NEAR(result[f][j],
                            (plus[f].getCenter()[j] - minus[f].getCenter()[j]) / (2 * step), 1e-6)
                    << "frame " << f << ", linear " << j;
            const auto &a = plus[f].getOrientation();
            const auto &b = minus[f].getOrientation();
            const Eigen::AngleAxisd turn(Eigen::Quaterniond(a[3], a[0], a[1], a[2]) *
                                         Eigen::Quaterniond(b[3], b[0], b[1], b[2]).conjugate());
            const Eigen::Vector3d angular = turn.axis() * turn.angle() / (2 * step);
            for (unsigned int j = 0; j < 3; ++j)
                EXPECT_NEAR(result[f][j + 3], angular[j], 1e-6)
                    << "frame " << f << ", angular " << j;
        }
    }
}

TYPED_TEST(CosseratFrameLayoutTest, ForcesAreTheTransposeOfVelocities) {
    for (const auto &layout : layouts()) {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        rig.applyJ(rig.parentVelocities());
        const auto forces = rig.applyJT();

        // component k of J^T f is the power of f in the frame velocities of the k-th unit parent
        // velocity
        const std::size_t nbStrainDofs = rig.nbSections * Rig<TypeParam>::N;
        for (std::size_t k = 0; k < nbStrainDofs + 6; ++k) {
            typename Rig<TypeParam>::Parents unit{std::vector<double>(nbStrainDofs, 0.),
                                                  std::vector<double>(6, 0.)};
            (k < nbStrainDofs ? unit.strain[k] : unit.base[k - nbStrainDofs]) = 1.;
            const auto velocity = rig.applyJ(unit);
            double power = 0.;
            for (std::size_t f = 0; f < rig.nbFrames; ++f)
                for (unsigned int j = 0; j < 6; ++j) power += rig.force(f, j) * velocity[f][j];
            if (k < nbStrainDofs)
                EXPECT_NEAR(forces.strain[k], power, 1e-9) << "strain dof " << k;
            else
                EXPECT_NEAR(forces.base[k - nbStrainDofs], power, 1e-9)
                    << "base dof " << k - nbStrainDofs;
        }
    }
}

TYPED_TEST(CosseratFrameLayoutTest, ConstraintsMatchForces) {
    for (const auto &layout : layouts()) {
        SCOPED_TRACE(layout.name);
        Rig<TypeParam> rig(layout);
        rig.applyJ(rig.parentVelocities());
        const auto forces = rig.applyJT();
        const auto constraint = rig.applyJTConstraint();
        for (std::size_t k = 0; k < forces.strain.size(); ++k)
            EXPECT_NEAR(constraint.strain[k], forces.strain[k], 1e-9) << "strain dof " << k;
        for (unsigned int j = 0; j < 6; ++j)
            EXPECT_NEAR(constraint.base[j], forces.base[j], 1e-9) << "base dof " << j;
    }
}

TYPED_TEST(CosseratFrameLayoutTest, NullForceAtTheBaseLeavesTheGeometricStiffnessUnchanged) {
    for (const auto &layout : layouts()) {
        SCOPED_TRACE(layout.name);
        Layout extended = layout;
        extended.frames.insert(extended.frames.begin(), extended.sections.front());
        Rig<TypeParam> rig(layout);
        Rig<TypeParam> reference(extended);
        rig.applyJ(rig.parentVelocities());
        reference.applyJ(reference.parentVelocities());
        const auto result = rig.applyDJT(0);
        const auto expected = reference.applyDJT(1);
        ASSERT_EQ(result.size(), expected.size());
        for (std::size_t k = 0; k < result.size(); ++k)
            EXPECT_NEAR(result[k], expected[k], 1e-12) << "strain dof " << k;
    }
}

}  // namespace
