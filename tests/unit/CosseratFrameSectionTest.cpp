/******************************************************************************
 * Cosserat Plugin — section of the output frames                             *
 *                                                                            *
 * The strain is constant on each section, so the exact pose at abscissa s is *
 * the base pose composed with the section exponentials up to s. A frame that *
 * is attached to the wrong section misses this pose.                         *
 *                                                                            *
 * Strain2FramesCosseratMapping and DiscreteCosseratMapping, Vec3 and Vec6    *
 * strains. The layouts go from long sections to sub-millimetre ones, with    *
 * frames close to the section nodes: the result must not depend on the       *
 * length unit, nor on the abscissa of the base.                              *
 *                                                                            *
 * Frames2StrainCosseratMapping, the inverse mapping, shares the section       *
 * lengths: its velocities are checked against finite differences.             *
 ******************************************************************************/

#include <Cosserat/mapping/DiscreteCosseratMapping.h>
#include <Cosserat/mapping/Frames2StrainCosseratMapping.h>
#include <Cosserat/mapping/Strain2FramesCosseratMapping.h>
#include <gtest/gtest.h>
#include <sofa/component/statecontainer/MechanicalObject.h>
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

/// `count` sections of length `h`, `perSection` frames in each of them
Layout regular(const char *name, const int count, const double h, const int perSection) {
    Layout layout{name, {}, {}};
    for (int i = 0; i <= count; ++i) layout.sections.push_back(h * i);
    for (int i = 0; i <= count * perSection; ++i) layout.frames.push_back(h / perSection * i);
    return layout;
}

const std::vector<Layout> &layouts() {
    static const std::vector<Layout> list{
        regular("long sections", 3, 10.0, 2),
        regular("2 mm sections, frames every 0.5 mm", 3, 0.002, 4),
        regular("1 mm sections, frames every 0.25 mm", 4, 0.001, 4),
        regular("0.5 mm sections, frames every 0.1 mm", 4, 0.0005, 5),
        {"sections without frame",
         {0., 0.0005, 0.001, 0.0015, 0.002, 0.0025},
         {0., 0.0003, 0.0023, 0.0025}},
        {"frame just after a node", {0., 1., 2.}, {0., 1.0005, 2.}},
        {"two frames just before a node", {0., 1., 2.}, {0., 0.9995, 0.9998, 2.}},
        // 0.1 + 0.2 > 0.3, 0.2 + 0.4 > 0.6 and 0.3 + 0.6 < 0.9 in floating point
        {"rounding noise on the nodes", {0., 0.3, 0.6, 0.9}, {0., 0.1 + 0.2, 0.2 + 0.4, 0.3 + 0.6}},
        {"base abscissa not zero", {1., 2., 3.}, {1., 1.5, 3.}},
        {"1 mm sections, base abscissa at 5 mm",
         {0.005, 0.006, 0.007},
         {0.005, 0.0055, 0.0065, 0.007}},
    };
    return list;
}

/// Deterministic strain of section i: curvatures of order 1 / h (large rotation on every section,
/// different from one section to the next), small shear and elongation.
Eigen::Matrix<double, 6, 1> sectionStrain(const std::size_t i, const double h,
                                          const bool withLinearStrain) {
    const double k = static_cast<double>(i);
    Eigen::Matrix<double, 6, 1> xi = Eigen::Matrix<double, 6, 1>::Zero();
    xi.head<3>() =
        Eigen::Vector3d(std::sin(1.0 + k), std::cos(2.0 * k), std::sin(3.0 + 2.0 * k)) * (0.8 / h);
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

template<class TMapping>
class CosseratFrameSectionTest : public sofa::testing::BaseTest {
   public:
    using In1 = typename TMapping::In1;
    using StrainState = MechanicalObject<In1>;
    using RigidState = MechanicalObject<Rigid3Types>;
    static constexpr unsigned int N = In1::deriv_total_size;

    void checkLayout(const Layout &layout) {
        const std::size_t nbSections = layout.sections.size() - 1;
        const std::size_t nbFrames = layout.frames.size();

        auto root = sofa::simulation::getSimulation()->createNewNode("root");
        auto strain = sofa::core::objectmodel::New<StrainState>();
        auto base = sofa::core::objectmodel::New<RigidState>();
        auto frames = sofa::core::objectmodel::New<RigidState>();
        auto mapping = sofa::core::objectmodel::New<TMapping>();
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
            ASSERT_NE(data, nullptr) << name;
            data->setValue(sofa::type::vector<double>(values.begin(), values.end()));
        };
        setAbscissae("curv_abs_input", layout.sections);
        setAbscissae("curv_abs_output", layout.frames);

        const Eigen::Quaterniond baseRotation =
            Eigen::Quaterniond(0.8, 0.2, -0.4, 0.3).normalized();
        const Eigen::Vector3d basePosition(0.3, -0.2, 0.5);

        strain->resize(nbSections);
        base->resize(1);
        frames->resize(nbFrames);
        {
            auto q = sofa::helper::getWriteAccessor(*strain->write(vec_id::write_access::position));
            for (std::size_t i = 0; i < nbSections; ++i) {
                const auto xi =
                    sectionStrain(i, layout.sections[i + 1] - layout.sections[i], N == 6);
                for (unsigned int j = 0; j < N; ++j) q[i][j] = xi[j];
            }
            auto x = sofa::helper::getWriteAccessor(*base->write(vec_id::write_access::position));
            x[0] = Rigid3Types::Coord(
                {basePosition.x(), basePosition.y(), basePosition.z()},
                {baseRotation.x(), baseRotation.y(), baseRotation.z(), baseRotation.w()});
        }
        mapping->init();
        mapping->apply(sofa::core::mechanicalparams::defaultInstance(),
                       {frames->write(vec_id::write_access::position)},
                       {strain->read(vec_id::read_access::position)},
                       {base->read(vec_id::read_access::position)});

        const auto &result = frames->read(vec_id::read_access::position)->getValue();
        ASSERT_EQ(result.size(), nbFrames);
        for (std::size_t f = 0; f < nbFrames; ++f) {
            const double s = layout.frames[f];
            Eigen::Isometry3d expected = Eigen::Isometry3d::Identity();
            expected.linear() = baseRotation.toRotationMatrix();
            expected.translation() = basePosition;
            for (std::size_t i = 0; i < nbSections; ++i) {
                const double length = std::min(s, layout.sections[i + 1]) - layout.sections[i];
                if (length > 0)
                    expected =
                        expected *
                        sectionExponential(
                            sectionStrain(i, layout.sections[i + 1] - layout.sections[i], N == 6),
                            length);
            }

            const auto center = result[f].getCenter();
            const auto &q = result[f].getOrientation();
            const Eigen::Quaterniond rotation(q[3], q[0], q[1], q[2]);
            const double positionError =
                (Eigen::Vector3d(center[0], center[1], center[2]) - expected.translation()).norm();
            const double rotationError = (rotation.toRotationMatrix() - expected.linear()).norm();
            EXPECT_LT(positionError, 1e-10 * layout.sections.back())
                << "frame " << f << " at s = " << s;
            EXPECT_LT(rotationError, 1e-9) << "frame " << f << " at s = " << s;
        }
        sofa::simulation::node::unload(root);
    }
};

using Mappings = ::testing::Types<
    Cosserat::mapping::Strain2FramesCosseratMapping<Vec3Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::Strain2FramesCosseratMapping<Vec6Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::DiscreteCosseratMapping<Vec3Types, Rigid3Types, Rigid3Types>,
    Cosserat::mapping::DiscreteCosseratMapping<Vec6Types, Rigid3Types, Rigid3Types>>;
TYPED_TEST_SUITE(CosseratFrameSectionTest, Mappings);

TYPED_TEST(CosseratFrameSectionTest, FramesMatchTheExactComposition) {
    for (const auto &layout : layouts()) {
        SCOPED_TRACE(layout.name);
        this->checkLayout(layout);
    }
}

/// Frames2Strain: one frame on each section end, placed by the exact composition of the section
/// exponentials
class Frames2StrainSectionLengthTest : public sofa::testing::BaseTest {
   public:
    using Mapping = Cosserat::mapping::Frames2StrainCosseratMapping<Rigid3Types, Vec6Types>;

    void checkSections(const std::vector<double> &sections) {
        const std::size_t nbSections = sections.size() - 1;

        auto root = sofa::simulation::getSimulation()->createNewNode("root");
        auto frames = sofa::core::objectmodel::New<MechanicalObject<Rigid3Types>>();
        auto strain = sofa::core::objectmodel::New<MechanicalObject<Vec6Types>>();
        auto mapping = sofa::core::objectmodel::New<Mapping>();
        root->addObject(frames);
        auto strainNode = root->createChild("strain");
        strainNode->addObject(strain);
        strainNode->addObject(mapping);
        mapping->setModels(frames.get(), strain.get());

        for (const char *name : {"curv_abs_input", "curv_abs_output"}) {
            auto *data =
                dynamic_cast<sofa::Data<sofa::type::vector<double>> *>(mapping->findData(name));
            ASSERT_NE(data, nullptr) << name;
            data->setValue(sofa::type::vector<double>(sections.begin(), sections.end()));
        }

        frames->resize(sections.size());
        strain->resize(nbSections);
        Rigid3Types::VecCoord poses(sections.size());
        Eigen::Isometry3d g = Eigen::Isometry3d::Identity();
        g.linear() = Eigen::Quaterniond(0.8, 0.2, -0.4, 0.3).normalized().toRotationMatrix();
        g.translation() = Eigen::Vector3d(0.3, -0.2, 0.5);
        for (std::size_t i = 0; i <= nbSections; ++i) {
            const Eigen::Quaterniond q(g.linear());
            poses[i] =
                Rigid3Types::Coord({g.translation().x(), g.translation().y(), g.translation().z()},
                                   {q.x(), q.y(), q.z(), q.w()});
            if (i < nbSections) {
                const double h = sections[i + 1] - sections[i];
                g = g * sectionExponential(sectionStrain(i, h, true), h);
            }
        }
        frames->write(vec_id::write_access::position)->setValue(poses);
        mapping->init();

        const auto *params = sofa::core::mechanicalparams::defaultInstance();
        const auto strainsAt = [&](const Rigid3Types::VecCoord &x) {
            sofa::Data<Rigid3Types::VecCoord> in;
            sofa::Data<Vec6Types::VecCoord> out;
            in.setValue(x);
            mapping->apply(params, out, in);
            return out.getValue();
        };

        const auto strains = strainsAt(poses);
        ASSERT_EQ(strains.size(), nbSections);
        for (std::size_t i = 0; i < nbSections; ++i) {
            const double h = sections[i + 1] - sections[i];
            // this mapping returns the full twist, unit stretch along e_x included
            Eigen::Matrix<double, 6, 1> xi = sectionStrain(i, h, true);
            xi[3] += 1.0;
            for (unsigned int j = 0; j < 6; ++j)
                EXPECT_NEAR(strains[i][j], xi[j], 1e-9 / h)
                    << "section " << i << ", component " << j;
        }
        strain->write(vec_id::write_access::position)->setValue(strains);

        // Velocity of each frame: linear velocity of its center and angular velocity, both in the
        // world frame. The linear part is scaled with the rod, so that both parts weigh the same in
        // the strain rate.
        const double length = sections.back() - sections.front();
        Rigid3Types::VecDeriv velocity(poses.size());
        for (std::size_t f = 0; f < poses.size(); ++f) {
            const double k = static_cast<double>(f);
            for (unsigned int j = 0; j < 3; ++j) {
                velocity[f][j] = std::sin(1.0 + 3.0 * k + j) * length;
                velocity[f][j + 3] = std::cos(2.0 + k + 2.0 * j);
            }
        }

        const auto moved = [&](const double step) {
            Rigid3Types::VecCoord x = poses;
            for (std::size_t f = 0; f < x.size(); ++f) {
                const Eigen::Vector3d v(velocity[f][0], velocity[f][1], velocity[f][2]);
                const Eigen::Vector3d w(velocity[f][3], velocity[f][4], velocity[f][5]);
                const auto &q = poses[f].getOrientation();
                const Eigen::Quaterniond rotated =
                    Eigen::Quaterniond(Eigen::AngleAxisd(step * w.norm(), w.normalized())) *
                    Eigen::Quaterniond(q[3], q[0], q[1], q[2]);
                for (unsigned int j = 0; j < 3; ++j) x[f].getCenter()[j] += step * v[j];
                x[f].getOrientation() = {rotated.x(), rotated.y(), rotated.z(), rotated.w()};
            }
            return x;
        };

        sofa::Data<Rigid3Types::VecDeriv> in;
        sofa::Data<Vec6Types::VecDeriv> out;
        in.setValue(velocity);
        mapping->applyJ(params, out, in);

        const double step = 1e-6;
        const auto plus = strainsAt(moved(step));
        const auto minus = strainsAt(moved(-step));
        const auto &rate = out.getValue();
        ASSERT_EQ(rate.size(), nbSections);
        for (std::size_t i = 0; i < nbSections; ++i) {
            const double h = sections[i + 1] - sections[i];
            for (unsigned int j = 0; j < 6; ++j)
                EXPECT_NEAR(rate[i][j], (plus[i][j] - minus[i][j]) / (2 * step), 1e-5 / h)
                    << "section " << i << ", component " << j;
        }
        sofa::simulation::node::unload(root);
    }
};

TEST_F(Frames2StrainSectionLengthTest, VelocitiesMatchFiniteDifferences) {
    const std::vector<Layout> list{
        {"base abscissa at zero", {0., 1., 2.}, {}},
        {"base abscissa not zero", {1., 2., 3.}, {}},
        {"1 mm sections, base abscissa at 5 mm", {0.005, 0.006, 0.007}, {}},
    };
    for (const auto &layout : list) {
        SCOPED_TRACE(layout.name);
        this->checkSections(layout.sections);
    }
}

}  // namespace
