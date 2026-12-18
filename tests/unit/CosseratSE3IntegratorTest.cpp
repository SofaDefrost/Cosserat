#include <gtest/gtest.h>

#include <Cosserat/utils/CosseratSE3Integrator.h>
#include <Cosserat/utils/strain.h>
#include <liegroups/SE3.h>

#include <vector>

using sofa::component::cosserat::liegroups::SE3;
using sofa::component::cosserat::utils::CosseratSE3Integrator;
using sofa::component::cosserat::utils::expCosserat;
using sofa::component::cosserat::utils::toCosseratTangent;

namespace {

using Group = SE3<double>;
using Tangent = Group::TangentVector;
using Adapter = CosseratSE3Integrator<double>;

double poseError(const Group& reference, const Group& value)
{
    return reference.inverse().compose(value).log().norm();
}

}  // namespace

TEST(CosseratStrainTest, ExpCosseratDeducesScalarAndMatchesDirectExp)
{
    Tangent strain;
    strain << 1e-9, -2e-9, 3e-9, 0.04, -0.05, 0.06;
    const double length = 0.3;

    const Tangent tangent = toCosseratTangent(strain);
    const Group actual = expCosserat(strain, length);
    const Group expected = Group::exp(length * tangent);

    EXPECT_DOUBLE_EQ(tangent[3], strain[3] + 1.0);
    EXPECT_EQ((actual.matrix() - expected.matrix()).cwiseAbs().maxCoeff(), 0.0);
}

TEST(CosseratStrainTest, ExpCosseratSupportsFloat)
{
    using FloatGroup = SE3<float>;
    using FloatTangent = FloatGroup::TangentVector;

    FloatTangent strain;
    strain << 1e-6F, -2e-6F, 3e-6F, 0.04F, -0.05F, 0.06F;
    const float length = 0.3F;

    const FloatTangent tangent = toCosseratTangent(strain);
    const FloatGroup actual = expCosserat(strain, length);
    const FloatGroup expected = FloatGroup::exp(length * tangent);

    EXPECT_EQ((actual.matrix() - expected.matrix()).cwiseAbs().maxCoeff(), 0.0F);
}

TEST(CosseratSE3IntegratorTest, EulerAndMidpointMatchDirectExpForVaryingStrain)
{
    Tangent initialStrain;
    Tangent derivative;
    initialStrain << 0.3, 0.1, 0.05, 0.02, 0.0, 0.01;
    derivative << 0.2, -0.1, 0.1, 0.01, 0.02, 0.0;
    const auto strainField = [&](double s) { return initialStrain + s * derivative; };
    Tangent initialTangent;
    initialTangent << 0.1, -0.2, 0.3, 0.2, 0.1, -0.1;
    const Group initialGroup = Group::exp(initialTangent);
    const double s0 = 0.07;
    const double ds = 0.2;

    const Tangent eulerTangent = toCosseratTangent(Tangent(strainField(s0)));
    const Tangent midpointTangent = toCosseratTangent(Tangent(strainField(s0 + ds / 2.0)));
    const Group expectedEuler = initialGroup.compose(Group::exp(ds * eulerTangent));
    const Group expectedMidpoint = initialGroup.compose(Group::exp(ds * midpointTangent));
    const Group actualEuler = Adapter::integrateEuler(initialGroup, strainField, s0, ds);
    const Group actualMidpoint = Adapter::integrateMidpoint(initialGroup, strainField, s0, ds);

    EXPECT_NEAR(poseError(expectedEuler, actualEuler), 0.0, 1e-14);
    EXPECT_NEAR(poseError(expectedMidpoint, actualMidpoint), 0.0, 1e-14);
}

TEST(CosseratSE3IntegratorTest, RKMK4AdaptsStrainBeforeBracket)
{
    // For raw strain r(s) = (0, s, 0, 0, 0, 0), the adapted tangent is
    // xi(s) = (0, s, 0, 1, 0, 0). The RK average is
    // (0, h^2/2, 0, h, 0, 0), and [xi(0), xi(h)] contributes h^3/12 at index 5.
    const auto strainField = [](double s)
    {
        Tangent strain = Tangent::Zero();
        strain[1] = s;
        return strain;
    };
    const Group initialGroup = Group::Identity();
    constexpr double ds = 0.2;

    Tangent expectedSigma;
    expectedSigma << 0.0, ds * ds / 2.0, 0.0, ds, 0.0, ds * ds * ds / 12.0;
    const Group expected = initialGroup.compose(Group::exp(expectedSigma));
    const Group actual = Adapter::integrateRKMK4(initialGroup, strainField, 0.0, ds);

    EXPECT_NEAR(poseError(expected, actual), 0.0, 1e-14);
}

TEST(CosseratSE3IntegratorTest, ConstantStrainMatchesFreeExpCosseratForAllMethods)
{
    Tangent strain;
    strain << 0.2, 0.1, 0.05, 0.01, 0.0, 0.0;
    const auto strainField = [&](double) { return strain; };
    const Group initialGroup = Group::Identity();
    const double length = 0.1;
    const Group expected = initialGroup.compose(expCosserat(strain, length));

    const Group euler = Adapter::integrateEuler(initialGroup, strainField, 0.0, length);
    const Group midpoint = Adapter::integrateMidpoint(initialGroup, strainField, 0.0, length);
    const Group rkmk4 = Adapter::integrateRKMK4(initialGroup, strainField, 0.0, length);

    EXPECT_NEAR(poseError(expected, euler), 0.0, 1e-14);
    EXPECT_NEAR(poseError(expected, midpoint), 0.0, 1e-14);
    EXPECT_NEAR(poseError(expected, rkmk4), 0.0, 1e-14);
}

TEST(CosseratSE3IntegratorTest, MultiStepAndPathAreConsistentForEveryMethod)
{
    Tangent initialStrain;
    Tangent derivative;
    initialStrain << 0.3, 0.1, 0.05, 0.02, 0.0, 0.01;
    derivative << 0.2, -0.1, 0.1, 0.01, 0.02, 0.0;
    const auto strainField = [&](double s) { return initialStrain + s * derivative; };
    const Group initialGroup = Group::Identity();
    constexpr int stepCount = 4;
    constexpr double length = 0.3;
    constexpr double ds = length / stepCount;

    const Adapter::Method methods[] = {
        Adapter::Method::Euler,
        Adapter::Method::Midpoint,
        Adapter::Method::RKMK4,
    };

    for (const Adapter::Method method : methods)
    {
        Group expected = initialGroup;
        std::vector<Group> expectedPath = {expected};
        for (int i = 0; i < stepCount; ++i)
        {
            const double s = i * ds;
            switch (method)
            {
                case Adapter::Method::Euler:
                    expected = Adapter::integrateEuler(expected, strainField, s, ds);
                    break;
                case Adapter::Method::Midpoint:
                    expected = Adapter::integrateMidpoint(expected, strainField, s, ds);
                    break;
                case Adapter::Method::RKMK4:
                    expected = Adapter::integrateRKMK4(expected, strainField, s, ds);
                    break;
            }
            expectedPath.push_back(expected);
        }

        const Group actual = Adapter::integrate(initialGroup, strainField, 0.0, length,
                                                stepCount, method);
        const auto actualPath = Adapter::integratePath(initialGroup, strainField, 0.0, length,
                                                       stepCount, method);

        ASSERT_EQ(actualPath.size(), expectedPath.size());
        EXPECT_NEAR(poseError(expected, actual), 0.0, 1e-13);
        for (std::size_t i = 0; i < actualPath.size(); ++i)
        {
            EXPECT_NEAR(poseError(expectedPath[i], actualPath[i]), 0.0, 1e-13);
        }
    }
}

TEST(CosseratSE3IntegratorTest, ZeroStrainGivesPureTranslationForEveryMethod)
{
    const Tangent zero = Tangent::Zero();
    const auto strainField = [&](double) { return zero; };
    const Group initialGroup = Group::Identity();
    constexpr double length = 0.4;

    const Group euler = Adapter::integrateEuler(initialGroup, strainField, 0.0, length);
    const Group midpoint = Adapter::integrateMidpoint(initialGroup, strainField, 0.0, length);
    const Group rkmk4 = Adapter::integrateRKMK4(initialGroup, strainField, 0.0, length);

    for (const Group& group : {euler, midpoint, rkmk4})
    {
        EXPECT_NEAR(group.translation().x(), length, 1e-14);
        EXPECT_NEAR(group.translation().y(), 0.0, 1e-14);
        EXPECT_NEAR(group.translation().z(), 0.0, 1e-14);
        EXPECT_NEAR(group.rotation().log().norm(), 0.0, 1e-14);
    }
}
