#include <gtest/gtest.h>
#include <liegroups/LieGroupIntegrator.h>
#include <liegroups/SE3.h>
#include <liegroups/SO3.h>

#include <cmath>

using sofa::component::cosserat::liegroups::LieGroupIntegrator;
using sofa::component::cosserat::liegroups::SE3;
using sofa::component::cosserat::liegroups::SO3;

namespace {

template<typename Group>
double poseError(const Group& reference, const Group& value)
{
    return reference.inverse().compose(value).log().norm();
}

template<typename Group, typename Field>
Group fineMidpointReference(const Group& initialGroup, Field&& tangentField,
                            typename Group::Scalar length, int stepCount)
{
    using Scalar = typename Group::Scalar;
    const Scalar two = Scalar(2);
    const Scalar ds = length / Scalar(stepCount);
    Group group = initialGroup;

    for (int i = 0; i < stepCount; ++i)
    {
        const Scalar s = Scalar(i) * ds;
        const auto tangent = tangentField(s + ds / two);
        group = group.compose(Group::exp(ds * tangent));
    }
    return group;
}

}  // namespace

TEST(LieGroupIntegratorTest, SO3EulerMatchesDirectExponential)
{
    using Group = SO3<double>;
    using Tangent = Group::TangentVector;
    using Integrator = LieGroupIntegrator<Group>;

    const Tangent omega(0.1, -0.2, 0.3);
    const Tangent derivative(0.2, 0.1, -0.1);
    const auto tangentField = [&](double s) { return omega + s * derivative; };
    const Group initialGroup = Group::exp(Tangent(0.2, 0.1, -0.1));
    const double s0 = 0.3;
    const double ds = 0.05;

    const Group expected = initialGroup.compose(Group::exp(ds * tangentField(s0)));
    const Group actual = Integrator::integrateEuler(initialGroup, tangentField, s0, ds);

    EXPECT_NEAR(poseError(expected, actual), 0.0, 1e-14);
}

TEST(LieGroupIntegratorTest, SE3MidpointMatchesDirectExponential)
{
    using Group = SE3<double>;
    using Tangent = Group::TangentVector;
    using Integrator = LieGroupIntegrator<Group>;

    Tangent initialTangent;
    Tangent derivative;
    initialTangent << 0.3, 0.1, 0.05, 0.02, 0.0, 0.01;
    derivative << 0.2, -0.1, 0.1, 0.01, 0.02, 0.0;
    const auto tangentField = [&](double s) { return initialTangent + s * derivative; };
    const Group initialGroup = Group::Identity();
    const double s0 = 0.07;
    const double ds = 0.2;
    const double midpoint = s0 + ds / 2.0;

    const Group expected = initialGroup.compose(Group::exp(ds * tangentField(midpoint)));
    const Group actual = Integrator::integrateMidpoint(initialGroup, tangentField, s0, ds);

    EXPECT_NEAR(poseError(expected, actual), 0.0, 1e-14);
}

TEST(LieGroupIntegratorTest, SO3BracketMatchesCrossProduct)
{
    using Group = SO3<double>;
    using Tangent = Group::TangentVector;

    const Tangent first(0.1, -0.2, 0.3);
    const Tangent second(-0.4, 0.2, 0.1);

    EXPECT_NEAR((Group::lieBracket(first, second) - first.cross(second)).norm(), 0.0, 1e-15);
}

TEST(LieGroupIntegratorTest, SE3BracketMatchesAdjointProduct)
{
    using Group = SE3<double>;
    using Tangent = Group::TangentVector;

    Tangent first;
    Tangent second;
    first << 0.1, -0.2, 0.3, 0.4, 0.2, -0.1;
    second << -0.3, 0.2, 0.1, 0.2, -0.4, 0.3;

    EXPECT_NEAR((Group::lieBracket(first, second) - Group::ad(first) * second).norm(),
                0.0, 1e-14);
}

TEST(LieGroupIntegratorTest, SO3RKMK4UsesTheGroupBracket)
{
    using Group = SO3<double>;
    using Tangent = Group::TangentVector;
    using Integrator = LieGroupIntegrator<Group>;

    const Tangent initialTangent(0.1, -0.2, 0.3);
    const Tangent derivative(0.2, 0.1, -0.1);
    const auto tangentField = [&](double s) { return initialTangent + s * derivative; };
    const Group initialGroup = Group::Identity();
    const double ds = 0.1;

    const Tangent k1 = tangentField(0.0);
    const Tangent k2 = tangentField(ds / 2.0);
    const Tangent k3 = tangentField(ds / 2.0);
    const Tangent k4 = tangentField(ds);
    const Tangent sigma = ds * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
        + (ds * ds / 12.0) * k1.cross(k4);
    const Group expected = initialGroup.compose(Group::exp(sigma));
    const Group actual = Integrator::integrateRKMK4(initialGroup, tangentField, 0.0, ds);

    EXPECT_NEAR(poseError(expected, actual), 0.0, 1e-14);
}

TEST(LieGroupIntegratorTest, SO3RKMK4HasFourthOrderGlobalConvergence)
{
    using Group = SO3<double>;
    using Tangent = Group::TangentVector;
    using Integrator = LieGroupIntegrator<Group>;

    const Tangent initialTangent(1.0, 0.0, 0.0);
    const Tangent derivative(0.0, 1.0, 0.0);
    const auto tangentField = [&](double s) { return initialTangent + s * derivative; };
    const Group initialGroup = Group::Identity();
    constexpr double length = 0.7;
    const Group reference = fineMidpointReference(initialGroup, tangentField, length, 40000);
    const Group coarse = Integrator::integrate(initialGroup, tangentField, 0.0, length, 1,
                                               Integrator::Method::RKMK4);
    const Group medium = Integrator::integrate(initialGroup, tangentField, 0.0, length, 2,
                                               Integrator::Method::RKMK4);
    const Group fine = Integrator::integrate(initialGroup, tangentField, 0.0, length, 4,
                                             Integrator::Method::RKMK4);

    const double coarseError = poseError(reference, coarse);
    const double mediumError = poseError(reference, medium);
    const double fineError = poseError(reference, fine);
    const double firstOrder = std::log(coarseError / mediumError) / std::log(2.0);
    const double secondOrder = std::log(mediumError / fineError) / std::log(2.0);

    EXPECT_GT(firstOrder, 3.5) << coarseError << " " << mediumError;
    EXPECT_LT(firstOrder, 4.5) << coarseError << " " << mediumError;
    EXPECT_GT(secondOrder, 3.5) << mediumError << " " << fineError;
    EXPECT_LT(secondOrder, 4.5) << mediumError << " " << fineError;
}

TEST(LieGroupIntegratorTest, SE3RKMK4HasFourthOrderGlobalConvergence)
{
    using Group = SE3<double>;
    using Tangent = Group::TangentVector;
    using Integrator = LieGroupIntegrator<Group>;

    Tangent initialTangent;
    Tangent linearDerivative;
    Tangent quadraticDerivative;
    initialTangent << 0.3, 0.1, 0.05, 0.02, 0.0, 0.01;
    linearDerivative << 0.2, -0.1, 0.1, 0.01, 0.02, 0.0;
    quadraticDerivative << -0.07, 0.04, 0.09, 0.03, -0.02, 0.01;
    const auto tangentField = [&](double s)
    {
        return initialTangent + s * linearDerivative + s * s * quadraticDerivative;
    };

    const Group initialGroup = Group::Identity();
    const double length = 0.2;
    const Group reference = fineMidpointReference(initialGroup, tangentField, length, 40000);
    const Group coarse = Integrator::integrate(initialGroup, tangentField, 0.0, length, 1,
                                               Integrator::Method::RKMK4);
    const Group medium = Integrator::integrate(initialGroup, tangentField, 0.0, length, 2,
                                               Integrator::Method::RKMK4);
    const Group fine = Integrator::integrate(initialGroup, tangentField, 0.0, length, 4,
                                             Integrator::Method::RKMK4);

    const double coarseError = poseError(reference, coarse);
    const double mediumError = poseError(reference, medium);
    const double fineError = poseError(reference, fine);
    const double firstOrder = std::log(coarseError / mediumError) / std::log(2.0);
    const double secondOrder = std::log(mediumError / fineError) / std::log(2.0);

    EXPECT_GT(firstOrder, 3.5) << coarseError << " " << mediumError;
    EXPECT_LT(firstOrder, 4.5) << coarseError << " " << mediumError;
    EXPECT_GT(secondOrder, 3.5) << mediumError << " " << fineError;
    EXPECT_LT(secondOrder, 4.5) << mediumError << " " << fineError;
}

TEST(LieGroupIntegratorTest, SO3IntegratePathMatchesIntegrate)
{
    using Group = SO3<double>;
    using Tangent = Group::TangentVector;
    using Integrator = LieGroupIntegrator<Group>;

    const Tangent initialTangent(0.1, -0.2, 0.3);
    const Tangent derivative(0.2, 0.1, -0.1);
    const auto tangentField = [&](double s) { return initialTangent + s * derivative; };
    const Group initialGroup = Group::exp(Tangent(0.2, 0.1, -0.1));
    constexpr int stepCount = 4;
    constexpr double length = 0.3;

    const auto path = Integrator::integratePath(initialGroup, tangentField, 0.0, length,
                                                stepCount, Integrator::Method::Midpoint);
    const Group finalGroup = Integrator::integrate(initialGroup, tangentField, 0.0, length,
                                                   stepCount, Integrator::Method::Midpoint);

    ASSERT_EQ(path.size(), static_cast<std::size_t>(stepCount + 1));
    EXPECT_TRUE(path.front().isApprox(initialGroup));
    EXPECT_NEAR(poseError(finalGroup, path.back()), 0.0, 1e-14);
}
