#include <gtest/gtest.h>
#include <Cosserat/utils/CosseratSE3Integrator.h>
#include <Cosserat/utils/strain.h>
#include <liegroups/SE3.h>

#include <cmath>
#include <vector>

using namespace sofa::component::cosserat::liegroups;
using sofa::component::cosserat::utils::CosseratSE3Integrator;
using sofa::component::cosserat::utils::expCosserat;
using SE3d = SE3<double>;
using Integrator = CosseratSE3Integrator<double>;
using TangentVector = SE3d::TangentVector;

// ── Helpers ───────────────────────────────────────────────────────────────────

// Pose error metric: norm of the log of the relative transformation
static double poseError(const SE3d& g_ref, const SE3d& g_approx) {
    return g_ref.inverse().compose(g_approx).log().norm();
}

// Constant strain field (piecewise-constant elements)
static Integrator::StrainField constantField(const TangentVector& xi) {
    return [xi](double) { return xi; };
}

// Linearly varying strain field: xi(s) = xi0 + s * dxi
static Integrator::StrainField linearField(const TangentVector& xi0, const TangentVector& dxi) {
    return [xi0, dxi](double s) { return xi0 + s * dxi; };
}

static Eigen::Matrix<double, 4, 4> matrixHat(const TangentVector& xi)
{
    Eigen::Matrix<double, 4, 4> result = Eigen::Matrix<double, 4, 4>::Zero();
    result(0, 1) = -xi[2];
    result(0, 2) = xi[1];
    result(1, 0) = xi[2];
    result(1, 2) = -xi[0];
    result(2, 0) = -xi[1];
    result(2, 1) = xi[0];
    result(0, 3) = xi[3];
    result(1, 3) = xi[4];
    result(2, 3) = xi[5];
    return result;
}

// Independent classical RK4 integration of g' = g * hat(xi(s)) on 4x4 matrices.
// This reference does not use LieGroupIntegrator or its RKMK4 formula.
template<typename Field>
static SE3d matrixRK4Reference(const SE3d& initialGroup, Field&& strainField,
                               double s0, double length, int stepCount)
{
    using Matrix4 = SE3d::Matrix4;
    const double ds = length / static_cast<double>(stepCount);
    Matrix4 group = initialGroup.matrix();
    const auto tangentHat = [&strainField](double s)
    {
        return matrixHat(
            sofa::component::cosserat::utils::toCosseratTangent(TangentVector(strainField(s))));
    };

    for (int i = 0; i < stepCount; ++i)
    {
        const double s = s0 + static_cast<double>(i) * ds;
        const Matrix4 k1 = group * tangentHat(s);
        const Matrix4 k2 = (group + (ds / 2.0) * k1) * tangentHat(s + ds / 2.0);
        const Matrix4 k3 = (group + (ds / 2.0) * k2) * tangentHat(s + ds / 2.0);
        const Matrix4 k4 = (group + ds * k3) * tangentHat(s + ds);
        group += (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    return SE3d(group);
}

// ── Constant strain — all methods should give identical results ───────────────

TEST(IntegratorTest, ConstantStrainEulerEqualsExpCosserat) {
    TangentVector strain;
    strain << 0.1, 0.0, 0.2,  // angular
        0.0, 0.0, 0.0;        // linear (pure bending)
    double ds = 0.05;

    SE3d g0 = SE3d::Identity();
    SE3d g_euler = Integrator::integrateEuler(g0, constantField(strain), 0.0, ds);
    SE3d g_exp = g0.compose(expCosserat(strain, ds));

    EXPECT_NEAR(poseError(g_exp, g_euler), 0.0, 1e-14);
}

TEST(IntegratorTest, ConstantStrainAllMethodsAgree) {
    TangentVector strain;
    strain << 0.2, 0.1, 0.05,  // angular
        0.01, 0.0, 0.0;        // linear
    double ds = 0.1;

    SE3d g0 = SE3d::Identity();
    SE3d g_euler = Integrator::integrateEuler(g0, constantField(strain), 0.0, ds);
    SE3d g_mid = Integrator::integrateMidpoint(g0, constantField(strain), 0.0, ds);
    SE3d g_rkmk4 = Integrator::integrateRKMK4(g0, constantField(strain), 0.0, ds);

    // For constant strain [k1,k4]=0, commutator vanishes → all three agree
    EXPECT_NEAR(poseError(g_euler, g_mid), 0.0, 1e-14);
    EXPECT_NEAR(poseError(g_euler, g_rkmk4), 0.0, 1e-14);
}

// ── Order verification — varying strain ──────────────────────────────────────
//
// Strategy: compare coarse single-step solutions with an independent
// classical matrix RK4 reference. The error ratio between step sizes h and 2h
// should be ~2^(p+1) for the local error of a p-th order method.

class IntegratorOrderTest : public ::testing::Test {
   protected:
    // Linearly varying strain over [0, h]
    TangentVector xi0, dxi;
    static constexpr int referenceStepCount = 2000;

    void SetUp() override {
        xi0 << 0.3, 0.1, 0.05,  // angular strain at s=0
            0.02, 0.0, 0.01;    // linear strain at s=0
        dxi << 0.2, -0.1, 0.1,  // variation per unit length
            0.01, 0.02, 0.0;
    }

    SE3d reference(double h) {
        return matrixRK4Reference(SE3d::Identity(), linearField(xi0, dxi), 0.0, h,
                                  referenceStepCount);
    }

    // Single-step error for a given method and step size h
    double singleStepError(Integrator::Method method, double h) {
        SE3d g_ref = reference(h);
        SE3d g_approx =
            Integrator::integrate(SE3d::Identity(), linearField(xi0, dxi), 0.0, h, 1, method);
        return poseError(g_ref, g_approx);
    }
};

TEST_F(IntegratorOrderTest, EulerIsOrder1) {
    double h1 = 0.04, h2 = 0.02;
    double e1 = singleStepError(Integrator::Method::Euler, h1);
    double e2 = singleStepError(Integrator::Method::Euler, h2);
    double observed_order = std::log(e1 / e2) / std::log(h1 / h2);
    // singleStepError is the LOCAL error of one step: O(h^(p+1)) for a method of order p, so Euler
    // (p = 1) shows ~2 (the previous bounds, 0.7 .. 2.0, excluded the expected value 2.0003).
    EXPECT_GT(observed_order, 1.7);
    EXPECT_LT(observed_order, 2.5);
}

TEST_F(IntegratorOrderTest, MidpointIsOrder2) {
    double h1 = 0.08, h2 = 0.04;
    double e1 = singleStepError(Integrator::Method::Midpoint, h1);
    double e2 = singleStepError(Integrator::Method::Midpoint, h2);
    double observed_order = std::log(e1 / e2) / std::log(h1 / h2);
    // local error of an order-2 method: ~h^3
    EXPECT_GT(observed_order, 2.7);
    EXPECT_LT(observed_order, 3.5);
}

TEST_F(IntegratorOrderTest, RKMK4IsOrder4) {
    double h1 = 0.1, h2 = 0.05;
    double e1 = singleStepError(Integrator::Method::RKMK4, h1);
    double e2 = singleStepError(Integrator::Method::RKMK4, h2);
    double observed_order = std::log(e1 / e2) / std::log(h1 / h2);
    // Local error of an order-4 method: ~h^5.
    EXPECT_GT(observed_order, 4.5) << e1 << " " << e2;
    EXPECT_LT(observed_order, 5.5) << e1 << " " << e2;
}

TEST_F(IntegratorOrderTest, RKMK4MoreAccurateThanEuler) {
    // At a fixed step, RKMK4 must be strictly more accurate than Euler
    double h = 0.1;
    double err_euler = singleStepError(Integrator::Method::Euler, h);
    double err_rkmk4 = singleStepError(Integrator::Method::RKMK4, h);
    EXPECT_LT(err_rkmk4, err_euler);
}

// ── integrate() chains multiple steps ────────────────────────────────────────

TEST(IntegratorTest, MultiStepEquivalentToChainedSingleSteps) {
    TangentVector strain;
    strain << 0.1, 0.05, 0.0, 0.0, 0.0, 0.0;
    double L = 0.5;
    int N = 5;

    auto field = constantField(strain);
    SE3d g0 = SE3d::Identity();

    SE3d g_multi = Integrator::integrate(g0, field, 0.0, L, N, Integrator::Method::RKMK4);

    // Chain manually
    SE3d g_manual = g0;
    double ds = L / N;
    for (int i = 0; i < N; ++i) g_manual = Integrator::integrateRKMK4(g_manual, field, i * ds, ds);

    EXPECT_NEAR(poseError(g_multi, g_manual), 0.0, 1e-13);
}

// ── integratePath() ───────────────────────────────────────────────────────────

TEST(IntegratorTest, IntegratePathSize) {
    TangentVector strain;
    strain << 0.1, 0.0, 0.0, 0.0, 0.0, 0.0;
    int N = 10;

    auto path = Integrator::integratePath(SE3d::Identity(), constantField(strain), 0.0, 1.0, N,
                                          Integrator::Method::RKMK4);

    EXPECT_EQ(static_cast<int>(path.size()), N + 1);
    EXPECT_TRUE(path.front().isApprox(SE3d::Identity()));
}

TEST(IntegratorTest, IntegratePathFinalMatchesIntegrate) {
    TangentVector strain;
    strain << 0.05, 0.1, 0.0, 0.0, 0.0, 0.01;
    int N = 8;
    double L = 0.4;

    auto field = constantField(strain);
    SE3d g_final =
        Integrator::integrate(SE3d::Identity(), field, 0.0, L, N, Integrator::Method::RKMK4);

    auto path =
        Integrator::integratePath(SE3d::Identity(), field, 0.0, L, N, Integrator::Method::RKMK4);

    EXPECT_NEAR(poseError(g_final, path.back()), 0.0, 1e-14);
}

// ── Pure rotation — known analytical solution ─────────────────────────────────

TEST(IntegratorTest, PureConstantTorsionAnalyticalSolution) {
    // Constant torsion phi_x = kappa, no other strain
    // g(s) = (Rx(kappa*s), 0)  — rotation around X by kappa*s
    double kappa = 0.5;  // rad/m
    double L = 0.4;      // m

    TangentVector strain = TangentVector::Zero();
    strain[0] = kappa;  // phi_x = torsion

    SE3d g_rkmk4 = Integrator::integrate(SE3d::Identity(), constantField(strain), 0.0, L, 1,
                                         Integrator::Method::RKMK4);

    // Analytical: rotation Rx(kappa*L) and, since the strain is a deviation from the unit
    // tangential stretch (rho_x = 0 means the rod advances by L along its tangent, see
    // STRAIN_CONVENTION.md), a translation (L, 0, 0) along the rotation axis. The previous
    // expectation had no translation, hence the 0.4 = L pose error.
    Eigen::AngleAxisd rot(kappa * L, Eigen::Vector3d::UnitX());
    SE3d g_analytic(SO3<double>(rot.toRotationMatrix()), Eigen::Vector3d(L, 0.0, 0.0));

    EXPECT_NEAR(poseError(g_analytic, g_rkmk4), 0.0, 1e-12);
}

// ── Backward compatibility ────────────────────────────────────────────────────

TEST(IntegratorTest, EulerMatchesExpCosseratWithNonzeroLinearStrain) {
    // Elongation along X
    TangentVector strain;
    strain << 0.0, 0.0, 0.0, 0.05, 0.0, 0.0;  // rho_x = elongation deviation
    double ds = 0.1;

    SE3d g0 = SE3d::Identity();
    SE3d g_euler = Integrator::integrateEuler(g0, constantField(strain), 0.0, ds);
    SE3d g_exp = g0.compose(expCosserat(strain, ds));

    EXPECT_NEAR(poseError(g_exp, g_euler), 0.0, 1e-14);
}
