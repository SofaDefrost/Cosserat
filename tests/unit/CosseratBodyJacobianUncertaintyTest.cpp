#include <gtest/gtest.h>
#include <Cosserat/utils/CosseratUncertaintyPropagator.h>
#include <Cosserat/utils/GaussianOnManifold.h>
#include <Cosserat/utils/strain.h>
#include <liegroups/CosseratBodyJacobian.h>
#include <liegroups/SE3.h>
#include <liegroups/Twist.h>
#include <liegroups/Wrench.h>

#include <cmath>

using namespace sofa::component::cosserat::liegroups;
using sofa::component::cosserat::utils::expCosserat;

using SE3d = SE3<double>;
using Twistd = Twist<double>;
using Wrenchd = Wrench<double>;
using Jacobian = CosseratBodyJacobian<double>;
using Propagator = CosseratUncertaintyPropagator<double>;
using GaussianSE3 = GaussianOnManifold<SE3d>;

// ─────────────────────────────────────────────────────────────────────────────
//  Helpers
// ─────────────────────────────────────────────────────────────────────────────

// ─────────────────────────────────────────────────────────────────────────────
//  CosseratBodyJacobian tests
// ─────────────────────────────────────────────────────────────────────────────

TEST(CosseratBodyJacobianTest, SingleStraightSection) {
    // Straight rod: strain = 0, local transform = Identity
    Eigen::Matrix<double, 6, 1> strain = Eigen::Matrix<double, 6, 1>::Zero();
    double L = 0.1;
    SE3d g = expCosserat(strain, L);
    Eigen::Matrix<double, 6, 6> J_loc = Eigen::Matrix<double, 6, 6>::Identity() * L;

    Jacobian J(1);
    J.pushSection(g, J_loc);

    EXPECT_EQ(J.size(), 1);
}

TEST(CosseratBodyJacobianTest, ForwardPassIdentityrod) {
    // Straight rod with N sections, zero strain
    int N = 3;
    double L = 0.1;
    Eigen::Matrix<double, 6, 1> strain = Eigen::Matrix<double, 6, 1>::Zero();

    Jacobian J(N);
    for (int k = 0; k < N; ++k) {
        SE3d g = expCosserat(strain, L);
        Eigen::Matrix<double, 6, 6> J_loc = Eigen::Matrix<double, 6, 6>::Identity() * L;
        J.pushSection(g, J_loc);
    }

    std::vector<Twistd> strain_rates(N, Twistd::Zero());
    auto twists = J.applyForward(strain_rates, Twistd::Zero());

    ASSERT_EQ(static_cast<int>(twists.size()), N + 1);
    for (const auto& xi : twists) EXPECT_TRUE(xi.isZero(1e-12));
}

TEST(CosseratBodyJacobianTest, ForwardPassWrongSizeThrows) {
    Jacobian J(2);
    SE3d g = SE3d::Identity();
    Eigen::Matrix<double, 6, 6> J_loc = Eigen::Matrix<double, 6, 6>::Identity();
    J.pushSection(g, J_loc);
    J.pushSection(g, J_loc);

    std::vector<Twistd> wrong_size(1, Twistd::Zero());  // wrong: should be 2
    EXPECT_THROW(J.applyForward(wrong_size), std::invalid_argument);
}

TEST(CosseratBodyJacobianTest, TransposeWrongSizeThrows) {
    Jacobian J(2);
    SE3d g = SE3d::Identity();
    Eigen::Matrix<double, 6, 6> J_loc = Eigen::Matrix<double, 6, 6>::Identity();
    J.pushSection(g, J_loc);
    J.pushSection(g, J_loc);

    std::vector<Wrenchd> wrong_size(2, Wrenchd::Zero());  // wrong: should be 3
    Wrenchd base_out;
    EXPECT_THROW(J.applyTranspose(wrong_size, base_out), std::invalid_argument);
}

TEST(CosseratBodyJacobianTest, VirtualPowerDualityForwardTranspose) {
    // Key property: <J * xi_dot, w> = <xi_dot, J^T * w>
    int N = 3;
    double L = 0.05;
    Eigen::Matrix<double, 6, 1> strain;
    strain << 0.1, 0.05, 0.0, 0.02, 0.0, 0.0;

    Jacobian J(N);
    for (int k = 0; k < N; ++k) {
        SE3d g = expCosserat(strain, L);
        Eigen::Matrix<double, 6, 6> J_loc = Eigen::Matrix<double, 6, 6>::Identity() * L;
        J.pushSection(g, J_loc);
    }

    // Random strain rates and wrenches
    std::vector<Twistd> xi_dot(N);
    for (int k = 0; k < N; ++k) xi_dot[k] = Twistd(Eigen::Matrix<double, 6, 1>::Random());

    std::vector<Wrenchd> wrenches(N + 1);
    for (int k = 0; k <= N; ++k) wrenches[k] = Wrenchd(Eigen::Matrix<double, 6, 1>::Random());

    // Forward: twists
    auto twists = J.applyForward(xi_dot, Twistd::Zero());

    // Transpose: strain forces
    Wrenchd base_w;
    auto q = J.applyTranspose(wrenches, base_w);

    // Virtual power from the forward side: sum_k <w_k, eta_k>
    double power_fwd = 0.0;
    for (int k = 0; k <= N; ++k) power_fwd += wrenches[k].dot(twists[k]);

    // Virtual power from the transpose side: sum_k <q_k, xi_dot_k>
    double power_T = base_w.dot(Twistd::Zero());  // base strain rate = 0
    for (int k = 0; k < N; ++k) power_T += q[k].dot(xi_dot[k]);

    EXPECT_NEAR(power_fwd, power_T, 1e-10);
}

TEST(CosseratBodyJacobianTest, ExplicitJacobianBlockTriangular) {
    // For a rod with N sections, J_body(k) must have zeros in columns > k
    int N = 3;
    double L = 0.1;
    Eigen::Matrix<double, 6, 1> strain;
    strain << 0.1, 0.0, 0.05, 0.01, 0.0, 0.0;

    Jacobian J(N);
    for (int k = 0; k < N; ++k) {
        SE3d g = expCosserat(strain, L);
        Eigen::Matrix<double, 6, 6> J_loc = Eigen::Matrix<double, 6, 6>::Identity() * L;
        J.pushSection(g, J_loc);
    }

    for (int k = 0; k < N; ++k) {
        Eigen::MatrixXd Jk = J.getJacobianAtSection(k);
        ASSERT_EQ(Jk.rows(), 6);
        ASSERT_EQ(Jk.cols(), 6 * N);

        // Columns after block k must be zero
        for (int j = k + 1; j < N; ++j)
            EXPECT_NEAR(Jk.block(0, j * 6, 6, 6).norm(), 0.0, 1e-14)
                << "Non-zero at section k=" << k << " col block j=" << j;
    }
}

TEST(CosseratBodyJacobianTest, OutOfRangeJacobianThrows) {
    Jacobian J(1);
    J.pushSection(SE3d::Identity(), Eigen::Matrix<double, 6, 6>::Identity());
    EXPECT_THROW(J.getJacobianAtSection(-1), std::out_of_range);
    EXPECT_THROW(J.getJacobianAtSection(1), std::out_of_range);
}

// ─────────────────────────────────────────────────────────────────────────────
//  CosseratUncertaintyPropagator tests
// ─────────────────────────────────────────────────────────────────────────────

TEST(CosseratUncertaintyPropagatorTest, ZeroNoiseStraightRod) {
    // Zero NET strain + zero noise → identity propagation, covariance unchanged.
    // The strain is a deviation from the unit tangential stretch (rho_x = 0 advances the frame by
    // `length` along x, so Ad_g != I); rho_x = -1 cancels it. With the previous all-zero strain the
    // step is a pure translation of 0.1 and Ad [t]x R mixes the covariance blocks.
    Propagator::Section sec;
    sec.strain = Eigen::Matrix<double, 6, 1>::Zero();
    sec.strain[3] = -1.0;
    sec.length = 0.1;
    sec.strain_cov = Eigen::Matrix<double, 6, 6>::Zero();

    Eigen::Matrix<double, 6, 6> Sigma0 = Eigen::Matrix<double, 6, 6>::Identity();
    GaussianSE3 prior(SE3d::Identity(), Sigma0);
    GaussianSE3 post = Propagator::propagateStep(prior, sec);

    // Mean should be identity (zero strain step)
    EXPECT_TRUE(post.getMean().isApprox(expCosserat(sec.strain, sec.length)));
    // Covariance should remain Identity (no noise, Ad_{I} = I)
    EXPECT_TRUE(post.getCovariance().isApprox(Sigma0, 1e-12));
}

TEST(CosseratUncertaintyPropagatorTest, NoisePropagatesForward) {
    // Non-zero strain noise must increase uncertainty
    Propagator::Section sec;
    sec.strain = Eigen::Matrix<double, 6, 1>::Zero();
    sec.length = 0.1;
    sec.strain_cov = 0.01 * Eigen::Matrix<double, 6, 6>::Identity();

    GaussianSE3 prior(SE3d::Identity(), Eigen::Matrix<double, 6, 6>::Zero());
    GaussianSE3 post = Propagator::propagateStep(prior, sec);

    // Covariance must be positive definite (all eigenvalues > 0)
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 6, 6>> eig(post.getCovariance());
    EXPECT_GT(eig.eigenvalues().minCoeff(), 0.0);
}

TEST(CosseratUncertaintyPropagatorTest, PropagateAlongRodSize) {
    int N = 5;
    std::vector<Propagator::Section> sections(N);
    for (auto& sec : sections) {
        sec.strain = Eigen::Matrix<double, 6, 1>::Zero();
        sec.length = 0.1;
        sec.strain_cov = 0.001 * Eigen::Matrix<double, 6, 6>::Identity();
    }

    GaussianSE3 base(SE3d::Identity(), Eigen::Matrix<double, 6, 6>::Zero());
    auto results = Propagator::propagateAlongRod(base, sections);

    ASSERT_EQ(static_cast<int>(results.size()), N + 1);
}

TEST(CosseratUncertaintyPropagatorTest, CovarianceMonotonicallyIncreases) {
    // Constant noise at each step → trace of covariance must increase
    int N = 5;
    std::vector<Propagator::Section> sections(N);
    for (auto& sec : sections) {
        sec.strain = Eigen::Matrix<double, 6, 1>::Zero();
        sec.length = 0.05;
        sec.strain_cov = 0.001 * Eigen::Matrix<double, 6, 6>::Identity();
    }

    GaussianSE3 base(SE3d::Identity(), Eigen::Matrix<double, 6, 6>::Zero());
    auto results = Propagator::propagateAlongRod(base, sections);

    double prev_trace = results[0].getCovariance().trace();
    for (int k = 1; k <= N; ++k) {
        double cur_trace = results[k].getCovariance().trace();
        EXPECT_GT(cur_trace, prev_trace - 1e-12);
        prev_trace = cur_trace;
    }
}

TEST(CosseratUncertaintyPropagatorTest, ConfidenceRadiiPositive) {
    Propagator::Section sec;
    sec.strain = Eigen::Matrix<double, 6, 1>::Zero();
    sec.length = 0.1;
    sec.strain_cov = 0.01 * Eigen::Matrix<double, 6, 6>::Identity();

    GaussianSE3 prior(SE3d::Identity(), Eigen::Matrix<double, 6, 6>::Zero());
    GaussianSE3 post = Propagator::propagateStep(prior, sec);

    auto radii = Propagator::tipConfidenceRadii(post);
    EXPECT_GT(radii.minCoeff(), 0.0);
}
