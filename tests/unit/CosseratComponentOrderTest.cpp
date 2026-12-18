// Cosserat-specific checks for the [phi ; rho] strain layout and its unit-stretch convention.
// References: direct SE3 exponentials, long-double matrix exponentials and finite differences.

#include <gtest/gtest.h>
#include <Cosserat/utils/strain.h>
#include <liegroups/CosseratBodyJacobian.h>
#include <liegroups/SE3.h>
#include <liegroups/Twist.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

#include "LieGroupReference.h"

using namespace sofa::component::cosserat::liegroups;
using sofa::component::cosserat::utils::expCosserat;

namespace {

using V3 = Eigen::Vector3d;
using V6 = Eigen::Matrix<double, 6, 1>;
using M6 = Eigen::Matrix<double, 6, 6>;

std::mt19937 rng(7);
V6 rnd6(double s) {
    std::normal_distribution<double> n(0, 1);
    V6 v;
    for (int i = 0; i < 6; i++) v[i] = s * n(rng);
    return v;
}

M6 smallAd(const V6& x) {  // [[phi^ 0],[rho^ phi^]]
    M6 a = M6::Zero();
    a.block<3, 3>(0, 0) = SO3d::hat(x.head<3>());
    a.block<3, 3>(3, 3) = SO3d::hat(x.head<3>());
    a.block<3, 3>(3, 0) = SO3d::hat(x.tail<3>());
    return a;
}

// Tangent-exp matrix L * Jl(L xi) = int_0^L exp(s ad_xi) ds for the FULL generator xi.
M6 tangExp(double L, const V6& xi) {
    const M6 ad = smallAd(xi);
    const double th = xi.head<3>().norm();
    const M6 I = M6::Identity();
    if (th < 1e-9) return L * I + 0.5 * L * L * ad;
    const double Lt = L * th, c = std::cos(Lt), s = std::sin(Lt), t2 = th * th, t3 = t2 * th,
                 t4 = t2 * t2, t5 = t4 * th;
    const double a1 = (4 - 4 * c - Lt * s) / (2 * t2), a2 = (4 * Lt + Lt * c - 5 * s) / (2 * t3);
    const double a3 = (2 - 2 * c - Lt * s) / (2 * t4), a4 = (2 * Lt + Lt * c - 3 * s) / (2 * t5);
    const M6 ad2 = ad * ad;
    return L * I + a1 * ad + a2 * ad2 + a3 * ad2 * ad + a4 * ad2 * ad2;
}

}  // namespace

TEST(CosseratComponentOrderTest, ExpCosseratIsExpOfStrainPlusReferenceE1) {
    for (int i = 0; i < 50; i++) {
        const V6 Xi = rnd6(1.5);
        const double L = 0.05 + 0.3 * std::abs(rnd6(1)[0]);
        V6 tot = Xi;
        tot[3] += 1.0;  // reference elongation along x lives in rho_x (index 3)
        EXPECT_LT((expCosserat(Xi, L).matrix() - SE3d::exp(L * tot).matrix()).norm(), 1e-12);
    }
}

TEST(CosseratComponentOrderTest, ExpCosseratSemanticOfEachStrainComponent) {
    // Xi = {torsion, bending_y, bending_z, elongation, shear_y, shear_z}
    const double L = 0.2;
    auto pose = [&](int idx, double v) {
        V6 Xi = V6::Zero();
        Xi[idx] = v;
        return expCosserat(Xi, L);
    };
    EXPECT_LT((pose(0, 2.0).rotation().log() - V3(0.4, 0, 0)).norm(), 1e-12);  // torsion: about x
    EXPECT_LT((pose(1, 2.0).rotation().log() - V3(0, 0.4, 0)).norm(), 1e-12);  // bending_y: about y
    EXPECT_LT((pose(2, 2.0).rotation().log() - V3(0, 0, 0.4)).norm(), 1e-12);  // bending_z: about z
    EXPECT_LT((pose(3, 0.5).translation() - V3(0.3, 0, 0)).norm(),
              1e-12);  // elongation: (1+e) L along x
    EXPECT_LT((pose(4, 0.5).translation() - V3(0.2, 0.1, 0)).norm(), 1e-12);  // shear_y
    EXPECT_LT((pose(5, 0.5).translation() - V3(0.2, 0, 0.1)).norm(), 1e-12);  // shear_z
    // bending_z curves towards +y, bending_y towards -z (right-handed rotation of the x tangent)
    EXPECT_GT(pose(2, 2.0).translation().y(), 0);
    EXPECT_LT(pose(1, 2.0).translation().z(), 0);
}

TEST(CosseratComponentOrderTest, BodyJacobianForwardMatchesFiniteDifference) {
    const int N = 4;
    const double L = 0.25;
    std::vector<V6> xi(N);
    for (auto& x : xi) x = rnd6(0.8);
    auto tip = [&](const std::vector<V6>& X) {
        SE3d g;
        for (int k = 0; k < N; k++) g = g * expCosserat(X[k], L);
        return g;
    };
    CosseratBodyJacobian<double> J(N);
    for (int k = 0; k < N; k++) {
        V6 full = xi[k];
        full[3] += 1.0;
        J.pushSection(expCosserat(xi[k], L), tangExp(L, full));
    }
    for (int dir = 0; dir < 6; dir++) {
        for (int sec = 0; sec < N; sec++) {
            std::vector<Twistd> rates(N, Twistd::Zero());
            rates[sec].data()[dir] = 1.0;
            const V6 pred = J.applyForward(rates).back().data();
            const double h = 1e-6;
            auto Xp = xi, Xm = xi;
            Xp[sec][dir] += h;
            Xm[sec][dir] -= h;
            const V6 fd = (tip(Xm).inverse() * tip(Xp)).log() / (2 * h);
            EXPECT_LT((pred - fd).norm(), 1e-7) << "dir=" << dir << " sec=" << sec;
        }
    }
}

TEST(CosseratStrainNumericsTest, ExpCosseratIsExpOfTheStrainPlusUnitStretch) {
    // The reference configuration has unit tangential stretch. Check the free function against
    // an independent long-double matrix exponential, including the small-curvature regime.
    std::mt19937_64 referenceRng(38);
    for (double kappa : {1e-17, 1e-15, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.5, 2.0, 5.0}) {
        for (double L : {0.01, 0.3, 1.0}) {
            const V6 strain = liegroup_ref::randomSE3Tangent(referenceRng, kappa, 0.5);
            V6 effective = strain;
            effective[3] += 1.0;
            const liegroup_ref::MatL<4> T = liegroup_ref::expm<4>(
                liegroup_ref::hatSE3((effective * L).cast<liegroup_ref::LD>()));
            const double tol = 4e-15 * std::max(1.0, (effective * L).norm());
            EXPECT_LT(liegroup_ref::maxAbsDiff(expCosserat(strain, L).matrix(), T), tol)
                << "kappa " << kappa << " L " << L;
        }
    }
}
