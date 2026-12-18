#include <gtest/gtest.h>
#include <liegroups/BezierSE3.h>
#include <liegroups/SE3.h>

#include <cmath>
#include <vector>

using namespace sofa::component::cosserat::liegroups;

using SE3d = SE3<double>;

TEST(BezierSE3Test, Degree1IsGeodesicInterpolation) {
    SE3d g0 = SE3d::Identity();
    SE3d g1(SO3<double>(Eigen::AngleAxisd(M_PI / 4, Eigen::Vector3d::UnitZ()).toRotationMatrix()),
            Eigen::Vector3d(1.0, 0.0, 0.0));

    BezierSE3d curve({g0, g1});
    EXPECT_EQ(curve.degree(), 1);

    // t=0 → g0, t=1 → g1
    EXPECT_TRUE(curve.evaluate(0.0).isApprox(g0, 1e-10));
    EXPECT_TRUE(curve.evaluate(1.0).isApprox(g1, 1e-10));

    // t=0.5 should be the midpoint along the geodesic
    SE3d mid_expected = g0.compose(SE3d::exp(0.5 * g0.inverse().compose(g1).log()));
    EXPECT_TRUE(curve.evaluate(0.5).isApprox(mid_expected, 1e-10));
}

TEST(BezierSE3Test, EndpointsReachedForHigherDegree) {
    // Cubic Bézier: endpoints are always the first and last control poses
    std::vector<SE3d> ctrl(4);
    ctrl[0] = SE3d::Identity();
    ctrl[1] = SE3d(SO3<double>(Eigen::Matrix3d::Identity()), Eigen::Vector3d(0.5, 0.0, 0.0));
    ctrl[2] = SE3d(SO3<double>(Eigen::Matrix3d::Identity()), Eigen::Vector3d(0.5, 0.5, 0.0));
    ctrl[3] =
        SE3d(SO3<double>(Eigen::AngleAxisd(M_PI / 2, Eigen::Vector3d::UnitZ()).toRotationMatrix()),
             Eigen::Vector3d(1.0, 1.0, 0.0));

    BezierSE3d curve(ctrl);
    EXPECT_EQ(curve.degree(), 3);
    EXPECT_TRUE(curve.evaluate(0.0).isApprox(ctrl[0], 1e-10));
    EXPECT_TRUE(curve.evaluate(1.0).isApprox(ctrl[3], 1e-10));
}

TEST(BezierSE3Test, SampleCountCorrect) {
    BezierSE3d curve({SE3d::Identity(), SE3d::Identity()});
    auto samples = curve.sample(10);
    EXPECT_EQ(static_cast<int>(samples.size()), 11);
}

TEST(BezierSE3Test, TooFewControlPosesThrows) {
    EXPECT_THROW(BezierSE3d({SE3d::Identity()}), std::invalid_argument);
}

TEST(BezierSE3Test, SplitReconstructsCurve) {
    // After splitting at t=0.5, evaluating each sub-curve at its own endpoints
    // should reproduce curve(0), curve(0.5), curve(1).
    std::vector<SE3d> ctrl = {
        SE3d::Identity(),
        SE3d(SO3<double>(Eigen::Matrix3d::Identity()), Eigen::Vector3d(1.0, 0.0, 0.0)),
        SE3d(SO3<double>(Eigen::AngleAxisd(M_PI / 3, Eigen::Vector3d::UnitY()).toRotationMatrix()),
             Eigen::Vector3d(1.0, 1.0, 0.0))};
    BezierSE3d curve(ctrl);

    auto [left, right] = curve.split(0.5);

    EXPECT_TRUE(left.evaluate(0.0).isApprox(curve.evaluate(0.0), 1e-10));
    EXPECT_TRUE(left.evaluate(1.0).isApprox(curve.evaluate(0.5), 1e-10));
    EXPECT_TRUE(right.evaluate(0.0).isApprox(curve.evaluate(0.5), 1e-10));
    EXPECT_TRUE(right.evaluate(1.0).isApprox(curve.evaluate(1.0), 1e-10));
}

TEST(BezierSE3Test, PiecewiseCubicPathInterpolatesEndpoints) {
    std::vector<SE3d> waypoints = {
        SE3d::Identity(),
        SE3d(SO3<double>(Eigen::Matrix3d::Identity()), Eigen::Vector3d(0.5, 0.0, 0.0)),
        SE3d(SO3<double>(Eigen::AngleAxisd(M_PI / 4, Eigen::Vector3d::UnitZ()).toRotationMatrix()),
             Eigen::Vector3d(1.0, 0.5, 0.0))};

    auto segments = makePiecewiseCubicPath<double>(waypoints);
    ASSERT_EQ(static_cast<int>(segments.size()), 2);

    // Each segment's endpoints match consecutive waypoints
    for (int i = 0; i < 2; ++i) {
        EXPECT_TRUE(segments[i].evaluate(0.0).isApprox(waypoints[i], 1e-10));
        EXPECT_TRUE(segments[i].evaluate(1.0).isApprox(waypoints[i + 1], 1e-10));
    }
}

TEST(BezierSE3Test, ArcLengthPositive) {
    BezierSE3d curve({SE3d::Identity(), SE3d(SO3<double>(Eigen::Matrix3d::Identity()),
                                             Eigen::Vector3d(1.0, 0.0, 0.0))});
    double L = curve.arcLength(100);
    EXPECT_GT(L, 0.0);
}
