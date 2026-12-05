#pragma once

// Helpers of the tests of the force fields acting directly on Rigid3 frames, and of their comparison with the
// mapped versions of the same models.

#include <Cosserat/forcefield/standard/BaseCosseratFramesForceField.h>
#include <Cosserat/mapping/SofaLieGroupsUtils.h>

#include <gtest/gtest.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/behavior/BaseMatrixLinearSystem.h>
#include <sofa/core/behavior/DefaultMultiMatrixAccessor.h>
#include <sofa/core/behavior/LinearSolver.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/linearalgebra/FullMatrix.h>
#include <sofa/simpleapi/SimpleApi.h>
#include <sofa/simulation/MechanicalOperations.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/testing/BaseTest.h>

#include <Eigen/Dense>

#include <iomanip>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace cosserat_frames_test
{

using sofa::core::MatricesFactors;
using sofa::core::MechanicalParams;
using sofa::defaulttype::Rigid3Types;
using Cosserat::mapping::SE3Lie;
using VecCoord = Rigid3Types::VecCoord;
using VecDeriv = Rigid3Types::VecDeriv;
using Vector6 = Eigen::Matrix<double, 6, 1>;

constexpr double ELEMENT_LENGTH = 0.1;
constexpr double DT = 0.01;

/// Frames of a rod whose element i has the strain (curvature, e_x + stretch) drawn at random.
inline VecCoord randomRod(unsigned int nbFrames, unsigned int seed, double curvature, double stretch)
{
    std::mt19937 generator(seed);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    VecCoord frames(nbFrames);
    SE3Lie g(Cosserat::mapping::SO3Lie::exp(Eigen::Vector3d(0.3, -0.2, 0.5)), Eigen::Vector3d(0.4, 0.1, -0.3));
    for (unsigned int i = 0; i < nbFrames; ++i)
    {
        Cosserat::mapping::se3ToRigidCoord(g, frames[i]);
        Vector6 strain;
        for (int k = 0; k < 3; ++k)
        {
            strain[k] = curvature * uniform(generator);
            strain[k + 3] = (k == 0 ? 1.0 : 0.0) + stretch * uniform(generator);
        }
        g = g.compose(SE3Lie::exp(ELEMENT_LENGTH * strain));
    }
    return frames;
}

inline VecDeriv randomDerivs(unsigned int size, unsigned int seed, double amplitude)
{
    std::mt19937 generator(seed);
    std::uniform_real_distribution<double> uniform(-amplitude, amplitude);
    VecDeriv result(size);
    for (auto &d : result)
        for (int k = 0; k < 6; ++k)
            d[k] = uniform(generator);
    return result;
}

template <class Container>
std::string text(const Container &values)
{
    std::ostringstream out;
    out << std::setprecision(17);
    for (const auto &value : values)
        out << value << " ";
    return out.str();
}

inline std::string repeat(const std::string &value, std::size_t count)
{
    std::string result;
    for (std::size_t i = 0; i < count; ++i)
        result += value + " ";
    return result;
}

/// Material of every scene.
inline std::map<std::string, std::string> material()
{
    return {{"crossSectionShape", "circular"}, {"radius", "0.01"}, {"youngModulus", "1e7"}, {"poissonRatio", "0.3"}};
}

inline Eigen::MatrixXd toEigen(const sofa::linearalgebra::BaseMatrix &matrix)
{
    Eigen::MatrixXd result(matrix.rowSize(), matrix.colSize());
    for (int i = 0; i < result.rows(); ++i)
        for (int j = 0; j < result.cols(); ++j)
            result(i, j) = matrix.element(i, j);
    return result;
}

struct Scene
{
    sofa::simulation::Node::SPtr root;
    sofa::simulation::Node::SPtr beam;

    ~Scene() { unload(); }
    Scene() = default;
    Scene(const Scene &) = delete;
    Scene &operator=(const Scene &) = delete;

    void unload()
    {
        if (root)
            sofa::simulation::node::unload(root);
        root.reset();
        beam.reset();
    }

    void createRoot()
    {
        using namespace sofa::simpleapi;
        unload();
        root = createRootNode(sofa::simulation::MainSimulation::getSimulation(), "root");
        root->setDt(DT);
        root->setGravity({0, -9.81, 0});
        for (const auto *plugin :
             {"Sofa.Component.AnimationLoop", "Sofa.Component.StateContainer", "Sofa.Component.Mass",
              "Sofa.Component.IntegrationScheme.Backward", "Sofa.Component.LinearSolver.Direct",
              "Sofa.Component.Constraint.Projective", "Cosserat"})
            importPlugin(plugin);
        createObject(root, "DefaultAnimationLoop");
        beam = createChild(root, "beam");
    }

    sofa::core::behavior::MechanicalState<Rigid3Types> *frames() const
    {
        return beam->get<sofa::core::behavior::MechanicalState<Rigid3Types>>();
    }

    VecCoord positions() const { return frames()->read(sofa::core::vec_id::read_access::position)->getValue(); }

    void setPositions(const VecCoord &x) const
    {
        frames()->write(sofa::core::vec_id::write_access::position)->setValue(x);
    }

    void setVelocities(const VecDeriv &v) const
    {
        frames()->write(sofa::core::vec_id::write_access::velocity)->setValue(v);
    }

    /// Positions and velocities written in the frames, sent to the mapped states (a step does not do it first).
    void propagate() const
    {
        MechanicalParams params(*sofa::core::mechanicalparams::defaultInstance());
        sofa::simulation::common::MechanicalOperations mop(&params, root.get());
        mop.propagateXAndV(sofa::core::vec_id::write_access::position, sofa::core::vec_id::write_access::velocity);
    }

    void animate(unsigned int steps) const
    {
        for (unsigned int i = 0; i < steps; ++i)
            sofa::simulation::node::animate(root.get(), DT);
    }

    /// System matrix K = -df/dx (mass factor 0, stiffness factor -1) built by the direct solver of the scene.
    Eigen::MatrixXd systemStiffness() const
    {
        auto *solver = beam->get<sofa::core::behavior::LinearSolver>();
        MechanicalParams params(*sofa::core::mechanicalparams::defaultInstance());
        params.setMFactor(0).setBFactor(0).setKFactor(-1);
        sofa::simulation::common::MechanicalOperations mop(&params, root.get());
        mop.setSystemMBKMatrix(MatricesFactors::M(0), MatricesFactors::B(0), MatricesFactors::K(-1), solver);
        return toEigen(*solver->getLinearSystem()->getSystemBaseMatrix());
    }
};

/// Forces of a force field at x.
inline VecDeriv forces(sofa::component::forcefield::BaseCosseratFramesForceField *forceField, const VecCoord &x)
{
    sofa::Data<VecCoord> dataX;
    sofa::Data<VecDeriv> dataV, dataF;
    dataX.setValue(x);
    dataV.setValue(VecDeriv(x.size()));
    dataF.setValue(VecDeriv(x.size()));
    forceField->addForce(sofa::core::mechanicalparams::defaultInstance(), dataF, dataX, dataV);
    return dataF.getValue();
}

inline double energy(const sofa::component::forcefield::BaseCosseratFramesForceField *forceField, const VecCoord &x)
{
    sofa::Data<VecCoord> dataX;
    dataX.setValue(x);
    return forceField->getPotentialEnergy(sofa::core::mechanicalparams::defaultInstance(), dataX);
}

/// -dE/dx by central differences, with the SOFA update of a Rigid3 (rotation applied in the world frame).
inline Eigen::VectorXd minusEnergyGradient(const sofa::component::forcefield::BaseCosseratFramesForceField *forceField,
                                           const VecCoord &x, double step)
{
    Eigen::VectorXd result(6 * x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        for (int k = 0; k < 6; ++k)
        {
            double values[2];
            for (int side = 0; side < 2; ++side)
            {
                VecCoord moved = x;
                Rigid3Types::Deriv d;
                d[k] = side == 0 ? step : -step;
                moved[i] += d;
                values[side] = energy(forceField, moved);
            }
            result[6 * i + k] = -(values[0] - values[1]) / (2.0 * step);
        }
    }
    return result;
}

inline Eigen::VectorXd flatten(const VecDeriv &v)
{
    Eigen::VectorXd result(6 * v.size());
    for (std::size_t i = 0; i < v.size(); ++i)
        for (int k = 0; k < 6; ++k)
            result[6 * i + k] = v[i][k];
    return result;
}

/// K = -df/dx column by column from addDForce, after addForce at the current linearisation.
inline Eigen::MatrixXd matrixFreeStiffness(sofa::component::forcefield::BaseCosseratFramesForceField *forceField,
                                           unsigned int nbFrames)
{
    MechanicalParams params(*sofa::core::mechanicalparams::defaultInstance());
    params.setMFactor(0).setBFactor(0).setKFactor(-1);
    Eigen::MatrixXd result(6 * nbFrames, 6 * nbFrames);
    for (unsigned int j = 0; j < 6 * nbFrames; ++j)
    {
        VecDeriv dx(nbFrames);
        dx[j / 6][j % 6] = 1.0;
        sofa::Data<VecDeriv> dataDx, dataDf;
        dataDx.setValue(dx);
        dataDf.setValue(VecDeriv(nbFrames));
        forceField->addDForce(&params, dataDf, dataDx);
        result.col(j) = flatten(dataDf.getValue());
    }
    return result;
}

inline double maxPositionDifference(const VecCoord &a, const VecCoord &b)
{
    double result = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        double plus = 0.0, minus = 0.0;
        for (int k = 0; k < 3; ++k)
            result = std::max(result, std::abs(a[i].getCenter()[k] - b[i].getCenter()[k]));
        for (int k = 0; k < 4; ++k)
        {
            plus = std::max(plus, std::abs(a[i].getOrientation()[k] - b[i].getOrientation()[k]));
            minus = std::max(minus, std::abs(a[i].getOrientation()[k] + b[i].getOrientation()[k]));
        }
        result = std::max(result, std::min(plus, minus));
    }
    return result;
}

} // namespace cosserat_frames_test
