/******************************************************************************
 * Cosserat Plugin — Rayleigh stiffness damping of BeamHookeLawForceField    *
 *                                                                            *
 * With MechanicalParams factors (m, b, k), the stiffness part of the system  *
 * matrix of a force field with rayleighStiffness r is (k + b*r) * df/dx.     *
 * The assembled matrix and the matrix-free product (addDForce) must agree.   *
 *                                                                            *
 * Two assembly paths exist:                                                  *
 *   - MatrixLinearSystem (current direct solvers): buildStiffnessMatrix,     *
 *     which reaches addKToMatrix with b = 0 and applies (k + b*r) itself;    *
 *   - addMBKToMatrix (MechanicalOperations::addMBK_ToMatrix, deprecated):    *
 *     addKToMatrix receives the real factors and applies Rayleigh itself.    *
 ******************************************************************************/

#include <Cosserat/forcefield/standard/BeamHookeLawForceField.h>
#include <gtest/gtest.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/behavior/BaseMatrixLinearSystem.h>
#include <sofa/core/behavior/DefaultMultiMatrixAccessor.h>
#include <sofa/core/behavior/LinearSolver.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/linearalgebra/FullMatrix.h>
#include <sofa/simpleapi/SimpleApi.h>
#include <sofa/simulation/MechanicalOperations.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/testing/BaseTest.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

using sofa::core::MatricesFactors;
using sofa::core::MechanicalParams;
using sofa::defaulttype::Vec3Types;
using sofa::defaulttype::Vec6Types;
using Dense = std::vector<std::vector<double>>;

constexpr unsigned int SECTIONS = 3;
constexpr double DT = 0.01;
constexpr double RAYLEIGH = 0.1;
constexpr double TOTAL_MASS = 0.003;

// Factors of the velocity-based implicit Euler scheme (impulseBased = false, no damping on the
// scheme itself).
constexpr double M_FACTOR = 1.0 / DT;
constexpr double B_FACTOR = -1.0;
constexpr double K_FACTOR = -DT;

Dense zeros(const std::size_t n) { return Dense(n, std::vector<double>(n, 0.0)); }

double maxAbsDifference(const Dense& a, const Dense& b) {
    double result = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
        for (std::size_t j = 0; j < a.size(); ++j)
            result = std::max(result, std::abs(a[i][j] - b[i][j]));
    return result;
}

double maxAbs(const Dense& a) { return maxAbsDifference(a, zeros(a.size())); }

double minDiagonal(const Dense& a) {
    double result = a[0][0];
    for (std::size_t i = 1; i < a.size(); ++i) result = std::min(result, a[i][i]);
    return result;
}

std::string repeat(const std::string& value, const unsigned int count) {
    std::string result;
    for (unsigned int i = 0; i < count; ++i) result += value + " ";
    return result;
}

class BeamHookeLawForceFieldRayleighTest : public sofa::testing::BaseTest {
   public:
    sofa::simulation::Node::SPtr root;
    sofa::simulation::Node::SPtr beam;

    void doTearDown() override { reset(); }

    void reset() {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
        beam.reset();
    }

    /// One strain state of SECTIONS sections, off its rest strain, with a damped Hooke law.
    /// linearSolver is "" (no solver, no mass), "SparseLDLSolver" or "CGLinearSolver".
    void createScene(const std::string& templateName, const double rayleigh,
                     const std::string& linearSolver = "") {
        using namespace sofa::simpleapi;
        reset();
        const unsigned int dofsPerSection = templateName == "Vec3d" ? 3 : 6;

        root = createRootNode(sofa::simulation::MainSimulation::getSimulation(), "root");
        root->setDt(DT);
        root->setGravity({0, 0, 0});
        for (const auto* plugin :
             {"Sofa.Component.AnimationLoop", "Sofa.Component.StateContainer",
              "Sofa.Component.Mass", "Sofa.Component.IntegrationScheme.Backward",
              "Sofa.Component.LinearSolver.Direct", "Sofa.Component.LinearSolver.Iterative",
              "Cosserat"})
            importPlugin(plugin);
        createObject(root, "DefaultAnimationLoop");

        beam = createChild(root, "beam");
        if (!linearSolver.empty()) {
            createObject(beam, "EulerImplicitIntegrationScheme",
                         {{"rayleighStiffness", "0"}, {"rayleighMass", "0"}});
            if (linearSolver == "SparseLDLSolver")
                createObject(beam, linearSolver, {{"template", "CompressedRowSparseMatrixd"}});
            else
                createObject(
                    beam, linearSolver,
                    {{"iterations", "1000"}, {"tolerance", "1e-30"}, {"threshold", "1e-30"}});
        }

        std::string position;
        for (unsigned int i = 0; i < SECTIONS; ++i)
            position += dofsPerSection == 3 ? "0.1 0.5 -0.3 " : "0.1 0.5 -0.3 0.02 0.01 -0.015 ";
        createObject(beam, "MechanicalObject",
                     {{"template", templateName},
                      {"position", position},
                      {"rest_position", repeat("0", SECTIONS * dofsPerSection)}});
        if (!linearSolver.empty())
            createObject(beam, "UniformMass", {{"totalMass", std::to_string(TOTAL_MASS)}});

        createObject(beam, "BeamHookeLawForceField",
                     {{"template", templateName},
                      {"crossSectionShape", "circular"},
                      {"radius", "0.01"},
                      {"youngModuluses", "1e6"},
                      {"poissonRatios", "0.3"},
                      {"length", repeat("0.1", SECTIONS)},
                      {"rayleighStiffness", std::to_string(rayleigh)}});

        sofa::simulation::node::initRoot(root.get());
    }

    static MechanicalParams makeParams(const double m, const double b, const double k) {
        MechanicalParams params(*sofa::core::mechanicalparams::defaultInstance());
        params.setMFactor(m).setBFactor(b).setKFactor(k);
        return params;
    }

    /// Matrix of the force field alone, column by column from addDForce.
    template<class DataTypes>
    Dense matrixFreeForceField(const MechanicalParams& params) {
        auto* forceField =
            beam->get<sofa::component::forcefield::BeamHookeLawForceField<DataTypes>>();
        EXPECT_NE(forceField, nullptr);
        const std::size_t size = DataTypes::Deriv::total_size;
        const std::size_t n = SECTIONS * size;

        // addDForce is only valid after a call to addForce
        typename DataTypes::VecCoord x(SECTIONS);
        sofa::Data<typename DataTypes::VecCoord> dataX;
        sofa::Data<typename DataTypes::VecDeriv> dataV, dataF;
        dataX.setValue(x);
        dataV.setValue(typename DataTypes::VecDeriv(SECTIONS));
        dataF.setValue(typename DataTypes::VecDeriv(SECTIONS));
        forceField->addForce(&params, dataF, dataX, dataV);

        Dense result = zeros(n);
        for (std::size_t j = 0; j < n; ++j) {
            typename DataTypes::VecDeriv dx(SECTIONS);
            dx[j / size][j % size] = 1.0;
            sofa::Data<typename DataTypes::VecDeriv> dataDx, dataDf;
            dataDx.setValue(dx);
            dataDf.setValue(typename DataTypes::VecDeriv(SECTIONS));
            forceField->addDForce(&params, dataDf, dataDx);
            for (std::size_t i = 0; i < n; ++i)
                result[i][j] = dataDf.getValue()[i / size][i % size];
        }
        return result;
    }

    /// Matrix of the force field alone, assembled by addMBKToMatrix -> addKToMatrix.
    template<class DataTypes>
    Dense assembledForceField(const MechanicalParams& params) {
        auto* forceField =
            beam->get<sofa::component::forcefield::BeamHookeLawForceField<DataTypes>>();
        auto* state = beam->get<sofa::core::behavior::MechanicalState<DataTypes>>();
        const std::size_t n = SECTIONS * DataTypes::Deriv::total_size;

        sofa::linearalgebra::FullMatrix<double> matrix;
        matrix.resize(n, n);
        sofa::core::behavior::DefaultMultiMatrixAccessor accessor;
        accessor.addMechanicalState(state);
        accessor.setGlobalMatrix(&matrix);
        static_cast<sofa::core::behavior::BaseForceField*>(forceField)
            ->addMBKToMatrix(&params, &accessor);
        return toDense(matrix, n);
    }

    static Dense toDense(const sofa::linearalgebra::BaseMatrix& matrix, const std::size_t n) {
        Dense result = zeros(n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) result[i][j] = matrix.element(i, j);
        return result;
    }

    /// Whole system matrix (mass + force field), column by column from the matrix-free operator
    /// used by CG.
    Dense matrixFreeSystem() {
        auto* state = beam->get<sofa::core::behavior::MechanicalState<Vec6Types>>();
        const std::size_t n = SECTIONS * 6;
        Dense result = zeros(n);
        const MechanicalParams params = makeParams(M_FACTOR, B_FACTOR, K_FACTOR);
        sofa::simulation::common::MechanicalOperations mop(&params, root.get());
        for (std::size_t j = 0; j < n; ++j) {
            // addMBKdx only resets the mapped states: df has to be cleared here
            Vec6Types::VecDeriv unit(SECTIONS);
            unit[j / 6][j % 6] = 1.0;
            state->write(sofa::core::vec_id::write_access::dx)->setValue(unit);
            state->write(sofa::core::vec_id::write_access::dforce)
                ->setValue(Vec6Types::VecDeriv(SECTIONS));
            mop.addMBKdx(sofa::core::vec_id::write_access::dforce, MatricesFactors::M(M_FACTOR),
                         MatricesFactors::B(B_FACTOR), MatricesFactors::K(K_FACTOR), true, true);
            const auto& df = state->read(sofa::core::vec_id::read_access::dforce)->getValue();
            for (std::size_t i = 0; i < n; ++i) result[i][j] = df[i / 6][i % 6];
        }
        return result;
    }

    static void report(const std::string& title, const Dense& assembled, const Dense& reference) {
        std::cout << std::setprecision(8) << "--- " << title << "\n"
                  << "    index   assembled        matrix-free (addDForce)\n";
        for (std::size_t i = 0; i < 6 && i < assembled.size(); ++i)
            std::cout << "    " << i << "       " << std::setw(15) << assembled[i][i] << "  "
                      << std::setw(15) << reference[i][i] << "\n";
        std::cout << "    max |assembled - matrix-free| = "
                  << maxAbsDifference(assembled, reference) << "   min diagonal: assembled "
                  << minDiagonal(assembled) << ", matrix-free " << minDiagonal(reference)
                  << std::endl;
    }

    template<class DataTypes>
    void checkForceFieldAlone(const std::string& templateName, const double rayleigh) {
        createScene(templateName, rayleigh);
        const MechanicalParams params = makeParams(M_FACTOR, B_FACTOR, K_FACTOR);
        const Dense reference = matrixFreeForceField<DataTypes>(params);
        const Dense assembled = assembledForceField<DataTypes>(params);
        ASSERT_GT(maxAbs(reference), 0.0);
        report(
            templateName + ", force field alone, rayleighStiffness = " + std::to_string(rayleigh),
            assembled, reference);
        EXPECT_LE(maxAbsDifference(assembled, reference), 1e-12 * maxAbs(reference));
    }

    std::vector<double> simulate(const std::string& linearSolver, const double rayleigh,
                                 const unsigned int steps) {
        createScene("Vec6d", rayleigh, linearSolver);
        for (unsigned int i = 0; i < steps; ++i) sofa::simulation::node::animate(root.get(), DT);
        auto* state = beam->get<sofa::core::behavior::MechanicalState<Vec6Types>>();
        const auto& x = state->read(sofa::core::vec_id::read_access::position)->getValue();
        std::vector<double> result;
        for (const auto& section : x)
            for (unsigned int i = 0; i < 6; ++i) result.push_back(section[i]);
        return result;
    }
};

// Control: without damping on the force field the two computations agree.
TEST_F(BeamHookeLawForceFieldRayleighTest, ForceFieldAloneVec6WithoutDamping) {
    checkForceFieldAlone<Vec6Types>("Vec6d", 0.0);
}

// Control: the Vec3 version with damping.
TEST_F(BeamHookeLawForceFieldRayleighTest, ForceFieldAloneVec3WithDamping) {
    checkForceFieldAlone<Vec3Types>("Vec3d", RAYLEIGH);
}

TEST_F(BeamHookeLawForceFieldRayleighTest, ForceFieldAloneVec6WithDamping) {
    checkForceFieldAlone<Vec6Types>("Vec6d", RAYLEIGH);
}

// System matrix built by the direct solver of the current SOFA (MatrixLinearSystem).
TEST_F(BeamHookeLawForceFieldRayleighTest, SystemMatrixOfDirectSolverMatchesMatrixFree) {
    createScene("Vec6d", RAYLEIGH, "SparseLDLSolver");
    auto* solver = beam->get<sofa::core::behavior::LinearSolver>();
    ASSERT_NE(solver, nullptr);

    const MechanicalParams params = makeParams(M_FACTOR, B_FACTOR, K_FACTOR);
    sofa::simulation::common::MechanicalOperations mop(&params, root.get());
    mop.setSystemMBKMatrix(MatricesFactors::M(M_FACTOR), MatricesFactors::B(B_FACTOR),
                           MatricesFactors::K(K_FACTOR), solver);
    auto* system = solver->getLinearSystem();
    ASSERT_NE(system, nullptr);
    ASSERT_NE(system->getSystemBaseMatrix(), nullptr);
    const Dense assembled = toDense(*system->getSystemBaseMatrix(), SECTIONS * 6);
    const Dense reference = matrixFreeSystem();

    report("system matrix, MatrixLinearSystem (buildStiffnessMatrix)", assembled, reference);
    EXPECT_LE(maxAbsDifference(assembled, reference), 1e-12 * maxAbs(reference));
}

// System matrix built through MechanicalOperations::addMBK_ToMatrix (addMBKToMatrix ->
// addKToMatrix).
TEST_F(BeamHookeLawForceFieldRayleighTest, SystemMatrixOfAddMBKToMatrixMatchesMatrixFree) {
    createScene("Vec6d", RAYLEIGH, "CGLinearSolver");
    auto* state = beam->get<sofa::core::behavior::MechanicalState<Vec6Types>>();
    const std::size_t n = SECTIONS * 6;

    sofa::linearalgebra::FullMatrix<double> matrix;
    matrix.resize(n, n);
    sofa::core::behavior::DefaultMultiMatrixAccessor accessor;
    accessor.addMechanicalState(state);
    accessor.setGlobalMatrix(&matrix);
    const MechanicalParams params = makeParams(M_FACTOR, B_FACTOR, K_FACTOR);
    sofa::simulation::common::MechanicalOperations mop(&params, root.get());
    mop.addMBK_ToMatrix(&accessor, M_FACTOR, B_FACTOR, K_FACTOR);

    const Dense assembled = toDense(matrix, n);
    const Dense reference = matrixFreeSystem();

    report("system matrix, addMBK_ToMatrix (addKToMatrix)", assembled, reference);
    EXPECT_LE(maxAbsDifference(assembled, reference), 1e-12 * maxAbs(reference));
}

// Same scene solved with an assembled direct solver and with a matrix-free CG.
TEST_F(BeamHookeLawForceFieldRayleighTest, TimeIntegrationDirectMatchesIterative) {
    constexpr unsigned int STEPS = 50;
    const auto direct = simulate("SparseLDLSolver", RAYLEIGH, STEPS);
    const auto iterative = simulate("CGLinearSolver", RAYLEIGH, STEPS);
    const auto undamped = simulate("SparseLDLSolver", 0.0, STEPS);

    ASSERT_EQ(direct.size(), iterative.size());
    double difference = 0.0, effect = 0.0, magnitude = 0.0;
    std::cout << std::setprecision(10) << "--- strain after " << STEPS
              << " steps, rayleighStiffness = " << RAYLEIGH
              << "\n    index   SparseLDL          CG                 SparseLDL, r = 0\n";
    for (std::size_t i = 0; i < direct.size(); ++i) {
        if (i < 6)
            std::cout << "    " << i << "       " << std::setw(17) << direct[i] << "  "
                      << std::setw(17) << iterative[i] << "  " << std::setw(17) << undamped[i]
                      << "\n";
        difference = std::max(difference, std::abs(direct[i] - iterative[i]));
        effect = std::max(effect, std::abs(direct[i] - undamped[i]));
        magnitude = std::max(magnitude, std::abs(direct[i]));
    }
    std::cout << "    max |direct - CG| = " << difference << "   max |r - (r = 0)| = " << effect
              << std::endl;

    EXPECT_GT(effect, 1e-4);  // the damping is active, so the comparison is meaningful
    EXPECT_LE(difference, 1e-8 * std::max(magnitude, 1.0));
}

}  // namespace
