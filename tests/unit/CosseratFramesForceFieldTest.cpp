/******************************************************************************
 * Cosserat Plugin — CosseratFramesForceField                                 *
 *                                                                            *
 * Constant-strain rod acting directly on Rigid3 frames. Checked against the  *
 * gradient of its own energy and against the mapped model it replaces:       *
 * Frames2StrainCosseratMapping + BeamHookeLawForceField<Vec6>.               *
 ******************************************************************************/

#include "CosseratFramesTestUtils.h"

#include <Cosserat/forcefield/standard/CosseratFramesForceField.h>

namespace
{

using namespace cosserat_frames_test;
using sofa::component::forcefield::BaseCosseratFramesForceField;

constexpr unsigned int FRAMES = 6;
const std::string YOUNGS = "1e7 2e7 5e6 1e7 3e7";
const std::string POISSONS = "0.3 0.2 0.45 0.0 0.3";

class CosseratFramesForceFieldTest : public sofa::testing::BaseTest
{
public:
    Scene direct;
    Scene mapped;
    bool fixBase = true;

    void doTearDown() override
    {
        direct.unload();
        mapped.unload();
    }

    static std::string restStrain() { return "0 0 0 1 0 0"; }

    BaseCosseratFramesForceField *createDirect(const VecCoord &rest, const std::string &solver = "",
                                               std::map<std::string, std::string> extra = {},
                                               const std::string &elements = "", double rayleigh = 0.0)
    {
        using namespace sofa::simpleapi;
        direct.createRoot();
        addSolver(direct, solver);
        createObject(direct.beam, "MechanicalObject",
                     {{"template", "Rigid3d"}, {"position", text(rest)}, {"rest_position", text(rest)}});
        addMass(direct, solver);
        auto arguments = material();
        arguments["rayleighStiffness"] = std::to_string(rayleigh);
        if (!elements.empty())
            arguments["elements"] = elements;
        for (const auto &[name, value] : extra)
            arguments[name] = value;
        createObject(direct.beam, "CosseratFramesForceField", arguments);
        sofa::simulation::node::initRoot(direct.root.get());
        return direct.beam->get<BaseCosseratFramesForceField>();
    }

    void createMapped(const VecCoord &rest, const std::string &solver, std::map<std::string, std::string> extra = {},
                      double rayleigh = 0.0)
    {
        using namespace sofa::simpleapi;
        mapped.createRoot();
        addSolver(mapped, solver);
        createObject(mapped.beam, "MechanicalObject",
                     {{"name", "frames"}, {"template", "Rigid3d"}, {"position", text(rest)}, {"rest_position", text(rest)}});
        addMass(mapped, solver);

        const std::size_t n = rest.size() - 1;
        auto strain = createChild(mapped.beam, "strain");
        // the rest strain of the mapped model: the mapping applied to the rest frames
        const std::string rest6 = extra.count("restStrain") ? repeat(extra.at("restStrain"), n) : "";
        extra.erase("restStrain");
        createObject(strain, "MechanicalObject",
                     {{"name", "strains"}, {"template", "Vec6d"}, {"position", rest6.empty() ? repeat("0", 6 * n) : rest6},
                      {"rest_position", rest6.empty() ? repeat("0", 6 * n) : rest6}});
        auto arguments = material();
        arguments["length"] = repeat(std::to_string(ELEMENT_LENGTH), n);
        arguments["rayleighStiffness"] = std::to_string(rayleigh);
        for (const auto &[name, value] : extra)
            arguments[name] = value;
        createObject(strain, "BeamHookeLawForceField", arguments);
        std::string abscissae;
        for (std::size_t i = 0; i <= n; ++i)
            abscissae += std::to_string(i * ELEMENT_LENGTH) + " ";
        createObject(strain, "Frames2StrainCosseratMapping",
                     {{"input", "@../frames"}, {"output", "@strains"}, {"curv_abs_input", abscissae},
                      {"curv_abs_output", abscissae}, {"debug", "0"}});
        sofa::simulation::node::initRoot(mapped.root.get());
    }

    static void addSolver(const Scene &scene, const std::string &solver)
    {
        using namespace sofa::simpleapi;
        if (solver.empty())
            return;
        createObject(scene.beam, "EulerImplicitIntegrationScheme", {{"rayleighStiffness", "0.01"}});
        if (solver == "btd")
            createObject(scene.beam, "BTDLinearSolver", {{"template", "BTDMatrix6d"}});
        else
            createObject(scene.beam, "SparseLDLSolver", {{"template", "CompressedRowSparseMatrixd"}});
    }

    void addMass(const Scene &scene, const std::string &solver) const
    {
        using namespace sofa::simpleapi;
        if (solver.empty())
            return;
        createObject(scene.beam, "UniformMass", {{"vertexMass", "0.02 1 5e-5 0 0 0 2.5e-5 0 0 0 2.5e-5"}});
        if (fixBase)
            createObject(scene.beam, "FixedProjectiveConstraint", {{"indices", "0"}});
    }

    static std::string lengths(std::size_t n) { return repeat(std::to_string(ELEMENT_LENGTH), n); }
};

TEST_F(CosseratFramesForceFieldTest, ForcesAreMinusTheEnergyGradient)
{
    const VecCoord rest = randomRod(FRAMES, 1, 2.0, 0.02);
    auto *forceField = createDirect(rest, "",
                                    {{"length", lengths(FRAMES - 1)}, {"variantSections", "true"},
                                     {"youngModulusList", YOUNGS}, {"poissonRatioList", POISSONS}});
    ASSERT_NE(forceField, nullptr);
    const VecCoord x = randomRod(FRAMES, 2, 6.0, 0.05);
    const Eigen::VectorXd f = flatten(forces(forceField, x));
    const Eigen::VectorXd gradient = minusEnergyGradient(forceField, x, 1e-6);
    std::cout << "max |f| = " << f.cwiseAbs().maxCoeff()
              << ", max |f + dE/dx| = " << (f - gradient).cwiseAbs().maxCoeff() << std::endl;
    ASSERT_GT(f.norm(), 1.0);
    EXPECT_LE((f - gradient).cwiseAbs().maxCoeff(), 1e-7 * f.cwiseAbs().maxCoeff());
}

// Elements given as pairs: a branched rod with two elements pointing towards their parent.
TEST_F(CosseratFramesForceFieldTest, ForcesOfABranchedRodAreMinusTheEnergyGradient)
{
    const VecCoord rest = randomRod(FRAMES, 3, 2.0, 0.02);
    auto *forceField = createDirect(rest, "", {{"length", lengths(5)}}, "0 1 2 1 1 3 4 3 1 5");
    ASSERT_NE(forceField, nullptr);
    VecCoord x = rest;
    const VecDeriv move = randomDerivs(FRAMES, 4, 0.02);
    for (unsigned int i = 0; i < FRAMES; ++i)
        x[i] += move[i];
    const Eigen::VectorXd f = flatten(forces(forceField, x));
    const Eigen::VectorXd gradient = minusEnergyGradient(forceField, x, 1e-6);
    ASSERT_GT(f.norm(), 1.0);
    EXPECT_LE((f - gradient).cwiseAbs().maxCoeff(), 1e-7 * f.cwiseAbs().maxCoeff());
}

// The Gauss-Newton tangent is the exact one at the rest strain.
TEST_F(CosseratFramesForceFieldTest, TangentIsTheForceDerivativeAtRest)
{
    const VecCoord rest = randomRod(FRAMES, 5, 3.0, 0.02);
    auto *forceField = createDirect(rest);
    ASSERT_NE(forceField, nullptr);
    EXPECT_LE(flatten(forces(forceField, rest)).cwiseAbs().maxCoeff(), 1e-6);
    const Eigen::MatrixXd K = matrixFreeStiffness(forceField, FRAMES);

    const double step = 1e-6;
    Eigen::MatrixXd numerical(6 * FRAMES, 6 * FRAMES);
    for (unsigned int j = 0; j < 6 * FRAMES; ++j)
    {
        Rigid3Types::Deriv d;
        d[j % 6] = step;
        VecCoord plus = rest, minus = rest;
        plus[j / 6] += d;
        d[j % 6] = -step;
        minus[j / 6] += d;
        numerical.col(j) = -(flatten(forces(forceField, plus)) - flatten(forces(forceField, minus))) / (2 * step);
    }
    EXPECT_LE((K - numerical).cwiseAbs().maxCoeff(), 1e-6 * K.cwiseAbs().maxCoeff());
}

// Away from rest: buildStiffnessMatrix, addDForce and the projected matrix of the mapped model give the same K.
TEST_F(CosseratFramesForceFieldTest, SystemMatrixMatchesAddDForceAndTheMappedModel)
{
    const VecCoord rest = randomRod(FRAMES, 6, 2.0, 0.02);
    const VecCoord x = randomRod(FRAMES, 7, 5.0, 0.05);
    const std::map<std::string, std::string> variant = {
            {"variantSections", "true"}, {"youngModulusList", YOUNGS}, {"poissonRatioList", POISSONS},
            {"restStrain", restStrain()}};

    auto arguments = variant;
    arguments["length"] = lengths(FRAMES - 1);
    fixBase = false; // the system matrix is compared before any projection
    auto *forceField = createDirect(rest, "ldl", arguments);
    ASSERT_NE(forceField, nullptr);
    direct.setPositions(x);
    forces(forceField, x);
    const Eigen::MatrixXd assembled = direct.systemStiffness();
    const Eigen::MatrixXd matrixFree = matrixFreeStiffness(forceField, FRAMES);
    const double scale = matrixFree.cwiseAbs().maxCoeff();
    ASSERT_GT(scale, 0.0);
    EXPECT_LE((assembled - matrixFree).cwiseAbs().maxCoeff(), 1e-13 * scale);

    createMapped(rest, "ldl", variant);
    mapped.setPositions(x);
    mapped.propagate();
    const Eigen::MatrixXd projected = mapped.systemStiffness();
    ASSERT_EQ(projected.rows(), assembled.rows());
    std::cout << "max |K| = " << scale << ", max |K - projected| = "
              << (assembled - projected).cwiseAbs().maxCoeff() << std::endl;
    EXPECT_LE((assembled - projected).cwiseAbs().maxCoeff(), 1e-12 * scale);
}

TEST_F(CosseratFramesForceFieldTest, DynamicsMatchesTheMappedModel)
{
    const VecCoord rest = randomRod(FRAMES, 8, 2.0, 0.02);
    const VecDeriv velocity = randomDerivs(FRAMES, 9, 0.5);
    const std::map<std::string, std::string> variant = {
            {"variantSections", "true"}, {"youngModulusList", YOUNGS}, {"poissonRatioList", POISSONS},
            {"restStrain", restStrain()}};
    for (const double rayleigh : {0.0, 0.02})
    {
        auto arguments = variant;
        arguments["length"] = lengths(FRAMES - 1);
        createDirect(rest, "btd", arguments, "", rayleigh);
        createMapped(rest, "btd", variant, rayleigh);
        VecDeriv v = velocity;
        v[0].clear();
        direct.setVelocities(v);
        mapped.setVelocities(v);
        mapped.propagate();
        direct.animate(50);
        mapped.animate(50);
        const double difference = maxPositionDifference(direct.positions(), mapped.positions());
        std::cout << "rayleighStiffness " << rayleigh << ": max difference after 50 steps = " << difference
                  << std::endl;
        EXPECT_LE(difference, 1e-12);
        EXPECT_GT(maxPositionDifference(direct.positions(), rest), 1e-2);
    }
}

// Without restStrain, the rest strain comes from the rest positions: a curved rod at rest does not move.
TEST_F(CosseratFramesForceFieldTest, RestStrainFromTheRestPositions)
{
    const VecCoord rest = randomRod(FRAMES, 10, 4.0, 0.05);
    auto *forceField = createDirect(rest);
    ASSERT_NE(forceField, nullptr);
    EXPECT_LE(flatten(forces(forceField, rest)).cwiseAbs().maxCoeff(), 1e-6);
    EXPECT_LE(energy(forceField, rest), 1e-15);
}

TEST_F(CosseratFramesForceFieldTest, BlockTridiagonalSolverRefusesNonConsecutiveElements)
{
    const VecCoord rest = randomRod(FRAMES, 11, 2.0, 0.02);
    EXPECT_MSG_EMIT(Error);
    auto *forceField = createDirect(rest, "btd", {{"length", lengths(5)}}, "0 1 1 2 2 3 3 4 1 5");
    ASSERT_NE(forceField, nullptr);
    EXPECT_EQ(forceField->d_componentState.getValue(), sofa::core::objectmodel::ComponentState::Invalid);
}

} // namespace
