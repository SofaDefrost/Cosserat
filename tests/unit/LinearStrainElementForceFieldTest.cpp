/******************************************************************************
 * Cosserat Plugin — LinearStrainElementForceField                            *
 *                                                                            *
 * Linear strain elements acting directly on Rigid3 frames, slopes condensed. *
 * Checked against the mapped model it replaces: LinearStrainElementMapping   *
 * with one BeamHookeLawForceField on the strains and one on the slopes.      *
 ******************************************************************************/

#include "CosseratFramesTestUtils.h"

#include <Cosserat/forcefield/standard/LinearStrainElementForceField.h>

namespace
{

using namespace cosserat_frames_test;
using sofa::component::forcefield::LinearStrainElementForceField;
using sofa::defaulttype::Vec6Types;
using VecSlope = Vec6Types::VecCoord;

constexpr unsigned int FRAMES = 6;
constexpr unsigned int ELEMENTS = FRAMES - 1;

struct Options
{
    std::string scheme = "euler"; ///< "euler", "static" or "" (no solver)
    double schemeRayleigh = 0.0;
    double ownRayleigh = 0.0;
    bool firstOrder = false;
    bool fixBase = true;
    bool gravity = true;
};

inline VecSlope randomSlopes(unsigned int seed, double amplitude)
{
    const VecDeriv random = randomDerivs(ELEMENTS, seed, amplitude);
    VecSlope slopes(ELEMENTS);
    for (unsigned int e = 0; e < ELEMENTS; ++e)
        for (int k = 0; k < 6; ++k)
            slopes[e][k] = random[e][k];
    return slopes;
}

class LinearStrainElementForceFieldTest : public sofa::testing::BaseTest
{
public:
    Scene direct;
    Scene mapped;
    VecCoord rest = randomRod(FRAMES, 21, 2.0, 0.02);
    VecSlope restSlopes = randomSlopes(22, 3.0);
    VecSlope slopes = randomSlopes(23, 6.0);

    void doTearDown() override
    {
        direct.unload();
        mapped.unload();
    }

    static std::string lengths(double factor = 1.0)
    {
        return repeat(std::to_string(factor), ELEMENTS);
    }

    static std::string elementLengths() { return repeat("0.1", ELEMENTS); }

    static void addCommon(const Scene &scene, const Options &options)
    {
        using namespace sofa::simpleapi;
        if (!options.gravity)
            scene.root->setGravity({0, 0, 0});
        if (options.scheme == "euler")
            createObject(scene.beam, "EulerImplicitIntegrationScheme",
                         {{"rayleighStiffness", std::to_string(options.schemeRayleigh)},
                          {"firstOrder", options.firstOrder ? "true" : "false"}});
        if (options.scheme == "static")
            createObject(scene.beam, "StaticEquilibriumIntegrationScheme",
                         {{"maxNbIterationsNewton", "1"}, {"residualThreshold", "0"},
                          {"maxNbIterationsLineSearch", "0"}, {"alwaysAdvanceNewton", "true"}});
        createObject(scene.beam, "SparseLDLSolver", {{"template", "CompressedRowSparseMatrixd"}});
    }

    static void addMass(const Scene &scene, const Options &options)
    {
        using namespace sofa::simpleapi;
        createObject(scene.beam, "UniformMass", {{"vertexMass", "0.02 1 5e-5 0 0 0 2.5e-5 0 0 0 2.5e-5"}});
        if (options.fixBase)
            createObject(scene.beam, "FixedProjectiveConstraint", {{"indices", "0"}});
    }

    LinearStrainElementForceField *createDirect(const Options &options)
    {
        using namespace sofa::simpleapi;
        direct.createRoot();
        addCommon(direct, options);
        createObject(direct.beam, "MechanicalObject",
                     {{"name", "frames"}, {"template", "Rigid3d"}, {"position", text(rest)},
                      {"rest_position", text(rest)}});
        addMass(direct, options);
        auto arguments = material();
        arguments["length"] = elementLengths();
        arguments["slopes"] = text(slopes);
        arguments["restSlopes"] = text(restSlopes);
        arguments["rayleighStiffness"] = std::to_string(options.ownRayleigh);
        createObject(direct.beam, "LinearStrainElementForceField", arguments);
        sofa::simulation::node::initRoot(direct.root.get());
        return direct.beam->get<LinearStrainElementForceField>();
    }

    void createMapped(const Options &options)
    {
        using namespace sofa::simpleapi;
        mapped.createRoot();
        addCommon(mapped, options);
        createObject(mapped.beam, "MechanicalObject",
                     {{"name", "frames"}, {"template", "Rigid3d"}, {"position", text(rest)},
                      {"rest_position", text(rest)}});
        addMass(mapped, options);

        const std::string zeros = repeat("0", 6 * ELEMENTS);
        auto slopeNode = createChild(mapped.beam, "slopeNode");
        createObject(slopeNode, "MechanicalObject",
                     {{"name", "slopes"}, {"template", "Vec6d"}, {"position", text(slopes)},
                      {"rest_position", text(restSlopes)}});
        auto slopeLaw = material();
        slopeLaw["length"] = repeat("8.3333333333333333e-5", ELEMENTS); // h^3 / 12
        slopeLaw["rayleighStiffness"] = std::to_string(options.ownRayleigh);
        createObject(slopeNode, "BeamHookeLawForceField", slopeLaw);

        auto strainNode = createChild(mapped.beam, "strainNode");
        slopeNode->addChild(strainNode);
        createObject(strainNode, "MechanicalObject", {{"name", "strains"}, {"template", "Vec6d"}, {"position", zeros}});
        std::string elements;
        for (unsigned int e = 0; e < ELEMENTS; ++e)
            elements += std::to_string(e) + " " + std::to_string(e + 1) + " ";
        createObject(strainNode, "LinearStrainElementMapping",
                     {{"input1", "@/beam/frames"}, {"input2", "@/beam/slopeNode/slopes"},
                      {"output", "@/beam/strainNode/strains"}, {"elements", elements},
                      {"lengths", elementLengths()}, {"applyRestPosition", "true"}});
        auto strainLaw = material();
        strainLaw["length"] = elementLengths();
        strainLaw["rayleighStiffness"] = std::to_string(options.ownRayleigh);
        createObject(strainNode, "BeamHookeLawForceField", strainLaw);
        sofa::simulation::node::initRoot(mapped.root.get());
    }

    sofa::core::behavior::MechanicalState<Vec6Types> *mappedSlopeState() const
    {
        auto *node = mapped.beam->getChild("slopeNode");
        return node->get<sofa::core::behavior::MechanicalState<Vec6Types>>();
    }

    VecSlope mappedSlopes() const
    {
        return mappedSlopeState()->read(sofa::core::vec_id::read_access::position)->getValue();
    }

    VecSlope directSlopes() const
    {
        const auto &values = direct.beam->get<LinearStrainElementForceField>()->d_slopes.getValue();
        VecSlope result(values.size());
        for (std::size_t e = 0; e < values.size(); ++e)
            for (int k = 0; k < 6; ++k)
                result[e][k] = values[e][k];
        return result;
    }

    static double maxDifference(const VecSlope &a, const VecSlope &b)
    {
        double result = 0.0;
        for (std::size_t e = 0; e < a.size(); ++e)
            for (int k = 0; k < 6; ++k)
                result = std::max(result, std::abs(a[e][k] - b[e][k]));
        return result;
    }

    /// Runs both scenes from the same state and compares frames and slopes after each step.
    void compareTrajectories(const Options &options, unsigned int steps, const std::string &label)
    {
        createDirect(options);
        createMapped(options);
        if (options.scheme == "euler")
        {
            VecDeriv v = randomDerivs(FRAMES, 24, 0.5);
            v[0].clear();
            direct.setVelocities(v);
            mapped.setVelocities(v);
            mapped.propagate();
        }
        double frames = 0.0, slope = 0.0;
        for (unsigned int step = 0; step < steps; ++step)
        {
            direct.animate(1);
            mapped.animate(1);
            frames = std::max(frames, maxPositionDifference(direct.positions(), mapped.positions()));
            slope = std::max(slope, maxDifference(directSlopes(), mappedSlopes()));
        }
        std::cout << label << ": max difference, frames " << frames << ", slopes " << slope << " (moved "
                  << maxPositionDifference(direct.positions(), rest) << ")" << std::endl;
        EXPECT_LE(frames, 1e-11) << label;
        EXPECT_LE(slope, 1e-10) << label;
        EXPECT_GT(maxPositionDifference(direct.positions(), rest), 1e-3) << label;
    }
};

// The frames receive the condensed force f_q − K_qβ K_ββ⁻¹ f_β and the Schur complement of the mapped system.
TEST_F(LinearStrainElementForceFieldTest, CondensationOfTheMappedSystem)
{
    Options options;
    options.fixBase = false;
    options.gravity = false;
    const VecCoord x = randomRod(FRAMES, 25, 5.0, 0.05);

    auto *forceField = createDirect(options);
    ASSERT_NE(forceField, nullptr);
    direct.setPositions(x);
    const Eigen::VectorXd condensedForce = flatten(forces(forceField, x));
    const Eigen::MatrixXd condensed = direct.systemStiffness();
    const Eigen::MatrixXd matrixFree = matrixFreeStiffness(forceField, FRAMES);

    createMapped(options);
    mapped.setPositions(x);
    mapped.propagate();
    MechanicalParams params(*sofa::core::mechanicalparams::defaultInstance());
    sofa::simulation::common::MechanicalOperations mop(&params, mapped.root.get());
    mop.computeForce(sofa::core::vec_id::write_access::force);
    const Eigen::VectorXd fq =
            flatten(mapped.frames()->read(sofa::core::vec_id::read_access::force)->getValue());
    const auto &slopeForce = mappedSlopeState()->read(sofa::core::vec_id::read_access::force)->getValue();
    Eigen::VectorXd fb(6 * ELEMENTS);
    for (unsigned int e = 0; e < ELEMENTS; ++e)
        for (int k = 0; k < 6; ++k)
            fb[6 * e + k] = slopeForce[e][k];

    const Eigen::MatrixXd full = mapped.systemStiffness();
    constexpr int nq = 6 * FRAMES, nb = 6 * ELEMENTS;
    ASSERT_EQ(full.rows(), nq + nb);
    const Eigen::MatrixXd Kqb = full.topRightCorner(nq, nb);
    const Eigen::LDLT<Eigen::MatrixXd> Kbb(full.bottomRightCorner(nb, nb));
    const Eigen::MatrixXd schur = full.topLeftCorner(nq, nq) - Kqb * Kbb.solve(full.bottomLeftCorner(nb, nq));
    const Eigen::VectorXd force = fq - Kqb * Kbb.solve(fb);

    const double scale = schur.cwiseAbs().maxCoeff();
    std::cout << "max |S| = " << scale << ", max |K - S| = " << (condensed - schur).cwiseAbs().maxCoeff()
              << ", max |f*| = " << force.cwiseAbs().maxCoeff()
              << ", max |f - f*| = " << (condensedForce - force).cwiseAbs().maxCoeff() << std::endl;
    ASSERT_GT(fb.norm(), 1e-3);
    EXPECT_LE((condensed - schur).cwiseAbs().maxCoeff(), 1e-11 * scale);
    EXPECT_LE((condensed - matrixFree).cwiseAbs().maxCoeff(), 1e-13 * scale);
    EXPECT_LE((condensedForce - force).cwiseAbs().maxCoeff(), 1e-10 * force.cwiseAbs().maxCoeff());
}

TEST_F(LinearStrainElementForceFieldTest, ImplicitEulerMatchesTheMappedModel)
{
    compareTrajectories({}, 50, "no damping");
}

TEST_F(LinearStrainElementForceFieldTest, RayleighDampingMatchesTheMappedModel)
{
    Options scheme;
    scheme.schemeRayleigh = 0.02;
    compareTrajectories(scheme, 50, "rayleighStiffness of the scheme");
    Options own;
    own.ownRayleigh = 0.03;
    compareTrajectories(own, 50, "rayleighStiffness of the force field");
    own.schemeRayleigh = 0.02;
    compareTrajectories(own, 50, "both");
}

TEST_F(LinearStrainElementForceFieldTest, FirstOrderMatchesTheMappedModel)
{
    Options options;
    options.firstOrder = true;
    compareTrajectories(options, 50, "first order");
}

TEST_F(LinearStrainElementForceFieldTest, StaticEquilibriumMatchesTheMappedModel)
{
    Options options;
    options.scheme = "static";
    // from the rest shape under gravity: one Newton step per animation step
    rest = randomRod(FRAMES, 26, 1.0, 0.0);
    slopes = restSlopes;
    compareTrajectories(options, 20, "static");
}

TEST_F(LinearStrainElementForceFieldTest, ResetRestoresTheSlopes)
{
    createDirect({});
    const VecSlope initial = directSlopes();
    direct.animate(10);
    const VecCoord after = direct.positions();
    const VecSlope afterSlopes = directSlopes();
    EXPECT_GT(maxDifference(initial, afterSlopes), 1e-3);
    sofa::simulation::node::reset(direct.root.get());
    EXPECT_EQ(maxDifference(directSlopes(), initial), 0.0);
    direct.animate(10);
    EXPECT_EQ(maxPositionDifference(direct.positions(), after), 0.0);
    EXPECT_EQ(maxDifference(directSlopes(), afterSlopes), 0.0);
}

TEST_F(LinearStrainElementForceFieldTest, RestShapeIsAnEquilibrium)
{
    slopes = restSlopes;
    auto *forceField = createDirect({});
    ASSERT_NE(forceField, nullptr);
    EXPECT_LE(flatten(forces(forceField, rest)).cwiseAbs().maxCoeff(), 1e-6);
    EXPECT_LE(energy(forceField, rest), 1e-15);
}

} // namespace
