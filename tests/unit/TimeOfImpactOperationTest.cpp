// The TimeOfImpact operation on elements of real geometries.
#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/operations/TimeOfImpact.h>
#include <CollisionAlgorithm/toolbox/TimeOfImpact.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

using namespace sofa::collisionalgorithm;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;

namespace {
const char* kScene =
    "<Node name='root'>"
    "<Node name='rod'>"
    "<EdgeSetTopologyContainer name='topology' position='2 2 1  4 2 1  20 2 1' edges='0 1  1 2'/>"
    "<MechanicalObject name='state' template='Vec3d' position='2 2 1  4 2 1  20 2 1'/>"
    "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
    "<Node name='surface'>"
    "<TriangleSetTopologyContainer name='topology' position='0 0 0  10 0 0  0 10 0  10 10 0' triangles='0 1 2  1 3 2'/>"
    "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0  0 10 0  10 10 0'/>"
    "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
    "</Node>";
}

class TimeOfImpactOperationTest : public BaseSimulationTest {
public:
    Node::SPtr root;
    std::vector<BaseElement::SPtr> edges, triangles;

    void doSetUp() override {
        loadPlugins(
            {"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm"});
        root = SceneLoaderXML::loadFromMemory("scene", kScene);
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        auto collect = [&](const char* node, std::vector<BaseElement::SPtr>& out) {
            auto* g = dynamic_cast<BaseGeometry*>(root->getChild(node)->getObject("geometry"));
            ASSERT_NE(g, nullptr);
            for (auto it = g->begin(); !it->end(); it++) out.push_back(it->element());
        };
        collect("rod", edges);
        collect("surface", triangles);
    }
    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
    }

    Operations::TimeOfImpact::Result toi(const BaseElement::SPtr& e, std::vector<sofa::type::Vec3> de,
                                         const BaseElement::SPtr& t, std::vector<sofa::type::Vec3> dt, double minD = 0,
                                         double tol = 0.05) {
        return Operations::TimeOfImpact::Operation::get(t)(e, de, dt, minD, tol, t);
    }
};

TEST_F(TimeOfImpactOperationTest, EdgeFallingOnTheSurface) {
    ASSERT_EQ(edges.size(), 2u);
    ASSERT_EQ(triangles.size(), 2u);
    const sofa::type::Vec3 down(0, 0, -2), still(0, 0, 0);
    // edge 0 (above (2..4, 2)) crosses the plane at t = 0.5, over the first triangle
    const auto r = toi(edges[0], {down, down}, triangles[0], {still, still, still});
    EXPECT_TRUE(r.supported);
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 0.5 + 1e-12);
    EXPECT_GE(r.t, 0.5 - 0.05 * 0.5 - 1e-12);
    // the second edge goes from x = 4 to x = 20, partly beyond the surface; it still hits the surface (x = 4..10)
    EXPECT_TRUE(toi(edges[1], {down, down}, triangles[1], {still, still, still}).hit ||
                toi(edges[1], {down, down}, triangles[0], {still, still, still}).hit);
}

TEST_F(TimeOfImpactOperationTest, MissingAndMovingSurface) {
    const sofa::type::Vec3 down(0, 0, -0.5), up(0, 0, 3), still(0, 0, 0);
    EXPECT_FALSE(toi(edges[0], {down, down}, triangles[0], {still, still, still}).hit);  // too short
    // the surface rises by 3 and meets the edge (at height 1) at t = 1/3 (relative speed 3.5 with the edge going down)
    const auto r = toi(edges[0], {down, down}, triangles[0], {up, up, up});
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 1.0 / 3.5 + 1e-12);
}

TEST_F(TimeOfImpactOperationTest, WrongNumberOfDisplacementsIsReported) {
    const sofa::type::Vec3 still(0, 0, 0);
    EXPECT_FALSE(toi(edges[0], {still}, triangles[0], {still, still, still}).supported);
}

// Broad phase against exhaustive search on a bumpy grid surface.
#include <CollisionAlgorithm/proximity/FixedProximity.h>

#include <chrono>
#include <random>
#include <sstream>

namespace {
std::string gridScene(int n, int method) {
    std::stringstream pos, tri;
    for (int j = 0; j <= n; j++)
        for (int i = 0; i <= n; i++) pos << i << " " << j << " " << 0.4 * std::sin(0.7 * i) * std::cos(0.5 * j) << "  ";
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++) {
            const int a = j * (n + 1) + i, b = a + 1, c = a + (n + 1), d = c + 1;
            tri << a << " " << b << " " << c << "  " << b << " " << d << " " << c << "  ";
        }
    std::stringstream s;
    s << "<Node name='root'><Node name='surface'>"
      << "<TriangleSetTopologyContainer name='topology' position='" << pos.str() << "' triangles='" << tri.str()
      << "'/>"
      << "<MechanicalObject name='state' template='Vec3d' position='" << pos.str() << "'/>"
      << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
      << "<AABBBroadPhase name='broadPhase' geometry='@geometry' isStatic='true' method='" << method
      << "' nbox='8 8 2'/></Node></Node>";
    return s.str();
}
}  // namespace

class TimeOfImpactBroadPhaseTest : public BaseSimulationTest {
public:
    void doSetUp() override {
        loadPlugins(
            {"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm"});
    }
};

// The time of the exhaustive search with the same tolerance is not the reference: it also counts triangles that the
// edge only brushes past (within the tolerance), and that the swept boxes rightly leave out.  The time found is between
// that one and the true impact, given by an exhaustive search with a tiny tolerance.
TEST_F(TimeOfImpactBroadPhaseTest, SweptBoxesGiveAFirstImpactNoLaterThanTheTrueOne) {
    const int n = 30;  // 1800 triangles
    for (int method : {0, 2}) {
        auto root = SceneLoaderXML::loadFromMemory("scene", gridScene(n, method).c_str());
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        auto* g = dynamic_cast<BaseGeometry*>(root->getChild("surface")->getObject("geometry"));
        ASSERT_NE(g, nullptr);
        ASSERT_NE(g->getBroadPhase(), nullptr);
        std::vector<BaseElement::SPtr> all;
        for (auto it = g->begin(); !it->end(); it++) all.push_back(it->element());

        std::mt19937 gen(7);
        auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
        int hits = 0, missed = 0, late = 0, early = 0, brushed = 0;
        double candidates = 0;
        const int N = 300;
        std::chrono::duration<double, std::milli> tBroad{0}, tAll{0};
        for (int s = 0; s < N; s++) {
            // drawn one by one: the order of evaluation of the arguments of a call depends on the compiler
            const auto draw = [&](double x0, double x1, double z0, double z1) {
                const double z = u(z0, z1), y = u(x0, x1), x = u(x0, x1);
                return sofa::type::Vec3(x, y, z);
            };
            const sofa::type::Vec3 p = draw(2, n - 2, 0.2, 1.5);
            const sofa::type::Vec3 q = p + draw(-1, 1, -0.3, 0.3);
            const sofa::type::Vec3 dp = draw(-0.5, 0.5, -2.5, 0.2);
            const sofa::type::Vec3 dq = draw(-0.5, 0.5, -2.5, 0.2);
            auto edge =
                EdgeElement::create(std::static_pointer_cast<BaseProximity>(std::make_shared<FixedProximity>(p)),
                                    std::static_pointer_cast<BaseProximity>(std::make_shared<FixedProximity>(q)));
            const std::vector<sofa::type::Vec3> d = {dp, dq};
            const double minD = (s % 2) ? 0.0 : 0.05;

            auto t0 = std::chrono::steady_clock::now();
            const auto fast = Operations::TimeOfImpact::findFirstImpact(edge, d, g, minD, 0.1);
            auto t1 = std::chrono::steady_clock::now();
            const std::vector<sofa::type::Vec3> still(3, sofa::type::Vec3(0, 0, 0));
            bool hit = false;
            double tBest = 1.0;
            for (const auto& e : all) {
                const auto r = Operations::TimeOfImpact::Operation::get(e)(edge, d, still, minD, 0.1, e);
                if (r.hit && (!hit || r.t < tBest)) {
                    hit = true;
                    tBest = r.t;
                }
            }
            auto t2 = std::chrono::steady_clock::now();
            tBroad += t1 - t0;
            tAll += t2 - t1;
            bool trueHit = false;
            double tTrue = 1.0;
            for (const auto& e : all) {
                const auto r = Operations::TimeOfImpact::Operation::get(e)(edge, d, still, minD, 1e-6, e);
                if (r.hit) tTrue = std::min(tTrue, r.t);
                trueHit = trueHit || r.hit;
            }
            candidates += fast.candidates;
            if (trueHit) hits++;
            if (trueHit && !fast.hit) missed++;  // false negative of the broad phase
            if (trueHit && fast.hit && fast.t > tTrue + 1e-12) late++;
            if (fast.hit && (!hit || fast.t < tBest - 1e-12)) early++;
            if (hit && (!fast.hit || fast.t > tBest + 1e-12)) brushed++;
        }
        std::printf(
            "[ info ] method %d: %d configurations, %d impacts, %d missed, %d late, %d early, %d brushed past; "
            "%.0f candidates "
            "of %zu elements on average; %.3f ms per query with the broad phase, %.3f ms exhaustive\n",
            method, N, hits, missed, late, early, brushed, candidates / N, all.size(), tBroad.count() / N,
            tAll.count() / N);
        EXPECT_EQ(missed, 0);
        EXPECT_EQ(late, 0);
        EXPECT_EQ(early, 0);
        EXPECT_GT(brushed, 0);
        EXPECT_GT(hits, 30);
        sofa::simulation::node::unload(root);
    }
}

TEST_F(TimeOfImpactBroadPhaseTest, NoContactWithAMovingSurfaceIsMissed) {
    const int n = 12;  // 288 triangles
    auto root = SceneLoaderXML::loadFromMemory("scene", gridScene(n, 0).c_str());
    ASSERT_NE(root, nullptr);
    root->init(sofa::core::execparams::defaultInstance());
    auto* g = dynamic_cast<BaseGeometry*>(root->getChild("surface")->getObject("geometry"));
    ASSERT_NE(g, nullptr);
    ASSERT_NE(g->getBroadPhase(), nullptr);

    using sofa::type::Vec3;
    std::mt19937 gen(11);
    auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    int hits = 0, missed = 0, pruned = 0;
    for (int s = 0; s < 300; s++) {
        // a translation and a wave: every vertex has its own displacement
        const Vec3 translation(u(-3, 3), u(-3, 3), u(-3, 3));
        const double wave = u(-1, 1);
        const auto motion =
            Operations::TimeOfImpact::makeSurfaceMotion(g, [&](const BaseProximity::SPtr& vertex) -> Vec3 {
                return translation + Vec3(0, 0, wave * std::sin(vertex->getPosition()[0]));
            });
        const Vec3 p(u(0, n), u(0, n), u(-3, 3));
        const std::vector<Vec3> points = {p, p + Vec3(u(-1, 1), u(-1, 1), u(-0.3, 0.3))};
        const std::vector<Vec3> displacements = {Vec3(u(-1, 1), u(-1, 1), u(-1, 1)),
                                                 Vec3(u(-1, 1), u(-1, 1), u(-1, 1))};
        const auto found =
            Operations::TimeOfImpact::findFirstImpactPolyline(points, displacements, g, 0.05, 0.1, motion);

        // the first contact seen by a dense sampling of the step, over all the triangles
        double contact = 2.0;
        for (auto it = g->begin(); !it->end(); it++) {
            const auto triangle = std::dynamic_pointer_cast<TriangleElement>(it->element());
            const std::array<Vec3, 3> vertices = {triangle->getP0()->getPosition(), triangle->getP1()->getPosition(),
                                                  triangle->getP2()->getPosition()};
            const auto moves = motion.of(*triangle);
            for (int k = 0; k <= 200 && k / 200.0 < contact; k++)
                if (toolbox::ccd::polylineTriangleClosest(points, displacements, vertices, moves, k / 200.0).distance <=
                    0.05)
                    contact = k / 200.0;
        }
        hits += contact <= 1.0;
        if (contact <= 1.0 && (!found.hit || found.t > contact + 1e-12)) missed++;
        if (found.candidates < 288u) pruned++;
    }
    EXPECT_EQ(missed, 0);
    EXPECT_GT(hits, 50);
    EXPECT_LT(hits, 250);
    EXPECT_GT(pruned, 250);  // the search is not exhaustive itself
    sofa::simulation::node::unload(root);
}

TEST_F(TimeOfImpactBroadPhaseTest, TheDisplacementOfEachVertexIsReadOnce) {
    auto root = SceneLoaderXML::loadFromMemory("scene", gridScene(12, 0).c_str());
    ASSERT_NE(root, nullptr);
    root->init(sofa::core::execparams::defaultInstance());
    auto* g = dynamic_cast<BaseGeometry*>(root->getChild("surface")->getObject("geometry"));
    ASSERT_NE(g, nullptr);

    using sofa::type::Vec3;
    int reads = 0;
    double moved = 3.0;
    const auto displacement = [&](const BaseProximity::SPtr& vertex) -> Vec3 {
        reads++;
        const Vec3 p = vertex->getPosition();
        return Vec3(0, 0, p[0] > 11.5 && p[1] > 11.5 ? moved : 0.0);  // one corner only
    };
    const auto moving = Operations::TimeOfImpact::makeSurfaceMotion(g, displacement);
    EXPECT_EQ(reads, 13 * 13);
    EXPECT_EQ(moving.largest, 3.0);
    EXPECT_TRUE(moving.displacement);

    moved = 0.0;
    const auto still = Operations::TimeOfImpact::makeSurfaceMotion(g, displacement);
    reads = 0;
    const std::vector<Vec3> points = {Vec3(5.2, 5.3, 1)}, down = {Vec3(0, 0, -2)};
    EXPECT_TRUE(Operations::TimeOfImpact::findFirstImpactPolyline(points, down, g, 0.0, 0.1, still).hit);
    EXPECT_EQ(reads, 0);  // a surface at rest is not read again
    sofa::simulation::node::unload(root);
}

TEST_F(TimeOfImpactBroadPhaseTest, ASubsetOfAMovingSurfaceMoves) {
    std::string scene = gridScene(4, 0);
    scene.insert(scene.rfind("</Node>"),
                 "<Node name='part'><MechanicalObject template='Vec3d'/>"
                 "<SubsetGeometry name='geometry' wholeGeometry='@../surface/geometry' indices='0 1 2 3'/></Node>");
    auto root = SceneLoaderXML::loadFromMemory("scene", scene.c_str());
    ASSERT_NE(root, nullptr);
    root->init(sofa::core::execparams::defaultInstance());
    auto* g = dynamic_cast<BaseGeometry*>(root->getChild("part")->getObject("geometry"));
    ASSERT_NE(g, nullptr);
    ASSERT_FALSE(g->begin()->end());

    const auto motion = Operations::TimeOfImpact::makeSurfaceMotion(
        g, [](const BaseProximity::SPtr&) { return sofa::type::Vec3(0, 0, 3); });
    EXPECT_EQ(motion.largest, 3.0);
    EXPECT_TRUE(motion.displacement);
    sofa::simulation::node::unload(root);
}

// The swept test inside ClosestProximityAlgorithm (option ccd).
#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>

class SweptDetectionTest : public BaseSimulationTest {
public:
    Node::SPtr root;
    ClosestProximityAlgorithm* algorithm = nullptr;

    void doSetUp() override {
        loadPlugins(
            {"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm"});
    }
    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
    }

    void load(const std::string& rod, bool ccd, bool broadPhase) {
        std::stringstream s;
        s << "<Node name='root'><Node name='rod'>"
          << "<EdgeSetTopologyContainer name='topology' position='" << rod << "' edges='0 1  1 2'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='" << rod << "'/>"
          << "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
          << "<Node name='surface'><TriangleSetTopologyContainer name='topology' "
             "position='0 0 0  10 0 0  0 10 0  10 10 0' triangles='0 1 2  1 3 2'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0  0 10 0  10 10 0'/>"
          << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
          << (broadPhase ? "<AABBBroadPhase name='broadPhase' geometry='@geometry' isStatic='true' nbox='4 4 2'/>" : "")
          << "</Node><ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' "
             "projective='false' ccd='"
          << (ccd ? "true" : "false") << "'/></Node>";
        root = SceneLoaderXML::loadFromMemory("scene", s.str().c_str());
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        algorithm = dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
        ASSERT_NE(algorithm, nullptr);
    }
    void move(const std::string& positions, const char* node = "rod") {
        ASSERT_TRUE(root->getChild(node)->getObject("state")->findData("position")->read(positions));
    }
};

TEST_F(SweptDetectionTest, ReportsTheRodThatWentThroughTheSurface) {
    for (bool bp : {false, true}) {
        load("2 2 1  4 2 1  6 2 1", true, bp);
        algorithm->doDetection();  // first detection: no history
        EXPECT_EQ(algorithm->d_numSweptImpacts.getValue(), 0);
        move("2 2 -1  4 2 -1  6 2 -1");  // the whole rod crossed the plane z = 0 (2 mm in 1 step, start at 1)
        algorithm->doDetection();
        EXPECT_EQ(algorithm->d_numSweptImpacts.getValue(), 2) << "broad phase " << bp;
        const double t = algorithm->d_sweptImpactTime.getValue();
        EXPECT_GT(t, 0.0);
        EXPECT_LE(t, 1.0);
        EXPECT_NEAR(t, 0.5, 0.06);  // the plane is crossed half-way
        std::printf("[ info ] broad phase %d: %d impacts, time %.3f, %d candidates\n", bp,
                    algorithm->d_numSweptImpacts.getValue(), t, algorithm->d_numSweptCandidates.getValue());
        sofa::simulation::node::unload(root);
    }
}

TEST_F(SweptDetectionTest, NoImpactWhenTheRodStaysAboveOrIsNotTested) {
    load("2 2 1  4 2 1  6 2 1", true, true);
    algorithm->doDetection();
    move("2 2 0.5  4 2 0.5  6 2 0.5");  // goes down but stays above
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_numSweptImpacts.getValue(), 0);
    EXPECT_EQ(algorithm->d_sweptImpactTime.getValue(), -1.0);
    sofa::simulation::node::unload(root);

    load("2 2 1  4 2 1  6 2 1", false, true);  // option off
    algorithm->doDetection();
    move("2 2 -1  4 2 -1  6 2 -1");
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_numSweptImpacts.getValue(), 0);
}

TEST_F(SweptDetectionTest, ReportsTheSurfaceThatWentThroughTheRod) {
    load("2 2 1  4 2 1  6 2 1", true, false);
    algorithm->doDetection();
    move("0 0 2  10 0 2  0 10 2  10 10 2", "surface");  // the rod does not move
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_numSweptImpacts.getValue(), 2);
    EXPECT_NEAR(algorithm->d_sweptImpactTime.getValue(), 0.5, 0.06);
}

TEST_F(SweptDetectionTest, NoImpactWhenTheRodAndTheSurfaceMoveTogether) {
    load("2 2 1  4 2 1  6 2 1", true, false);
    algorithm->doDetection();
    // 10 up: going back, the rod would cross a surface that stays at its current height
    move("2 2 11  4 2 11  6 2 11");
    move("0 0 10  10 0 10  0 10 10  10 10 10", "surface");
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_numSweptImpacts.getValue(), 0);
}

TEST_F(SweptDetectionTest, HermiteCurvesAreSweptAsPolylines) {
    auto frames = [](double z) {
        std::stringstream s;
        s << "0 0 " << z << " 0 0 0.19866933 0.98006658  8 0 " << z << " 0 0 0.19866933 0.98006658  16 4 " << z
          << " 0 0 0.47942554 0.87758256";
        return s.str();
    };
    auto scene = [&](bool ccd) {
        std::stringstream s;
        s << "<Node name='root'><Node name='rod'>"
          << "<EdgeSetTopologyContainer name='topology' position='0 0 3  8 0 3  16 4 3' edges='0 1  1 2'/>"
          << "<MechanicalObject name='state' template='Rigid3d' position='" << frames(3) << "'/>"
          << "<HermiteEdgeGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
          << "<Node name='surface'><TriangleSetTopologyContainer name='topology' position='-10 -10 0  30 -10 0  -10 20 "
             "0' "
             "triangles='0 1 2'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='-10 -10 0  30 -10 0  -10 20 0'/>"
          << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
          << "<AABBBroadPhase name='broadPhase' geometry='@geometry' isStatic='true' nbox='4 4 2'/></Node>"
          << "<ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' ccd='"
          << (ccd ? "true" : "false") << "'/></Node>";
        return s.str();
    };
    for (bool ccd : {true, false}) {
        root = SceneLoaderXML::loadFromMemory("scene", scene(ccd).c_str());
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        algorithm = dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
        ASSERT_NE(algorithm, nullptr);
        algorithm->doDetection();
        move(frames(1));  // still above: no impact
        algorithm->doDetection();
        EXPECT_EQ(algorithm->d_numSweptImpacts.getValue(), 0);
        move(frames(-3));  // goes through the plane
        algorithm->doDetection();
        EXPECT_EQ(algorithm->d_numSweptImpacts.getValue(), ccd ? 2 : 0);
        if (ccd) {
            EXPECT_GT(algorithm->d_sweptImpactTime.getValue(), 0.0);
            std::printf("[ info ] Hermite: %d impacts, time %.3f, %d candidates\n",
                        algorithm->d_numSweptImpacts.getValue(), algorithm->d_sweptImpactTime.getValue(),
                        algorithm->d_numSweptCandidates.getValue());
        }
        sofa::simulation::node::unload(root);
        root.reset();
    }
}
