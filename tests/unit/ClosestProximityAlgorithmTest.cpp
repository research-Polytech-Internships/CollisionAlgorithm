#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <CollisionAlgorithm/operations/Project.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using sofa::collisionalgorithm::ClosestProximityAlgorithm;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;

namespace {

// A rod of one edge (a -> b) above the triangle (0 0 0)(10 0 0)(0 10 0) of the plane z = 0
std::string makeScene(const std::string& a, const std::string& b, const std::string& options) {
    std::stringstream scene;
    scene << "<Node name='root'>"
          << "<Node name='rod'>"
          << "<EdgeSetTopologyContainer name='topology' position='" << a << "  " << b << "' edges='0 1'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='" << a << "  " << b << "'/>"
          << "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>"
          << "</Node>"
          << "<Node name='surface'>"
          << "<TriangleSetTopologyContainer name='topology' position='0 0 0  10 0 0  0 10 0' triangles='0 1 2'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0  0 10 0'/>"
          << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
          << "</Node>"
          << "<ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' " << options
          << "/>"
          << "</Node>";
    return scene.str();
}

}  // namespace

class ClosestProximityAlgorithmTest : public BaseSimulationTest {
public:
    Node::SPtr root;

    void doSetUp() override {
        this->loadPlugins(
            {"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm"});
    }

    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    ClosestProximityAlgorithm* load(const std::string& a, const std::string& b, const std::string& options) {
        return loadScene(makeScene(a, b, options));
    }

    ClosestProximityAlgorithm* loadScene(const std::string& scene) {
        doTearDown();
        root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        if (!root) return nullptr;
        root->init(sofa::core::execparams::defaultInstance());
        return dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
    }
};

TEST_F(ClosestProximityAlgorithmTest, OnePairPerEdgeAtItsMiddle) {
    auto* algorithm = load("1 1 2", "3 1 2", "projective='false'");
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();

    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 1u);
    EXPECT_NEAR(output[0].first->getPosition()[0], 2.0, 1e-9);
    EXPECT_NEAR(output[0].second->getPosition()[0], 2.0, 1e-9);
    EXPECT_NEAR(output[0].second->getPosition()[2], 0.0, 1e-9);
    EXPECT_NEAR((output[0].first->getPosition() - output[0].second->getPosition()).norm(), 2.0, 1e-9);
}

TEST_F(ClosestProximityAlgorithmTest, DistanceLimitsThePairs) {
    auto* algorithm = load("1 1 2", "3 1 2", "projective='false' distance='1'");
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_output.getValue().size(), 0u);
}

TEST_F(ClosestProximityAlgorithmTest, SeveralSamplesPerEdge) {
    auto* algorithm = load("1 1 2", "5 1 2", "projective='false' samples='2'");
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();

    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 2u);
    EXPECT_NEAR(output[0].first->getPosition()[0], 2.0, 1e-9);  // quarter of the edge
    EXPECT_NEAR(output[1].first->getPosition()[0], 4.0, 1e-9);  // three quarters
}

TEST_F(ClosestProximityAlgorithmTest, ProjectiveFindsTheClosestApproachOfTheEdge) {
    // the edge goes up from (1, 1, 0.5) to (5, 1, 4.5): its closest point to the plane is its first end
    auto* plain = load("1 1 0.5", "5 1 4.5", "projective='false'");
    ASSERT_NE(plain, nullptr);
    plain->doDetection();
    ASSERT_EQ(plain->d_output.getValue().size(), 1u);
    EXPECT_NEAR(plain->d_output.getValue()[0].first->getPosition()[2], 2.5, 1e-9);  // middle of the edge
    sofa::simulation::node::unload(root);
    root.reset();

    auto* projective = load("1 1 0.5", "5 1 4.5", "");  // projective is the default
    ASSERT_NE(projective, nullptr);
    projective->doDetection();
    const auto& output = projective->d_output.getValue();
    ASSERT_EQ(output.size(), 1u);
    EXPECT_NEAR(output[0].first->getPosition()[0], 1.0, 1e-9);
    EXPECT_NEAR(output[0].first->getPosition()[2], 0.5, 1e-9);
    EXPECT_NEAR((output[0].first->getPosition() - output[0].second->getPosition()).norm(), 0.5, 1e-9);
}

TEST_F(ClosestProximityAlgorithmTest, ProjectiveKeepsTheDistanceOfAFlatEdge) {
    // an edge parallel to the plane at height 1 and leaving the triangle through its slanted side x + y = 10: the
    // distance to the triangle is 1 along the part above it, whatever the position retained there
    auto* algorithm = load("2 2 1", "9 9 1", "");
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();
    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 1u);
    EXPECT_NEAR((output[0].first->getPosition() - output[0].second->getPosition()).norm(), 1.0, 1e-6);
}

// Many edges of a polyline around a roof made of two triangles, with and without a broad phase: every edge whose exact
// smallest distance to the surface (sampled along the edge) is below `distance` must give a pair, at that distance.
TEST_F(ClosestProximityAlgorithmTest, ProjectiveMatchesAnExhaustiveSearch) {
    for (bool grid : {false, true}) {
        std::stringstream scene;
        scene << "<Node name='root'><Node name='rod'>";
        std::vector<sofa::type::Vec3> points;
        unsigned seed = 12345;
        auto rnd = [&seed]() {
            seed = seed * 1664525u + 1013904223u;
            return (seed >> 8) / double(1 << 24);
        };
        for (int i = 0; i < 40; i++)
            points.push_back(sofa::type::Vec3(-2 + 14 * rnd(), -2 + 14 * rnd(), 0.2 + 5 * rnd()));
        std::stringstream positions, edges;
        positions.precision(17);
        for (size_t i = 0; i < points.size(); i++)
            positions << points[i][0] << " " << points[i][1] << " " << points[i][2] << "  ";
        for (size_t i = 0; i + 1 < points.size(); i += 2) edges << i << " " << i + 1 << "  ";
        scene
            << "<EdgeSetTopologyContainer name='topology' position='" << positions.str() << "' edges='" << edges.str()
            << "'/>"
            << "<MechanicalObject name='state' template='Vec3d' position='" << positions.str() << "'/>"
            << "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
            << "<Node name='surface'>"
            << "<TriangleSetTopologyContainer name='topology' position='0 0 0  10 0 0  0 10 1  10 10 0' triangles='0 1 "
               "2  1 3 2'/>"
            << "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0  0 10 1  10 10 0'/>"
            << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
            << (grid
                    ? "<AABBBroadPhase name='broadphase' geometry='@geometry' isStatic='true' method='2' nbox='3 3 1'/>"
                    : "")
            << "</Node><ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' "
               "distance='3'/></Node>";
        root = SceneLoaderXML::loadFromMemory("testscene", scene.str().c_str());
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        auto* algorithm = dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
        ASSERT_NE(algorithm, nullptr);
        algorithm->doDetection();
        const auto& output = algorithm->d_output.getValue();

        // exact smallest distance of a segment to the two triangles, sampled
        const sofa::type::Vec3 tri[2][3] = {{{0, 0, 0}, {10, 0, 0}, {0, 10, 1}}, {{10, 0, 0}, {10, 10, 0}, {0, 10, 1}}};
        auto distanceToTriangle = [](const sofa::type::Vec3& p, const sofa::type::Vec3* t) {
            // sample the triangle densely (barycentric grid): exact enough for a 0.05 tolerance
            double best = 1e30;
            const int n = 200;
            for (int i = 0; i <= n; i++)
                for (int j = 0; i + j <= n; j++) {
                    const double u = double(i) / n, v = double(j) / n;
                    best = std::min(best, (p - (t[0] * (1 - u - v) + t[1] * u + t[2] * v)).norm());
                }
            return best;
        };
        int expected = 0, found = 0;
        for (size_t i = 0; i + 1 < points.size(); i += 2) {
            double best = 1e30;
            for (int k = 0; k <= 20; k++) {
                const auto p = points[i] * (1 - k / 20.0) + points[i + 1] * (k / 20.0);
                best = std::min({best, distanceToTriangle(p, tri[0]), distanceToTriangle(p, tri[1])});
            }
            if (best < 2.9) {
                expected++;
                // the pair of this edge: rod point on the segment
                bool ok = false;
                for (const auto& pair : output) {
                    const auto a = points[i], b = points[i + 1], p = pair.first->getPosition();
                    const double u = std::clamp(dot(p - a, b - a) / dot(b - a, b - a), 0.0, 1.0);
                    if ((a + (b - a) * u - p).norm() < 1e-6) {
                        ok = (pair.first->getPosition() - pair.second->getPosition()).norm() < best + 0.1;
                        if (ok) break;
                    }
                }
                if (!ok)
                    ADD_FAILURE() << "edge " << i / 2 << ": exact distance " << best << ", pairs " << output.size();
                found += ok;
            }
        }
        EXPECT_GT(expected, 3) << "grid=" << grid;
        EXPECT_EQ(found, expected) << "grid=" << grid;
        sofa::simulation::node::unload(root);
        root.reset();
    }
}

// ------------------------------------------------------------------------------------------------------------------
// ccdContacts: pairs added for the motion that is about to happen. The unit tests give the predicted positions as the
// rest positions; the last tests run a FreeMotionAnimationLoop, where they are the free positions.

class CcdContactsTest : public ClosestProximityAlgorithmTest {
public:
    static constexpr const char* kFloor =
        "<Node name='surface'>"
        "<TriangleSetTopologyContainer name='topology' position='0 0 0  10 0 0  0 10 0  10 10 0' "
        "triangles='0 1 2  1 3 2'/>"
        "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0  0 10 0  10 10 0'/>"
        "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
        "<AABBBroadPhase name='broadPhase' geometry='@geometry' isStatic='true' nbox='4 4 2'/>"
        "</Node>";

    // a polyline `rod` going to `predicted` over the step
    ClosestProximityAlgorithm* loadRod(const std::string& rod, const std::string& predicted, const std::string& edges,
                                       const std::string& options, const std::string& surface = kFloor,
                                       const std::string& geometry = "EdgeGeometry", const std::string& filter = "") {
        std::stringstream s;
        s << "<Node name='root'><Node name='rod'>"
          << "<EdgeSetTopologyContainer name='topology' position='" << rod << "' edges='" << edges << "'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='" << rod << "' rest_position='" << predicted
          << "'/>"
          << "<" << geometry << " name='geometry' mstate='@state' topology='@topology'/></Node>" << surface
          << "<ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' " << options
          << "/>" << filter << "</Node>";
        root = SceneLoaderXML::loadFromMemory("testscene", s.str().c_str());
        if (!root) return nullptr;
        root->init(sofa::core::execparams::defaultInstance());
        return dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
    }

    static void predict(ClosestProximityAlgorithm* algorithm) {
        algorithm->doDetection();
        algorithm->addCcdContacts(sofa::core::vec_id::write_access::restPosition);
    }

    // the x coordinates of the points of the pairs on `from`, sorted
    static std::vector<double> sortedX(const ClosestProximityAlgorithm* algorithm) {
        std::vector<double> x;
        for (const auto& pair : algorithm->d_output.getValue()) x.push_back(pair.first->getPosition()[0]);
        std::sort(x.begin(), x.end());
        return x;
    }
};

TEST_F(CcdContactsTest, ARodThatWouldCrossGetsAPairAtEveryNodeOnce) {
    // two edges, flat, 20 above the floor, predicted 20 below: farther than 'distance' now
    auto* algorithm = loadRod("1 5 20  5 5 20  9 5 20", "1 5 -20  5 5 -20  9 5 -20", "0 1  1 2",
                              "distance='3' ccdContactDistance='2'");
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_output.getValue().size(), 0u);

    algorithm->addCcdContacts(sofa::core::vec_id::write_access::restPosition);
    EXPECT_EQ(algorithm->d_numCcdContacts.getValue(), 3);  // the shared node is not repeated
    const auto x = sortedX(algorithm);
    ASSERT_EQ(x.size(), 3u);
    EXPECT_NEAR(x[0], 1.0, 1e-6);
    EXPECT_NEAR(x[1], 5.0, 1e-6);
    EXPECT_NEAR(x[2], 9.0, 1e-6);
    for (const auto& pair : algorithm->d_output.getValue()) {
        EXPECT_NEAR(pair.first->getPosition()[2], 20.0, 1e-9);  // a proximity of the rod, at its current position
        EXPECT_NEAR(pair.second->getPosition()[2], 0.0, 1e-9);
        EXPECT_NEAR(pair.second->getPosition()[0], pair.first->getPosition()[0], 1e-6);  // below it
    }
}

TEST_F(CcdContactsTest, OnlyTheEndThatArrivesGetsAPair) {
    // tilted edge going down by 11: the first end ends at -1, the second stays at 3
    auto* algorithm = loadRod("2 2 10  6 2 14", "2 2 -1  6 2 3", "0 1", "distance='3' ccdContactDistance='0.5'");
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    const auto x = sortedX(algorithm);
    ASSERT_EQ(x.size(), 1u);
    EXPECT_NEAR(x[0], 2.0, 1e-6);
}

TEST_F(CcdContactsTest, TheFirstContactCanBeInsideTheEdge) {
    // a roof (ridge at x = 5, z = 2) and a flat edge falling on it: the ridge meets the middle of the edge first, then
    // each end meets a slope
    const std::string roof =
        "<Node name='surface'><TriangleSetTopologyContainer name='topology' "
        "position='0 0 0  5 0 2  10 0 0  0 10 0  5 10 2  10 10 0' triangles='0 1 4  0 4 3  1 2 5  1 5 4'/>"
        "<MechanicalObject name='state' template='Vec3d' "
        "position='0 0 0  5 0 2  10 0 0  0 10 0  5 10 2  10 10 0'/>"
        "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/></Node>";
    auto* algorithm = loadRod("1 5 6  9 5 6", "1 5 -4  9 5 -4", "0 1",
                              "distance='1' ccdContactDistance='0.1' ccdTolerance='0.01'", roof);
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    const auto x = sortedX(algorithm);
    ASSERT_EQ(x.size(), 3u);
    EXPECT_NEAR(x[0], 1.0, 1e-6);
    EXPECT_NEAR(x[1], 5.0, 0.1);  // the point of the edge over the ridge
    EXPECT_NEAR(x[2], 9.0, 1e-6);
    for (const auto& pair : algorithm->d_output.getValue())
        if (std::abs(pair.first->getPosition()[0] - 5.0) < 0.5) EXPECT_NEAR(pair.second->getPosition()[2], 2.0, 0.1);
}

TEST_F(CcdContactsTest, NoPairWhenTheMotionStaysFartherThanTheContactDistance) {
    auto* algorithm = loadRod("1 5 20  5 5 20", "1 5 3  5 5 3", "0 1", "distance='1' ccdContactDistance='2'");
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    EXPECT_EQ(algorithm->d_output.getValue().size(), 0u);
    EXPECT_EQ(algorithm->d_numCcdContacts.getValue(), 0);
}

TEST_F(CcdContactsTest, SlowElementsAreLeftToTheDetection) {
    // an edge just beyond 'distance' that moves by 0.5, less than distance - ccdContactDistance = 1: it cannot come
    // within ccdContactDistance and is not swept
    auto* algorithm = loadRod("2 2 3.2  6 2 3.2", "2 2 2.7  6 2 2.7", "0 1", "distance='3' ccdContactDistance='2'");
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    EXPECT_EQ(algorithm->d_output.getValue().size(), 0u);
    EXPECT_EQ(algorithm->d_numCcdContacts.getValue(), 0);
}

TEST_F(CcdContactsTest, ElementsWithADetectedPairAreLeftToIt) {
    // the first edge starts within reach: it keeps its pair (at an end, projective) and nothing is added for it,
    // although its other end would arrive too; the second one, farther, is swept
    auto* algorithm = loadRod("1 5 2  3 5 8  6 5 20  9 5 20", "1 5 -14  3 5 -8  6 5 -20  9 5 -20", "0 1  2 3",
                              "distance='3' ccdContactDistance='2'");
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    const auto x = sortedX(algorithm);
    ASSERT_EQ(x.size(), 3u);
    EXPECT_NEAR(x[0], 1.0, 1e-6);  // detected pair of the first edge
    EXPECT_NEAR(x[1], 6.0, 1e-6);  // added: the ends of the second edge
    EXPECT_NEAR(x[2], 9.0, 1e-6);
    EXPECT_EQ(algorithm->d_numCcdContacts.getValue(), 2);
}

TEST_F(CcdContactsTest, TheDistanceFilterDoesNotRejectTheAddedPairs) {
    auto* algorithm = loadRod("1 5 20  5 5 20", "1 5 -20  5 5 -20", "0 1", "ccdContactDistance='2'", kFloor,
                              "EdgeGeometry", "<DistanceFilter algo='@algorithm' distance='3'/>");
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    EXPECT_EQ(algorithm->d_numCcdContacts.getValue(), 2);
}

TEST_F(CcdContactsTest, PointsOfAGeometry) {
    auto* algorithm = loadRod("2 2 20  6 2 20", "2 2 -20  6 2 5", "0 1", "distance='1' ccdContactDistance='2'", kFloor,
                              "PointGeometry");
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    const auto x = sortedX(algorithm);
    ASSERT_EQ(x.size(), 1u);  // the second point stays above
    EXPECT_NEAR(x[0], 2.0, 1e-9);
}

TEST_F(CcdContactsTest, HermiteCurves) {
    const std::string frames = "1 5 3 0 0 0 1  5 5 3 0 0 0 1  9 5 3 0 0 0 1";
    const std::string below = "1 5 -3 0 0 0 1  5 5 -3 0 0 0 1  9 5 -3 0 0 0 1";
    std::stringstream s;
    s << "<Node name='root'><Node name='rod'>"
      << "<EdgeSetTopologyContainer name='topology' position='1 5 3  5 5 3  9 5 3' edges='0 1  1 2'/>"
      << "<MechanicalObject name='state' template='Rigid3d' position='" << frames << "' rest_position='" << below
      << "'/>"
      << "<HermiteEdgeGeometry name='geometry' mstate='@state' topology='@topology'/></Node>" << kFloor
      << "<ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' distance='1' "
         "ccdContactDistance='0.5'/></Node>";
    root = SceneLoaderXML::loadFromMemory("testscene", s.str().c_str());
    ASSERT_NE(root, nullptr);
    root->init(sofa::core::execparams::defaultInstance());
    auto* algorithm = dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    const auto x = sortedX(algorithm);
    ASSERT_EQ(x.size(), 3u);
    EXPECT_NEAR(x[0], 1.0, 1e-6);
    EXPECT_NEAR(x[1], 5.0, 1e-6);
    EXPECT_NEAR(x[2], 9.0, 1e-6);
}

// The surface moves too: its predicted positions are, like those of the rod, its rest positions.
class CcdContactsMovingSurfaceTest : public CcdContactsTest {
public:
    static std::string floorGoingTo(const std::string& predicted, bool broadPhase) {
        std::stringstream s;
        s << "<Node name='surface'>"
          << "<TriangleSetTopologyContainer name='topology' position='0 0 0  10 0 0  0 10 0  10 10 0' "
             "triangles='0 1 2  1 3 2'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0  0 10 0  10 10 0' rest_position='"
          << predicted << "'/>"
          << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
          << (broadPhase ? "<AABBBroadPhase name='broadPhase' geometry='@geometry' nbox='4 4 2'/>" : "") << "</Node>";
        return s.str();
    }
};

TEST_F(CcdContactsMovingSurfaceTest, ASurfaceThatWouldCrossARodAtRestGivesPairs) {
    for (bool broadPhase : {false, true}) {
        auto* algorithm = loadRod("1 5 20  9 5 20", "1 5 20  9 5 20", "0 1", "distance='3' ccdContactDistance='2'",
                                  floorGoingTo("0 0 40  10 0 40  0 10 40  10 10 40", broadPhase));
        ASSERT_NE(algorithm, nullptr);
        predict(algorithm);
        const auto x = sortedX(algorithm);
        ASSERT_EQ(x.size(), 2u) << "broad phase " << broadPhase;
        EXPECT_NEAR(x[0], 1.0, 1e-6);
        EXPECT_NEAR(x[1], 9.0, 1e-6);
        for (const auto& pair : algorithm->d_output.getValue()) {
            EXPECT_NEAR(pair.first->getPosition()[2], 20.0, 1e-9);  // both at their current positions
            EXPECT_NEAR(pair.second->getPosition()[2], 0.0, 1e-9);
        }
        sofa::simulation::node::unload(root);
        root.reset();
    }
}

TEST_F(CcdContactsMovingSurfaceTest, NoPairWhenTheRodAndTheSurfaceMoveTogether) {
    auto* algorithm = loadRod("1 5 5  9 5 5", "1 5 -995  9 5 -995", "0 1", "distance='3' ccdContactDistance='2'",
                              floorGoingTo("0 0 -1000  10 0 -1000  0 10 -1000  10 10 -1000", true));
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    EXPECT_EQ(algorithm->d_output.getValue().size(), 0u);
}

TEST_F(CcdContactsMovingSurfaceTest, NoPairWhenTheSurfaceLeavesThePathOfTheRod) {
    // the rod reaches z = 0 half-way, when the floor has already gone 50 aside
    auto* algorithm = loadRod("1 5 20  9 5 20", "1 5 -20  9 5 -20", "0 1", "distance='3' ccdContactDistance='0.5'",
                              floorGoingTo("100 0 0  110 0 0  100 10 0  110 10 0", true));
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    EXPECT_EQ(algorithm->d_output.getValue().size(), 0u);
}

TEST_F(CcdContactsMovingSurfaceTest, ThePairHoldsThePointOfTheSurfaceThatIsMet) {
    // a point falls from (15, 5, 10) to (15, 5, -10) while the floor slides by 20 along x: they meet at t = 0.5, where
    // the floor has slid by 10, so the material point met is the one that is now at x = 5
    auto* algorithm = loadRod("15 5 10", "15 5 -10", "", "distance='3' ccdContactDistance='0.1' ccdTolerance='0.01'",
                              floorGoingTo("20 0 0  30 0 0  20 10 0  30 10 0", true), "PointGeometry");
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 1u);
    const auto met = output[0].second->getPosition();
    EXPECT_NEAR(met[0], 5.0, 0.3);  // the time of impact is conservative: up to 1 % of the gap early, plus 0.1
    EXPECT_NEAR(met[1], 5.0, 1e-6);
    EXPECT_NEAR(met[2], 0.0, 1e-9);
}

TEST_F(CcdContactsMovingSurfaceTest, ASlowRodAndASlowSurfaceCanMeet) {
    // each moves by 0.8, less than distance - ccdContactDistance = 1, but toward each other: 1.6
    auto* algorithm = loadRod("1 5 3.2  9 5 3.2", "1 5 2.4  9 5 2.4", "0 1", "distance='3' ccdContactDistance='2'",
                              floorGoingTo("0 0 0.8  10 0 0.8  0 10 0.8  10 10 0.8", true));
    ASSERT_NE(algorithm, nullptr);
    predict(algorithm);
    EXPECT_EQ(algorithm->d_numCcdContacts.getValue(), 2);
}

class CcdContactsLoopTest : public CcdContactsTest {
public:
    void doSetUp() override {
        this->loadPlugins({"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic",
                           "Sofa.Component.AnimationLoop", "Sofa.Component.Constraint.Lagrangian.Solver",
                           "Sofa.Component.ODESolver.Backward", "Sofa.Component.LinearSolver.Iterative",
                           "Sofa.Component.Mass", "CollisionAlgorithm"});
    }

    // a point 5 above the floor falling at 1000 per second, one step of 0.01 s: free position 5 below
    ClosestProximityAlgorithm* loadFallingPoint(const std::string& loop, const std::string& options) {
        std::stringstream s;
        s << "<Node name='root' dt='0.01' gravity='0 0 0'>" << loop << "<CollisionLoop/>"
          << "<Node name='rod'><EulerImplicitSolver/><CGLinearSolver iterations='25' tolerance='1e-12' "
             "threshold='1e-12'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='5 5 5' velocity='0 0 -1000'/>"
          << "<UniformMass totalMass='1'/>"
          << "<PointGeometry name='geometry' mstate='@state'/></Node>" << kFloor
          << "<ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' distance='1' "
          << options << "/></Node>";
        root = SceneLoaderXML::loadFromMemory("testscene", s.str().c_str());
        if (!root) return nullptr;
        sofa::simulation::node::initRoot(root.get());
        return dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
    }
};

TEST_F(CcdContactsLoopTest, ThePairIsAddedInTheStepOfTheMotion) {
    const std::string loop = "<FreeMotionAnimationLoop/><BlockGaussSeidelConstraintSolver/>";
    for (bool contacts : {true, false}) {
        auto* algorithm = loadFallingPoint(loop, contacts ? "ccdContacts='true' ccdContactDistance='0.5'" : "");
        ASSERT_NE(algorithm, nullptr);
        sofa::simulation::node::animate(root.get(), 0.01);
        EXPECT_EQ(algorithm->d_output.getValue().size(), contacts ? 1u : 0u);
        EXPECT_EQ(algorithm->d_numCcdContacts.getValue(), contacts ? 1 : 0);
        sofa::simulation::node::unload(root);
        root.reset();
    }
}

TEST_F(CcdContactsLoopTest, IgnoredWithAMessageWithoutAFreeMotionLoop) {
    EXPECT_MSG_EMIT(Error);
    auto* algorithm = loadFallingPoint("<DefaultAnimationLoop/>", "ccdContacts='true' ccdContactDistance='0.5'");
    ASSERT_NE(algorithm, nullptr);
    sofa::simulation::node::animate(root.get(), 0.01);
    EXPECT_EQ(algorithm->d_numCcdContacts.getValue(), 0);
}

// A long edge crosses the plane of the triangle 0.1 away from its side, far from its ends and from its middle: every
// point of the edge examined first is much farther from the surface than the accepted distance.
TEST_F(ClosestProximityAlgorithmTest, ProjectiveFindsTheContactOfALongEdge) {
    const std::vector<std::pair<std::string, std::string>> edges = {{"-0.1 -6 -7", "-0.1 34 33"},
                                                                    {"-0.1 34 33", "-0.1 -6 -7"}};
    for (const char* broadPhase :
         {"", "<AABBBroadPhase nbox='4 4 4' geometry='@geometry'/>", "<BVHBroadPhase geometry='@geometry'/>"})
        for (bool filter : {false, true})
            for (const auto& [a, b] : edges) {
                std::string scene = makeScene(a, b, filter ? "" : "distance='0.3'");
                scene.insert(scene.find("</Node><ClosestProximityAlgorithm"), broadPhase);
                if (filter) scene.insert(scene.rfind("</Node>"), "<DistanceFilter algo='@algorithm' distance='0.3'/>");
                root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
                ASSERT_NE(root, nullptr);
                root->init(sofa::core::execparams::defaultInstance());
                auto* algorithm = dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
                ASSERT_NE(algorithm, nullptr);
                algorithm->doDetection();
                const auto& output = algorithm->d_output.getValue();
                const std::string setting =
                    std::string(broadPhase) + (filter ? " with a filter, from " : ", from ") + a;
                EXPECT_EQ(output.size(), 1u) << setting;
                if (output.size() == 1)
                    EXPECT_LT((output[0].first->getPosition() - output[0].second->getPosition()).norm(), 0.3)
                        << setting;
                sofa::simulation::node::unload(root);
                root.reset();
            }
}

// The triangle closest to the edge has no radius and its gap is refused; the other one is farther but thick.
TEST_F(ClosestProximityAlgorithmTest, ProjectiveKeepsAPairWhoseGapIsAccepted) {
    std::string scene = makeScene("0 0 0", "4 0 0", "");
    const std::string positions = "0 1 -5  4 1 -5  2 1 5  0 -2 -5  4 -2 -5  2 -2 5";
    const std::string surface =
        "<Node name='surface'><TriangleSetTopologyContainer name='topology' triangles='0 1 2  3 4 5' position='" +
        positions + "'/><MechanicalObject name='state' template='Vec3d' position='" + positions +
        "'/>"
        "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
        "<RadiusProfile name='radius' geometry='@geometry' radii='0 0 0 1.9 1.9 1.9'/>";
    const auto begin = scene.find("<Node name='surface'>");
    scene.replace(begin, scene.find("</Node><ClosestProximityAlgorithm") - begin, surface);
    scene.insert(scene.rfind("</Node>"),
                 "<DistanceFilter algo='@algorithm' distance='0.5' radius2='@surface/radius'/>");
    root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
    ASSERT_NE(root, nullptr);
    root->init(sofa::core::execparams::defaultInstance());
    auto* algorithm = dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();
    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 1u);
    EXPECT_NEAR(output[0].second->getPosition()[1], -2, 1e-12);
}

namespace {
/// Accepts the pairs whose first point has at least the abscissa `minX`; the proximities must exist.
class MinAbscissaFilter : public sofa::collisionalgorithm::BaseAlgorithm::BaseFilter {
public:
    SOFA_CLASS(MinAbscissaFilter, BaseFilter);
    double minX = 0.0;
    bool accept(const sofa::collisionalgorithm::BaseProximity::SPtr& from,
                const sofa::collisionalgorithm::BaseProximity::SPtr& dest) const override {
        EXPECT_NE(from, nullptr);
        EXPECT_NE(dest, nullptr);
        return from != nullptr && dest != nullptr && from->getPosition()[0] >= minX;
    }
};
}  // namespace

// The edge goes up from its first end, whose surroundings the filter refuses: the pair is the lowest accepted one.
TEST_F(ClosestProximityAlgorithmTest, ProjectiveFollowsTheFiltersThatDoNotLimitTheDistance) {
    auto* algorithm = load("1 1 0.5", "5 1 4.5", "distance='10'");
    ASSERT_NE(algorithm, nullptr);
    const auto filter = sofa::core::objectmodel::New<MinAbscissaFilter>();
    filter->minX = 2.3;
    algorithm->addFilter(filter);
    algorithm->doDetection();
    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 1u);
    EXPECT_NEAR(output[0].first->getPosition()[0], 2.3, 0.05);
}

TEST_F(ClosestProximityAlgorithmTest, ProjectiveGivesTheFiltersOnlyExistingProximities) {
    auto* algorithm = load("1 1 0.5", "5 1 4.5", "");
    ASSERT_NE(algorithm, nullptr);
    algorithm->d_distance.setValue(std::numeric_limits<double>::infinity());
    const auto filter = sofa::core::objectmodel::New<MinAbscissaFilter>();
    filter->minX = 100;
    algorithm->addFilter(filter);
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_output.getValue().size(), 0u);
}

namespace {

/// A point, or an edge of two points, near a surface given by its vertices and its triangles
std::string nearSurface(const std::string& points, const std::string& vertices, const std::string& triangles,
                        const std::string& broadPhase, const std::string& options) {
    const bool edge = std::count(points.begin(), points.end(), ' ') > 2;
    return "<Node name='root'><Node name='rod'>" +
           (edge ? "<EdgeSetTopologyContainer name='topology' position='" + points + "' edges='0 1'/>"
                 : std::string()) +
           "<MechanicalObject name='state' template='Vec3d' position='" + points + "'/>" +
           (edge ? "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>"
                 : "<PointGeometry name='geometry' mstate='@state'/>") +
           "</Node><Node name='surface'><TriangleSetTopologyContainer name='topology' position='" + vertices +
           "' triangles='" + triangles + "'/><MechanicalObject name='state' template='Vec3d' position='" + vertices +
           "'/><TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>" + broadPhase +
           "</Node><ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' " +
           options + "/></Node>";
}

/// Two faces that meet along the axis y in a groove, one twice as steep as the other
const std::string GROOVE = "0 -5 0  0 5 0  5 0 5  -5 0 2.5", FACES = "0 2 1  0 1 3";

double length(const sofa::collisionalgorithm::BaseProximity::SPtr& a,
              const sofa::collisionalgorithm::BaseProximity::SPtr& b) {
    return (a->getPosition() - b->getPosition()).norm();
}

}  // namespace

TEST_F(ClosestProximityAlgorithmTest, AllPairsGivesBothFacesOfAGrooveTheClosestFirst) {
    ClosestProximityAlgorithm* algorithm =
        loadScene(nearSurface("0.1 0 1", GROOVE, FACES, "", "allPairs='true' distance='1'"));
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();

    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 2u);
    EXPECT_EQ(output[0].first, output[1].first);                                          // the same sample
    EXPECT_NEAR(length(output[0].first, output[0].second), 0.9 / std::sqrt(2.0), 1e-12);  // plane z = x
    EXPECT_NEAR(length(output[1].first, output[1].second), 2.1 / std::sqrt(5.0), 1e-12);  // plane z = -x / 2
}

TEST_F(ClosestProximityAlgorithmTest, AllPairsStopsAtTheDistance) {
    ClosestProximityAlgorithm* algorithm =
        loadScene(nearSurface("0.1 0 1", GROOVE, FACES, "", "allPairs='true' distance='0.7'"));
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();
    ASSERT_EQ(algorithm->d_output.getValue().size(), 1u);
}

TEST_F(ClosestProximityAlgorithmTest, AllPairsTakesTheSamplesOfAnEdge) {
    ClosestProximityAlgorithm* algorithm =
        loadScene(nearSurface("0.1 -1 1  0.1 1 1", GROOVE, FACES, "", "allPairs='true' distance='1' samples='2'"));
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();

    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 4u);
    EXPECT_EQ(output[0].first, output[1].first);
    EXPECT_NE(output[1].first, output[2].first);
    EXPECT_EQ(output[2].first, output[3].first);
    EXPECT_NEAR(output[0].first->getPosition()[1], -0.5, 1e-12);
    EXPECT_NEAR(output[2].first->getPosition()[1], 0.5, 1e-12);
}

// Whatever the broad phase, the pairs are those of a loop over every triangle.
TEST_F(ClosestProximityAlgorithmTest, AllPairsMatchesAnExhaustiveSearch) {
    const int n = 12;
    std::stringstream vertices, triangles;
    for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++) vertices << i << " " << j << " " << std::sin(1.3 * i) * std::cos(0.9 * j) << "  ";
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            const int a = i * (n + 1) + j, b = a + n + 1;
            triangles << a << " " << b << " " << a + 1 << "  " << b << " " << b + 1 << " " << a + 1 << "  ";
        }
    const double distance = 1.5;
    for (const std::string broadPhase : {"", "<AABBBroadPhase nbox='5 5 5'/>", "<BVHBroadPhase/>"}) {
        std::size_t total = 0;
        for (int k = 0; k < 40; k++) {
            std::stringstream point;
            point << 6 + 7 * std::sin(1.0 + 2.1 * k) << " " << 6 + 7 * std::cos(0.4 * k) << " " << 1.8 * std::sin(k);
            ClosestProximityAlgorithm* algorithm = loadScene(nearSurface(point.str(), vertices.str(), triangles.str(),
                                                                         broadPhase, "allPairs='true' distance='1.5'"));
            ASSERT_NE(algorithm, nullptr);
            algorithm->doDetection();

            std::vector<double> expected, found;
            const auto project = sofa::collisionalgorithm::Operations::Project::Operation::get(algorithm->l_dest);
            const sofa::type::Vec3 p = algorithm->l_from->getPosition(0);
            for (auto it = algorithm->l_dest->begin(); !it->end(); it++) {
                const double d = (project(p, it->element()).prox->getPosition() - p).norm();
                if (d < distance) expected.push_back(d);
            }
            std::sort(expected.begin(), expected.end());
            const auto& output = algorithm->d_output.getValue();
            for (unsigned i = 0; i < output.size(); i++) found.push_back(length(output[i].first, output[i].second));
            ASSERT_EQ(found.size(), expected.size()) << broadPhase << " point " << k;
            for (std::size_t i = 0; i < found.size(); i++) EXPECT_NEAR(found[i], expected[i], 1e-12);
            total += found.size();
        }
        EXPECT_GT(total, 200u);  // otherwise the comparison says nothing
    }
}

TEST_F(ClosestProximityAlgorithmTest, AllPairsWithoutADistanceIsRefused) {
    EXPECT_MSG_EMIT(Error);
    ClosestProximityAlgorithm* algorithm = loadScene(nearSurface("0.1 0 1", GROOVE, FACES, "", "allPairs='true'"));
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_output.getValue().size(), 1u);  // the closest one, as without the option
}

// The sum over the triangles needs to know which ones share an edge.
TEST_F(ClosestProximityAlgorithmTest, AllPairsReportsAMeshWhoseTrianglesCannotBeAddedUp) {
    const std::string options = "allPairs='true' distance='1'";
    const auto detect = [&](const std::string& vertices, const std::string& triangles, const std::string& more) {
        ClosestProximityAlgorithm* algorithm = loadScene(nearSurface("0.1 0 1", vertices, triangles, "", more));
        ASSERT_NE(algorithm, nullptr);
        algorithm->doDetection();
        algorithm->doDetection();
    };
    {
        EXPECT_MSG_NOEMIT(Warning, Error);
        detect(GROOVE, FACES, options);
        detect(GROOVE + "  0 -5 0  0 5 0", "0 2 1  4 5 3", "distance='1'");  // one pair: no sum
    }
    {
        SCOPED_TRACE("vertices given twice");
        EXPECT_MSG_EMIT(Warning);
        detect(GROOVE + "  0 -5 0  0 5 0", "0 2 1  4 5 3", options);
    }
    {
        SCOPED_TRACE("triangle given twice");
        EXPECT_MSG_EMIT(Warning);
        detect(GROOVE, FACES + "  1 0 2", options);
    }
    {
        SCOPED_TRACE("vertices on a line");
        EXPECT_MSG_EMIT(Warning);
        detect(GROOVE + "  0 0 0", FACES + "  0 4 1", options);
    }
}

namespace {

/// The two faces of GROOVE upside down: a ridge along the axis y, at the height 0
const std::string RIDGE = "0 -5 0  0 5 0  5 0 -5  -5 0 -2.5";

bool onEdge(const sofa::collisionalgorithm::BaseProximity::SPtr& p) {
    return p->getProximityType() == sofa::collisionalgorithm::ProximityType::Edge;
}

}  // namespace

// Both ends are far from the faces, and the samples too: the ridge is between them.
TEST_F(ClosestProximityAlgorithmTest, WholeEdgesGivesTheRidgeThatAnEdgeCrossesOnce) {
    const std::string rod = "-1 0.3 0.2  1.5 0.3 0.2";
    ClosestProximityAlgorithm* algorithm =
        loadScene(nearSurface(rod, RIDGE, FACES, "", "allPairs='true' wholeEdges='true' samples='0' distance='0.5'"));
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();

    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 1u);
    EXPECT_TRUE(onEdge(output[0].first) && onEdge(output[0].second));
    EXPECT_NEAR((output[0].first->getPosition() - sofa::type::Vec3(0, 0.3, 0.2)).norm(), 0.0, 1e-12);
    EXPECT_NEAR((output[0].second->getPosition() - sofa::type::Vec3(0, 0.3, 0)).norm(), 0.0, 1e-12);
}

TEST_F(ClosestProximityAlgorithmTest, WholeEdgesGivesEachNodeOnceAndTheSamplesAskedFor) {
    for (const int samples : {0, 1, 3}) {
        std::string scene =
            nearSurface("-1 0 0.3  0 0 0.3  1 0 0.3", "-9 -9 0  9 -9 0  0 9 0", "0 1 2", "",
                        "allPairs='true' wholeEdges='true' distance='0.5' samples='" + std::to_string(samples) + "'");
        scene.replace(scene.find("edges='0 1'"), 11, "edges='0 1 1 2'");
        ClosestProximityAlgorithm* algorithm = loadScene(scene);
        ASSERT_NE(algorithm, nullptr);
        algorithm->doDetection();

        std::vector<double> x;
        for (const auto& pair : algorithm->d_output.getValue()) x.push_back(pair.first->getPosition()[0]);
        std::sort(x.begin(), x.end());
        ASSERT_EQ(x.size(), 3u + 2u * samples);
        for (std::size_t i = 1; i < x.size(); i++) EXPECT_GT(x[i] - x[i - 1], 0.1);
        EXPECT_EQ(x.front(), -1.0);
        EXPECT_EQ(x.back(), 1.0);
    }
}

// Whatever the broad phase, the edges found are those of a loop over every edge of the surface.
TEST_F(ClosestProximityAlgorithmTest, WholeEdgesMatchesAnExhaustiveSearch) {
    using sofa::type::Vec3;
    const int n = 8;
    std::stringstream vertices, triangles;
    for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++) vertices << i << " " << j << " " << std::sin(1.3 * i) * std::cos(0.9 * j) << "  ";
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            const int a = i * (n + 1) + j, b = a + n + 1;
            triangles << a << " " << b << " " << a + 1 << "  " << b << " " << b + 1 << " " << a + 1 << "  ";
        }
    const auto distanceBetween = [](Vec3 a, Vec3 b, const Vec3& c, const Vec3& d) {  // by successive projections
        double s = 0.5, t = 0.5;
        const auto on = [](const Vec3& p, const Vec3& from, const Vec3& to) {
            return std::min(1.0, std::max(0.0, dot(p - from, to - from) / (to - from).norm2()));
        };
        for (int k = 0; k < 3000; k++) {
            t = on(a + (b - a) * s, c, d);
            s = on(c + (d - c) * t, a, b);
        }
        return (a + (b - a) * s - c - (d - c) * t).norm();
    };
    for (const std::string broadPhase : {"", "<AABBBroadPhase nbox='5 5 5'/>", "<BVHBroadPhase/>"}) {
        std::size_t total = 0;
        for (int k = 0; k < 30; k++) {
            std::stringstream points;
            for (int e = 0; e < 2; e++)
                points << 4 + 5 * std::sin(1.0 + 2.1 * k + 0.4 * e) << " " << 4 + 5 * std::cos(0.4 * k - 0.3 * e) << " "
                       << 1.8 * std::sin(k + e) << "  ";
            ClosestProximityAlgorithm* algorithm =
                loadScene(nearSurface(points.str(), vertices.str(), triangles.str(), broadPhase,
                                      "allPairs='true' wholeEdges='true' samples='0' distance='0.8'"));
            ASSERT_NE(algorithm, nullptr);
            algorithm->doDetection();

            std::vector<double> expected, found;
            const auto rod = algorithm->l_from->begin()->element()->pointElements();
            const Vec3 a = rod[0]->getP0()->getPosition(), b = rod[1]->getP0()->getPosition();
            const auto& meshEdges = algorithm->l_dest->edgeElements();
            for (auto it = meshEdges.cbegin(); it != meshEdges.cend(); it++) {
                const auto& edge = *it;
                const double d = distanceBetween(a, b, edge->getP0()->getPosition(), edge->getP1()->getPosition());
                if (d < 0.8) expected.push_back(d);
            }
            for (const auto& pair : algorithm->d_output.getValue())
                if (onEdge(pair.second)) found.push_back(length(pair.first, pair.second));
            std::sort(expected.begin(), expected.end());
            std::sort(found.begin(), found.end());
            ASSERT_EQ(found.size(), expected.size()) << broadPhase << " edge " << k;
            for (std::size_t i = 0; i < found.size(); i++) EXPECT_NEAR(found[i], expected[i], 1e-6);
            total += found.size();
        }
        EXPECT_GT(total, 60u);  // otherwise the comparison says nothing
    }
}

TEST_F(ClosestProximityAlgorithmTest, WholeEdgesIsRefusedWithoutAllPairsOrEdges) {
    const std::string edge = "-1 0.3 0.2  1.5 0.3 0.2";
    for (const auto& [points, options] :
         {std::make_pair(edge, "wholeEdges='true' distance='0.5'"),
          std::make_pair(std::string("0 0.3 0.2"), "allPairs='true' wholeEdges='true' distance='0.5'")}) {
        SCOPED_TRACE(options);
        EXPECT_MSG_EMIT(Error);
        ClosestProximityAlgorithm* algorithm = loadScene(nearSurface(points, RIDGE, FACES, "", options));
        ASSERT_NE(algorithm, nullptr);
        algorithm->doDetection();
        for (const auto& pair : algorithm->d_output.getValue()) EXPECT_FALSE(onEdge(pair.second));
    }
}

TEST_F(ClosestProximityAlgorithmTest, WholeEdgesFollowsTheFilters) {
    ClosestProximityAlgorithm* algorithm = loadScene(nearSurface(
        "-1 0.3 0.2  1.5 0.3 0.2", RIDGE, FACES, "", "allPairs='true' wholeEdges='true' samples='0' distance='0.5'"));
    ASSERT_NE(algorithm, nullptr);
    const auto filter = sofa::core::objectmodel::New<MinAbscissaFilter>();
    algorithm->addFilter(filter);
    filter->minX = -0.1;
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_output.getValue().size(), 1u);
    filter->minX = 0.1;
    algorithm->doDetection();
    EXPECT_EQ(algorithm->d_output.getValue().size(), 0u);
}
