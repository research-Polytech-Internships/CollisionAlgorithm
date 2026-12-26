// The part of a motion that keeps a fraction of the distance to a surface: safeStep and largestSafeStep.
#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/operations/TimeOfImpact.h>
#include <CollisionAlgorithm/toolbox/TimeOfImpact.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/helper/accessor.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <random>
#include <sstream>

using namespace sofa::collisionalgorithm;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;
using sofa::type::Vec3;
namespace ccd = toolbox::ccd;
typedef std::array<Vec3, 3> Tri;

namespace {

const Tri FLOOR = {Vec3(-1, -1, 0), Vec3(1, -1, 0), Vec3(0, 1, 0)};
const Tri STILL = {Vec3(0, 0, 0), Vec3(0, 0, 0), Vec3(0, 0, 0)};

}  // namespace

TEST(SafeStepTest, APointStraightDownStopsAtTheKeptFractionOfItsGap) {
    // from 1 to -1, stopped at 0.2 + 0.1 * (1 - 0.2)
    EXPECT_NEAR(ccd::safeStep({Vec3(0, 0, 1)}, {Vec3(0, 0, -2)}, FLOOR, STILL, 0.2, 0.1), (1.0 - 0.28) / 2.0, 1e-12);
    // even with a motion that is huge compared with the gap
    EXPECT_NEAR(ccd::safeStep({Vec3(0, 0, 1)}, {Vec3(0, 0, -2e6)}, FLOOR, STILL, 0.2, 0.1), (1.0 - 0.28) / 2.0e6,
                1e-15);
    // a triangle that comes to the point is the same thing
    const Tri up = {Vec3(0, 0, 2), Vec3(0, 0, 2), Vec3(0, 0, 2)};
    EXPECT_NEAR(ccd::safeStep({Vec3(0, 0, 1)}, {Vec3(0, 0, 0)}, FLOOR, up, 0.2, 0.1), (1.0 - 0.28) / 2.0, 1e-12);
}

TEST(SafeStepTest, WhatDoesNotComeCloserIsNotLimited) {
    const std::vector<Vec3> rod = {Vec3(-0.3, -0.5, 0.01), Vec3(0.3, -0.5, 0.01)};
    // sliding along the face, over many times the gap
    EXPECT_EQ(ccd::safeStep(rod, {Vec3(500, 300, 0), Vec3(500, 300, 0)}, FLOOR, STILL, 0.0, 0.1), 1.0);
    // so close that the gap is one part in a million of the motion
    const std::vector<Vec3> close = {Vec3(-0.3, -0.5, 1e-4), Vec3(0.3, -0.5, 1e-4)};
    EXPECT_EQ(ccd::safeStep(close, {Vec3(100, 0, 0), Vec3(100, 0, 0)}, FLOOR, STILL, 0.0, 0.1), 1.0);
    // moving away, passing beside, moving with the triangle, not moving
    EXPECT_EQ(ccd::safeStep(rod, {Vec3(0, 0, 9), Vec3(1, 0, 9)}, FLOOR, STILL, 0.0, 0.1), 1.0);
    EXPECT_EQ(ccd::safeStep({Vec3(5, 0, 1)}, {Vec3(0, 0, -2)}, FLOOR, STILL, 0.0, 0.1), 1.0);
    const Vec3 far(300, -200, -1000);
    EXPECT_EQ(ccd::safeStep(rod, {far, far}, FLOOR, {far, far, far}, 0.0, 0.1), 1.0);
    EXPECT_EQ(ccd::safeStep(rod, {Vec3(), Vec3()}, FLOOR, STILL, 0.0, 0.1), 1.0);
}

TEST(SafeStepTest, AnElementUnderTheMinimumDistanceIsKeptFromTheSurfaceItself) {
    // it can go away, and come closer, but not reach the surface; it never blocks the whole step
    EXPECT_EQ(ccd::safeStep({Vec3(0, 0, 0.1)}, {Vec3(0, 0, 1)}, FLOOR, STILL, 0.2, 0.1), 1.0);
    EXPECT_NEAR(ccd::safeStep({Vec3(0, 0, 0.1)}, {Vec3(0, 0, -1)}, FLOOR, STILL, 0.2, 0.1), 0.09, 1e-12);
    // through the triangle already: there is no distance to keep
    EXPECT_EQ(
        ccd::safeStep({Vec3(0, 0, 0.1), Vec3(0, 0, -0.1)}, {Vec3(0, 0, -1), Vec3(0, 0, -1)}, FLOOR, STILL, 0.0, 0.1),
        1.0);
}

TEST(SafeStepTest, TheKeptDistanceHoldsAllAlongRandomMotions) {
    std::mt19937 gen(5);
    const auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    const auto v = [&](double a) { return Vec3(u(-a, a), u(-a, a), u(-a, a)); };
    int limited = 0, broken = 0, timid = 0;
    for (int n = 0; n < 6000; n++) {
        const Vec3 common = v(n % 3 == 0 ? 20.0 : 0.0);
        std::vector<Vec3> points(1 + n % 4), moves(points.size());
        for (Vec3& p : points) p = v(1);
        for (Vec3& d : moves) d = common + v(2);
        Tri tri, dtri;
        for (Vec3& p : tri) p = v(1);
        for (Vec3& d : dtri) d = common + v(1);
        const double minDistance = 0.02, kept = 0.1;
        const double t = ccd::safeStep(points, moves, tri, dtri, minDistance, kept);
        ASSERT_GE(t, 0.0);
        ASSERT_LE(t, 1.0);

        // each segment on its own: all of them keep their part
        bool closeToTheLimit = false;
        for (std::size_t i = 0; i < std::max<std::size_t>(1, points.size() - 1); i++) {
            std::vector<Vec3> p = {points[i]}, d = {moves[i]};
            if (points.size() > 1) {
                p.push_back(points[i + 1]);
                d.push_back(moves[i + 1]);
            }
            const auto distance = [&](double at) { return ccd::polylineTriangleClosest(p, d, tri, dtri, at).distance; };
            const double start = distance(0.0);
            const double floor = start > minDistance ? minDistance : 0.0;
            for (int k = 0; k <= 200; k++)
                if (distance(t * k / 200.0) < floor + kept * (start - floor) - 1e-9) {
                    broken++;
                    break;
                }
            closeToTheLimit |= distance(t) < floor + 0.35 * (start - floor);
        }
        if (t < 1.0) {
            limited++;
            timid += !closeToTheLimit;
        }
    }
    EXPECT_EQ(broken, 0);
    EXPECT_EQ(timid, 0);  // a step is only cut when the distance does become small
    EXPECT_GT(limited, 1000);
    EXPECT_LT(limited, 5000);
}

// ---- on geometries ----

class LargestSafeStepTest : public BaseSimulationTest {
public:
    typedef sofa::defaulttype::Vec3Types Vec3Types;
    typedef sofa::defaulttype::Rigid3Types Rigid;

    Node::SPtr root;
    BaseGeometry *from = nullptr, *dest = nullptr;

    void doSetUp() override {
        loadPlugins(
            {"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm"});
    }
    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
    }

    /// `n` x `n` squares of side 1 in the plane z = 0
    static std::string wall(int n, const std::string& more = "") {
        std::stringstream pos, tri;
        for (int j = 0; j <= n; j++)
            for (int i = 0; i <= n; i++) pos << i << " " << j << " 0  ";
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++) {
                const int a = j * (n + 1) + i, c = a + (n + 1);
                tri << a << " " << a + 1 << " " << c << "  " << a + 1 << " " << c + 1 << " " << c << "  ";
            }
        return "<Node name='dest'><TriangleSetTopologyContainer name='topology' position='" + pos.str() +
               "' triangles='" + tri.str() + "'/><MechanicalObject name='state' template='Vec3d' position='" +
               pos.str() + "'/><TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>" + more +
               "</Node>";
    }

    void load(const std::string& body, const std::string& surface) {
        if (root) sofa::simulation::node::unload(root);
        const std::string scene = "<Node name='root'><Node name='from'>" + body + "</Node>" + surface + "</Node>";
        root = SceneLoaderXML::loadFromMemory("scene", scene.c_str());
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        from = dynamic_cast<BaseGeometry*>(root->getChild("from")->getObject("geometry"));
        dest = dynamic_cast<BaseGeometry*>(root->getChild("dest")->getObject("geometry"));
        ASSERT_NE(from, nullptr);
        ASSERT_NE(dest, nullptr);
    }

    /// Writes the displacements of a state; those of all its points with a single value
    template <class DataTypes>
    void displace(const char* node, std::vector<typename DataTypes::Deriv> values) {
        auto* state =
            dynamic_cast<sofa::core::behavior::MechanicalState<DataTypes>*>(root->getChild(node)->getObject("state"));
        ASSERT_NE(state, nullptr);
        if (values.size() == 1) values.resize(state->getSize(), values[0]);
        auto dx = sofa::helper::getWriteOnlyAccessor(*state->write(sofa::core::vec_id::write_access::dx));
        dx.resize(values.size());
        for (std::size_t i = 0; i < values.size(); i++) dx[i] = values[i];
    }

    double step(double minDistance = 0.5, double kept = 0.1) const {
        return Operations::TimeOfImpact::largestSafeStep(from, dest, sofa::core::vec_id::write_access::dx, minDistance,
                                                         kept);
    }

    void displaceFromBehind(const Vec3& d) {
        load(points("2.2 3.1 -0.2  2.2 3.1 -5"), wall(10));
        displace<Vec3Types>("dest", {Vec3()});
        displace<Vec3Types>("from", {d});
    }

    static std::string points(const std::string& positions) {
        return "<MechanicalObject name='state' template='Vec3d' position='" + positions +
               "'/><PointGeometry name='geometry' mstate='@state'/>";
    }
    static std::string edges(const std::string& positions, const std::string& edges) {
        return "<EdgeSetTopologyContainer name='topology' position='" + positions + "' edges='" + edges +
               "'/><MechanicalObject name='state' template='Vec3d' position='" + positions +
               "'/><EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>";
    }
};

TEST_F(LargestSafeStepTest, TheFirstPointThatArrivesDecides) {
    for (const std::string broadPhase :
         {"", "<AABBBroadPhase name='broadPhase' geometry='@geometry' nbox='4 4 1'/>",
          "<AABBBroadPhase name='broadPhase' geometry='@geometry' nbox='4 4 1' method='2'/>"}) {
        SCOPED_TRACE(broadPhase);
        load(points("2.2 3.1 5  7.4 6.3 3"), wall(10, broadPhase));
        displace<Vec3Types>("dest", {Vec3()});
        displace<Vec3Types>("from", {Vec3(0, 0, -100)});
        EXPECT_NEAR(step(), (3.0 - 0.75) / 100.0, 1e-12);  // 0.5 + 0.1 * (3 - 0.5)
        // the wall comes too
        displace<Vec3Types>("dest", {Vec3(0, 0, 100)});
        EXPECT_NEAR(step(), (3.0 - 0.75) / 200.0, 1e-12);
        // both move together, or nothing moves
        displace<Vec3Types>("dest", {Vec3(0, 0, -100)});
        EXPECT_EQ(step(), 1.0);
        displace<Vec3Types>("dest", {Vec3()});
        displace<Vec3Types>("from", {Vec3()});
        EXPECT_EQ(step(), 1.0);
    }
}

TEST_F(LargestSafeStepTest, TheKeptFractionHoldsWhenTheMotionStopsJustShortOfTheMinimumDistance) {
    load(points("2.2 3.1 5"), wall(10));
    displace<Vec3Types>("dest", {Vec3()});
    displace<Vec3Types>("from", {Vec3(0, 0, -4.4)});  // to 0.6, where 0.5 + 0.1 * 4.5 is wanted
    EXPECT_NEAR(step(), (5.0 - 0.95) / 4.4, 1e-12);
}

TEST_F(LargestSafeStepTest, AnEdgeWhoseEndsPassBesideTheWallIsSeen) {
    load(edges("-3 5 2  13 5 2", "0 1"), wall(10));
    displace<Vec3Types>("dest", {Vec3()});
    displace<Vec3Types>("from", {Vec3(0, 0, -40)});
    EXPECT_NEAR(step(), (2.0 - 0.65) / 40.0, 1e-12);
}

TEST_F(LargestSafeStepTest, ACurveGivenByFramesMovesWithTheirRotations) {
    // straight along x, 2 above the wall; the frames turn around y without moving: the curve dips between them
    const std::string body =
        "<EdgeSetTopologyContainer name='topology' position='2 5 2  8 5 2' edges='0 1'/>"
        "<MechanicalObject name='state' template='Rigid3d' position='2 5 2 0 0 0 1  8 5 2 0 0 0 1'/>"
        "<HermiteEdgeGeometry name='geometry' mstate='@state' topology='@topology'/>";
    load(body, wall(10));
    displace<Vec3Types>("dest", {Vec3()});
    displace<Rigid>("from", {Rigid::Deriv(Vec3(0, 0, -100), Vec3())});
    EXPECT_NEAR(step(), (2.0 - 0.65) / 100.0, 1e-9);
    displace<Rigid>("from", {Rigid::Deriv(Vec3(), Vec3(0, 10, 0)), Rigid::Deriv(Vec3(), Vec3(0, -10, 0))});
    const double turned = step();
    EXPECT_GT(turned, 0.0);
    EXPECT_LT(turned, 1.0);
}

TEST_F(LargestSafeStepTest, OnlyTheFrontOfATriangleStopsAnElement) {
    // the vertices of the wall turn counterclockwise seen from z > 0: what is behind can come back
    displaceFromBehind(Vec3(0, 0, 100));
    EXPECT_EQ(step(), 1.0);
    // an edge with one end under the level of the wall, beside it, is above the wall
    load(edges("-3 5 -0.5  13 5 7.5", "0 1"), wall(10));
    displace<Vec3Types>("dest", {Vec3()});
    displace<Vec3Types>("from", {Vec3(0, 0, -100)});
    EXPECT_GT(step(), 0.0);
    EXPECT_LT(step(), 0.01);  // it is 1 above the border
    // level with the wall, beside it: not behind
    load(points("-4 5 0"), wall(10));
    displace<Vec3Types>("dest", {Vec3()});
    displace<Vec3Types>("from", {Vec3(10, 0, 0)});
    EXPECT_NEAR(step(), (4.0 - 0.85) / 10.0, 1e-12);
}

TEST_F(LargestSafeStepTest, WithoutGeometryNothingIsLimited) {
    EXPECT_EQ(
        Operations::TimeOfImpact::largestSafeStep(nullptr, nullptr, sofa::core::vec_id::write_access::dx, 0.5, 0.1),
        1.0);
}
