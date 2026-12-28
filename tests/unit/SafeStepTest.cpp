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
    const Vec3 distant(300, -200, -1000);
    EXPECT_EQ(ccd::safeStep(rod, {distant, distant}, FLOOR, {distant, distant, distant}, 0.0, 0.1), 1.0);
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

TEST(SafeStepTest, ADegenerateTriangleIsASegmentOrAPoint) {
    std::mt19937 gen(9);
    const auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    const auto v = [&] { return Vec3(u(-1, 1), u(-1, 1), u(-1, 1)); };
    for (int n = 0; n < 3000; n++) {
        const Vec3 a = v(), b = v(), p = v() * 3.0;
        const double along = u(0, 1);
        const double expected = ccd::segmentSegmentDistance(p, p, a, b);
        const std::array<Tri, 4> flat = {Tri{a, a, b}, Tri{a, b, b}, Tri{a, b, a}, Tri{a, b, a + (b - a) * along}};
        for (const Tri& t : flat)
            ASSERT_NEAR(ccd::pointTriangleDistance(p, t[0], t[1], t[2]), expected, 1e-7) << "configuration " << n;
        ASSERT_NEAR(ccd::pointTriangleDistance(p, a, a, a), (p - a).norm(), 1e-12);
        // the motion to the middle of the segment is limited
        const Vec3 d = ((a + b) * 0.5 - p) * 2.0;
        for (const Tri& t : flat) ASSERT_LT(ccd::safeStep({p}, {d}, t, STILL, 0.0, 0.1), 0.5) << "configuration " << n;
    }
}

TEST(SafeStepTest, ATriangleWithTwoVerticesAlmostTogetherIsASegment) {
    std::mt19937 gen(13);
    const auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    const auto v = [&] { return Vec3(u(-1, 1), u(-1, 1), u(-1, 1)); };
    for (int n = 0; n < 100000; n++) {
        const Vec3 a = v(), b = a + v() * std::pow(10.0, -u(8, 17)), c = v(), p = v() * 3.0;
        const double expected = ccd::segmentSegmentDistance(p, p, a, c);
        ASSERT_NEAR(ccd::pointTriangleDistance(p, a, b, c), expected, 1e-7) << "configuration " << n;
        ASSERT_NEAR(ccd::pointTriangleDistance(p, c, a, b), expected, 1e-7) << "configuration " << n;
    }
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

TEST(SafeStepTest, AnEndThatDoesNotMoveDoesNotKeepTheOtherBehind) {
    std::mt19937 gen(5);
    const auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    const Tri tri = {Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(0, 10, 0)};
    for (int n = 0; n < 1000; n++) {
        // the round-off of the heights of the end at rest is not a motion, even when the triangle turns slightly
        const double z = u(-0.1, -0.001), turn = n % 2 ? u(-1e-9, 1e-9) : 0.0;
        const std::vector<Vec3> points = {Vec3(2, 2, z), Vec3(4, 2, z)};
        EXPECT_TRUE(ccd::onlyComesOut(points, {Vec3(), Vec3(0, 0, 3)}, tri, {Vec3(), Vec3(0, 0, -turn), Vec3()})) << z;
    }
}

TEST(SafeStepTest, ATriangleThatTurnsInsideOutIsNotOneThatDoesNotTurn) {
    // stretched along x by 1 - 2 t, along y by 1 + 2 t: the normal starts along z, with a null derivative, and flips
    const Tri tri = {Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 1, 0)}, dtri = {Vec3(), Vec3(-2, 0, 0), Vec3(0, 2, 0)};
    EXPECT_FALSE(ccd::onlyComesOut({Vec3(0.1, 0.1, -1)}, {Vec3(0, 0, 3)}, tri, dtri));
    EXPECT_TRUE(ccd::onlyComesOut({Vec3(0.1, 0.1, -1)}, {Vec3(0, 0, 3)}, tri, STILL));
}

TEST(SafeStepTest, WhatOnlyComesOutDoesNotGoBackBehind) {
    std::mt19937 gen(3);
    const auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    const auto v = [&](double a) { return Vec3(u(-a, a), u(-a, a), u(-a, a)); };
    int out = 0, stays = 0, wrong = 0, refused = 0, still = 0;  // out and stays: with a triangle that turns
    for (int n = 0; n < 40000; n++) {
        // one time out of two, the triangle does not turn; one time out of four, the first end does not move
        const bool turns = n % 2;
        const Vec3 translation = v(1);
        const Tri tri = {v(1), v(1), v(1)},
                  dtri = turns ? Tri{v(1), v(1), v(1)} : Tri{translation, translation, translation};
        const std::vector<Vec3> points = {v(2), v(2)}, moves = {n % 4 < 2 ? dtri[0] : v(3), v(3)};
        // (height of the point s of the segment at the time t, not normalized)
        const auto height = [&](double s, double t) {
            const Vec3 a = tri[0] + dtri[0] * t, b = tri[1] + dtri[1] * t, c = tri[2] + dtri[2] * t;
            const Vec3 p = (points[0] + moves[0] * t) * (1.0 - s) + (points[1] + moves[1] * t) * s;
            return dot(p - a, cross(b - a, c - a));
        };
        const bool behind = height(0, 0) < 0.0 && height(1, 0) < 0.0;
        const bool accepted = ccd::onlyComesOut(points, moves, tri, dtri);
        if (accepted && !behind) wrong++;
        if (!behind) continue;
        bool front = false, back = false;
        for (int i = 0; i <= 4; i++) {
            bool above = false;
            for (int k = 0; k <= 60; k++) {
                const double h = height(i / 4.0, k / 60.0);
                back |= above && h < -1e-12;
                above |= h > 1e-12;
            }
            front |= above;
        }
        if (accepted) {
            wrong += back;
            if (turns) (front ? out : stays)++;
        } else if (!turns) {
            still++;  // the heights are linear: whatever the two ends do, nothing goes back behind
        } else {
            refused++;
        }
    }
    EXPECT_EQ(wrong, 0);
    EXPECT_EQ(still, 0);
    EXPECT_GT(out, 300);
    EXPECT_GT(stays, 300);
    EXPECT_GT(refused, 500);
}

TEST(SafeStepTest, TheSegmentIsCutWhereItCrossesThePlane) {
    std::mt19937 gen(17);
    const auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    const auto v = [&](double a) { return Vec3(u(-a, a), u(-a, a), u(-a, a)); };
    int cut = 0, whole = 0;
    for (int n = 0; n < 20000; n++) {
        const Tri tri = {v(1), v(1), v(1)}, dtri = {v(1), v(1), v(1)};
        const std::array<Vec3, 2> x = {v(3), v(3)}, dx = {v(3), v(3)};
        const Vec3 normal = cross(tri[1] - tri[0], tri[2] - tri[0]);
        const double h0 = dot(x[0] - tri[0], normal), h1 = dot(x[1] - tri[0], normal);
        if (h0 * h1 >= 0.0) continue;
        const double s = h0 / (h0 - h1) + (h0 < 0.0 ? -1e-7 : 1e-7);  // just behind: it still crosses the triangle
        if (s < 0.0 || s > 1.0) continue;
        const Vec3 middle = x[0] * (1.0 - s) + x[1] * s, dMiddle = dx[0] * (1.0 - s) + dx[1] * s;
        const int back = h0 < 0.0 ? 0 : 1, front = 1 - back;
        const bool free = ccd::onlyComesOut({x[back], middle}, {dx[back], dMiddle}, tri, dtri);
        const double expected = free ? ccd::safeStep({middle, x[front]}, {dMiddle, dx[front]}, tri, dtri, 0.05, 0.1)
                                     : ccd::safeStep({x[0], x[1]}, {dx[0], dx[1]}, tri, dtri, 0.05, 0.1);
        EXPECT_NEAR(ccd::safeStepInFront(x, dx, tri, dtri, 0.05, 0.1), expected, 1e-4) << "configuration " << n;
        if (expected < 1.0) (free ? cut : whole)++;
    }
    EXPECT_GT(cut, 100);
    EXPECT_GT(whole, 100);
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
    // the middle of a cubic Hermite curve goes down by L / 8 * (10 + 10) = 15 at the full step
    EXPECT_NEAR(turned, (2.0 - 0.65) / 15.0, 1e-9);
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

TEST_F(LargestSafeStepTest, ATriangleThatComesFromAnotherCellIsFound) {
    // the wall slides by 80 while it goes up by 10: the triangle that decides starts in another cell, more than
    // 2 away. It stops the point earlier than those that start under it: its gap at the start, hence the tolerance, is
    // larger
    const auto stepWith = [&](const std::string& broadPhase) {
        load(points("9.2 5.1 1"), wall(10, broadPhase));
        displace<Vec3Types>("dest", {Vec3(80, 0, 10)});
        displace<Vec3Types>("from", {Vec3()});
        return step(0.5, 0.01);
    };
    const double all = stepWith("");
    EXPECT_GT(all, 0.03);
    EXPECT_LT(all, 0.04);  // 0.0445 for the triangles that start under the point
    for (const char* method : {"0", "2"})
        EXPECT_EQ(stepWith("<AABBBroadPhase name='broadPhase' geometry='@geometry' nbox='10 10 1' method='" +
                           std::string(method) + "'/>"),
                  all)
            << "method " << method;
}

TEST_F(LargestSafeStepTest, APlateThatTurnsDoesNotPassOverAPoint) {
    // a closed plate, its vertices on straight lines: the point starts behind the triangle that it meets from the front
    const std::vector<std::array<Vec3, 9>> cases = {
        {Vec3(9.23419, 12.3763, -0.044069), Vec3(14.2399, 6.89936, -10.9016), Vec3(14.2399, 10.5623, -3.06709),
         Vec3(10.577, 6.89936, 3.03646), Vec3(10.577, 10.5623, 10.871), Vec3(13.4565, 5.50555, -10.9016),
         Vec3(13.4565, 9.16845, -3.06709), Vec3(9.79355, 5.50555, 3.03646), Vec3(9.79355, 9.16845, 10.871)},
        {Vec3(-3.07935, -3.83755, -0.409498), Vec3(-26.7042, -4.04657, 18.7397), Vec3(-26.7042, -16.0478, 4.95393),
         Vec3(-14.703, -4.04657, 7.7167), Vec3(-14.703, -16.0478, -6.06904), Vec3(-25.3257, -2.94427, 18.7397),
         Vec3(-25.3257, -14.9455, 4.95393), Vec3(-13.3244, -2.94427, 7.7167), Vec3(-13.3244, -14.9455, -6.06904)},
        {Vec3(3.66219, 13.5601, -0.282442), Vec3(-3.07616, 7.66275, -4.71543), Vec3(-3.07616, 14.9925, -6.71209),
         Vec3(-10.4059, 7.66275, 8.78106), Vec3(-10.4059, 14.9925, 6.7844), Vec3(-2.87649, 6.3131, -4.71543),
         Vec3(-2.87649, 13.6428, -6.71209), Vec3(-10.2062, 6.3131, 8.78106), Vec3(-10.2062, 13.6428, 6.7844)},
        {Vec3(9.08525, -2.31751, -0.506623), Vec3(20.2201, -9.68033, -2.7874), Vec3(20.2201, -0.106236, -14.1408),
         Vec3(10.646, -9.68033, 6.95079), Vec3(10.646, -0.106236, -4.40266), Vec3(21.3555, -10.6541, -2.7874),
         Vec3(21.3555, -1.08005, -14.1408), Vec3(11.7814, -10.6541, 6.95079), Vec3(11.7814, -1.08005, -4.40266)}};
    const std::string plate =
        "<Node name='dest'><TriangleSetTopologyContainer name='topology' position='0 0 -1  10 0 -1  0 10 -1  10 10 -1  "
        "0 0 0  10 0 0  0 10 0  10 10 0' triangles='0 2 1  1 2 3  4 5 6  5 7 6  0 1 4  1 5 4  2 6 3  3 6 7  0 4 2  "
        "2 4 6  1 3 5  3 7 5'/><MechanicalObject name='state' template='Vec3d' position='@topology.position'/>"
        "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/></Node>";
    for (const auto& c : cases) {
        std::stringstream p;
        p.precision(12);
        p << c[0];
        load(points(p.str()), plate);
        displace<Vec3Types>("from", {Vec3()});
        displace<Vec3Types>("dest", std::vector<Vec3>(c.begin() + 1, c.end()));
        const double part = step();
        double closest = 1e9;
        const auto vertex = [&](unsigned i, double t) {
            return Vec3(i % 2 ? 10 : 0, i / 2 % 2 ? 10 : 0, i / 4 ? 0 : -1) + c[1 + i] * t;
        };
        const unsigned faces[12][3] = {{0, 2, 1}, {1, 2, 3}, {4, 5, 6}, {5, 7, 6}, {0, 1, 4}, {1, 5, 4},
                                       {2, 6, 3}, {3, 6, 7}, {0, 4, 2}, {2, 4, 6}, {1, 3, 5}, {3, 7, 5}};
        for (int k = 0; k <= 1000; k++)
            for (const auto& f : faces) {
                const double t = part * k / 1000.0;
                closest = std::min(closest,
                                   ccd::pointTriangleDistance(c[0], vertex(f[0], t), vertex(f[1], t), vertex(f[2], t)));
            }
        EXPECT_GT(closest, 0.5) << c[0];
    }
}

TEST_F(LargestSafeStepTest, ACurveAcrossTheSurfaceComesOut) {
    // half of the curve is behind the wall: only the other half is stopped
    load(
        "<EdgeSetTopologyContainer name='topology' position='2.2 3.1 -2  8.2 3.1 2' edges='0 1'/>"
        "<MechanicalObject name='state' template='Rigid3d' position='2.2 3.1 -2 0 0 0 1  8.2 3.1 2 0 0 0 1'/>"
        "<HermiteEdgeGeometry name='geometry' mstate='@state' topology='@topology'/>",
        wall(10));
    displace<Vec3Types>("dest", {Vec3()});
    displace<Rigid>("from", {Rigid::Deriv(Vec3(0, 0, 5), Vec3())});
    EXPECT_EQ(step(), 1.0);
    displace<Rigid>("from", {Rigid::Deriv(Vec3(0, 0, -5), Vec3())});
    EXPECT_LT(step(), 0.4);  // the half in front is still stopped
}

TEST_F(LargestSafeStepTest, AnEdgeAcrossTheSurfaceComesOut) {
    // the last ones cross the wall at a vertex, on a side and on a diagonal of its triangles
    for (const char* body : {"2.2 3.1 -2  8.2 3.1 1", "2.2 3.1 1  8.2 3.1 -2", "2 3 -2  6.5 3 1", "2 3.4 -2  6.5 3.4 1",
                             "2.3 3.4 -2  7.1 3.4 1"}) {
        load(edges(body, "0 1"), wall(10));
        displace<Vec3Types>("dest", {Vec3()});
        displace<Vec3Types>("from", {Vec3(0, 0, 5)});
        EXPECT_EQ(step(), 1.0) << body;
        displace<Vec3Types>("from", {Vec3(0, 0, -5)});
        EXPECT_LT(step(), 0.1) << body;  // the end in front, 1 above the wall, is still stopped
    }
}

TEST_F(LargestSafeStepTest, WithoutGeometryNothingIsLimited) {
    EXPECT_EQ(
        Operations::TimeOfImpact::largestSafeStep(nullptr, nullptr, sofa::core::vec_id::write_access::dx, 0.5, 0.1),
        1.0);
}
