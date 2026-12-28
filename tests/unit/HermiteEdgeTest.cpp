#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <CollisionAlgorithm/geometry/HermiteEdgeGeometry.h>
#include <CollisionAlgorithm/toolbox/HermiteEdgeToolBox.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <cmath>
#include <random>
#include <sstream>

using namespace sofa::collisionalgorithm;
using sofa::collisionalgorithm::toolbox::HermiteEdgeToolBox;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;
using sofa::type::Quatd;
using sofa::type::Vec3;
using Frames = HermiteEdgeToolBox::Frames;
using RigidDeriv = sofa::defaulttype::Rigid3dTypes::Deriv;

namespace {

Frames makeFrames(const Vec3& c0, const Quatd& q0, const Vec3& c1, const Quatd& q1, double scale = 1.0) {
    Frames f;
    f.c0 = c0;
    f.c1 = c1;
    f.e0 = q0.rotate(Vec3(1, 0, 0));
    f.e1 = q1.rotate(Vec3(1, 0, 0));
    f.length = (c1 - c0).norm();
    f.u = (c1 - c0) / f.length;
    f.scale = scale;
    return f;
}

// A bent pair of frames: the second one is turned by 50 degrees about Z and lifted
// rotation by the angle |w| about the axis w, as a quaternion (the world-frame rotation of a Rigid3 Deriv)
Quatd rotation(const Vec3& w) {
    const double angle = w.norm();
    if (angle < 1e-300) return Quatd(0, 0, 0, 1);
    const Vec3 axis = w / angle;
    const double s = std::sin(0.5 * angle);
    return Quatd(axis[0] * s, axis[1] * s, axis[2] * s, std::cos(0.5 * angle));
}

Frames bentFrames() {
    return makeFrames(Vec3(0, 0, 0), Quatd::fromEuler(0, 0, 0.1), Vec3(8, 3, 1), Quatd::fromEuler(0.2, 0.3, 0.9));
}

}  // namespace

TEST(HermiteEdgeToolBoxTest, StraightFramesGiveAStraightSegment) {
    const Frames f = makeFrames(Vec3(0, 0, 0), Quatd(0, 0, 0, 1), Vec3(10, 0, 0), Quatd(0, 0, 0, 1));
    for (double t : {0.0, 0.25, 0.5, 0.8, 1.0}) {
        const Vec3 p = HermiteEdgeToolBox::position(f, t);
        EXPECT_NEAR(p[0], 10.0 * t, 1e-12);
        EXPECT_NEAR(p[1], 0.0, 1e-12);
        EXPECT_NEAR(p[2], 0.0, 1e-12);
        EXPECT_NEAR(HermiteEdgeToolBox::derivative(f, t)[0], 10.0, 1e-12);
    }
    // closest point of a point beside the segment
    EXPECT_NEAR(HermiteEdgeToolBox::closestParameter(f, Vec3(3, 2, 0)), 0.3, 1e-9);
    EXPECT_NEAR(HermiteEdgeToolBox::closestParameter(f, Vec3(-4, 2, 0)), 0.0, 1e-12);
    EXPECT_NEAR(HermiteEdgeToolBox::closestParameter(f, Vec3(14, 2, 0)), 1.0, 1e-12);
}

TEST(HermiteEdgeToolBoxTest, CurveGoesThroughTheFramesAndLeavesAlongTheirAxis) {
    const Frames f = bentFrames();
    EXPECT_NEAR((HermiteEdgeToolBox::position(f, 0.0) - f.c0).norm(), 0.0, 1e-12);
    EXPECT_NEAR((HermiteEdgeToolBox::position(f, 1.0) - f.c1).norm(), 0.0, 1e-12);
    const Vec3 d0 = HermiteEdgeToolBox::derivative(f, 0.0), d1 = HermiteEdgeToolBox::derivative(f, 1.0);
    EXPECT_NEAR((d0.normalized() - f.e0).norm(), 0.0, 1e-12);
    EXPECT_NEAR((d1.normalized() - f.e1).norm(), 0.0, 1e-12);
    EXPECT_NEAR(d0.norm(), f.length, 1e-12);
}

TEST(HermiteEdgeToolBoxTest, DerivativesAreConsistentWithFiniteDifferences) {
    const Frames f = bentFrames();
    const double h = 1e-6;
    for (double t : {0.1, 0.5, 0.9}) {
        const Vec3 d = (HermiteEdgeToolBox::position(f, t + h) - HermiteEdgeToolBox::position(f, t - h)) / (2 * h);
        EXPECT_NEAR((d - HermiteEdgeToolBox::derivative(f, t)).norm(), 0.0, 1e-6);
        const Vec3 dd = (HermiteEdgeToolBox::derivative(f, t + h) - HermiteEdgeToolBox::derivative(f, t - h)) / (2 * h);
        EXPECT_NEAR((dd - HermiteEdgeToolBox::secondDerivative(f, t)).norm(), 0.0, 1e-5);
    }
}

TEST(HermiteEdgeToolBoxTest, ClosestParameterMatchesAnExhaustiveSearch) {
    const Frames f = bentFrames();
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> dist(-6.0, 14.0);
    for (int n = 0; n < 200; n++) {
        const Vec3 P(dist(gen), dist(gen) - 4.0, dist(gen) - 4.0);
        const double t = HermiteEdgeToolBox::closestParameter(f, P);
        double best = 1e30;
        for (int i = 0; i <= 20000; i++)
            best = std::min(best, (HermiteEdgeToolBox::position(f, i / 20000.0) - P).norm());
        EXPECT_LE(t, 1.0);
        EXPECT_GE(t, 0.0);
        EXPECT_NEAR((HermiteEdgeToolBox::position(f, t) - P).norm(), best, 1e-4) << "P=" << P;
    }
}

TEST(HermiteEdgeToolBoxTest, JacobianMatchesFiniteDifferences) {
    // the displacement of C(t) along n for a small motion of the frames (centres, and rotations about the world axes)
    // must be the dot product of the Jacobian rows with that motion
    const Vec3 c0(0, 0, 0), c1(8, 3, 1);
    const Quatd q0 = Quatd::fromEuler(0, 0, 0.1), q1 = Quatd::fromEuler(0.2, 0.3, 0.9);
    const Vec3 n = Vec3(0.3, -0.5, 0.8).normalized();
    const double t = 0.37, h = 1e-6;

    RigidDeriv row0, row1;
    HermiteEdgeToolBox::jacobian(makeFrames(c0, q0, c1, q1), t, n, 1.0, row0, row1);

    auto along = [&](const Vec3& dc0, const Vec3& w0, const Vec3& dc1, const Vec3& w1, double eps) {
        const Quatd r0 = rotation(w0 * eps) * q0;
        const Quatd r1 = rotation(w1 * eps) * q1;
        return dot(n, HermiteEdgeToolBox::position(makeFrames(c0 + dc0 * eps, r0, c1 + dc1 * eps, r1), t));
    };
    const Vec3 zero(0, 0, 0);
    for (int k = 0; k < 3; k++) {
        Vec3 axis(0, 0, 0);
        axis[k] = 1;
        auto central = [&](auto&& move) { return (move(h) - move(-h)) / (2 * h); };
        EXPECT_NEAR(central([&](double e) { return along(axis, zero, zero, zero, e); }), row0.getVCenter()[k], 1e-6)
            << "dc0 " << k;
        EXPECT_NEAR(central([&](double e) { return along(zero, zero, axis, zero, e); }), row1.getVCenter()[k], 1e-6)
            << "dc1 " << k;
        EXPECT_NEAR(central([&](double e) { return along(zero, axis, zero, zero, e); }), row0.getVOrientation()[k],
                    1e-6)
            << "w0 " << k;
        EXPECT_NEAR(central([&](double e) { return along(zero, zero, zero, axis, e); }), row1.getVOrientation()[k],
                    1e-6)
            << "w1 " << k;
    }
}

TEST(HermiteEdgeToolBoxTest, VelocityMatchesFiniteDifferences) {
    const Vec3 c0(0, 0, 0), c1(8, 3, 1);
    const Quatd q0 = Quatd::fromEuler(0, 0, 0.1), q1 = Quatd::fromEuler(0.2, 0.3, 0.9);
    const double t = 0.6, h = 1e-6;
    const RigidDeriv v0(Vec3(0.3, -0.2, 0.5), Vec3(0.1, 0.4, -0.3)), v1(Vec3(-0.6, 0.1, 0.2), Vec3(0.2, -0.1, 0.5));

    auto moved = [&](double eps) {
        const Quatd r0 = rotation(v0.getVOrientation() * eps) * q0;
        const Quatd r1 = rotation(v1.getVOrientation() * eps) * q1;
        return HermiteEdgeToolBox::position(makeFrames(c0 + v0.getVCenter() * eps, r0, c1 + v1.getVCenter() * eps, r1),
                                            t);
    };
    const Vec3 fd = (moved(h) - moved(-h)) / (2 * h);
    const Vec3 v = HermiteEdgeToolBox::velocity(makeFrames(c0, q0, c1, q1), t, v0, v1);
    EXPECT_NEAR((fd - v).norm(), 0.0, 1e-6);
}

namespace {

// Three Rigid3d frames along a bent line; their edges as Hermite curves, a plane z = 0 below as a triangle surface
std::string makeScene(const std::string& options) {
    std::stringstream scene;
    scene
        << "<Node name='root'><Node name='rod'>"
        << "<EdgeSetTopologyContainer name='topology' position='0 0 3  8 0 3  16 4 3' edges='0 1  1 2'/>"
        << "<MechanicalObject name='state' template='Rigid3d' position='0 0 3 0 0 0.19866933 0.98006658  "
           "8 0 3 0 0 0.19866933 0.98006658  16 4 3 0 0 0.47942554 0.87758256'/>"
        << "<HermiteEdgeGeometry name='geometry' mstate='@state' topology='@topology'/>"
        << "</Node><Node name='surface'>"
        << "<TriangleSetTopologyContainer name='topology' position='-10 -10 0  30 -10 0  -10 20 0' triangles='0 1 2'/>"
        << "<MechanicalObject name='state' template='Vec3d' position='-10 -10 0  30 -10 0  -10 20 0'/>"
        << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
        << "<ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' " << options
        << "/>"
        << "</Node>";
    return scene.str();
}

}  // namespace

class HermiteEdgeGeometryTest : public BaseSimulationTest {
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

    ClosestProximityAlgorithm* load(const std::string& scene) {
        root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        if (!root) return nullptr;
        root->init(sofa::core::execparams::defaultInstance());
        return dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
    }
};

TEST_F(HermiteEdgeGeometryTest, OneCurvePerEdgeAndOnePairEach) {
    auto* algorithm = load(makeScene("distance='50'"));
    ASSERT_NE(algorithm, nullptr);
    auto* geometry = dynamic_cast<HermiteEdgeGeometry<sofa::defaulttype::Rigid3dTypes>*>(
        root->getChild("rod")->getObject("geometry"));
    ASSERT_NE(geometry, nullptr);
    EXPECT_EQ(geometry->hermiteElements().size(), 2u);

    algorithm->doDetection();
    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 2u);

    // each pair is at the closest approach of its curve to the plane z = 0: the point of the curve with the smallest z
    for (unsigned e = 0; e < 2; e++) {
        const auto& hermite = geometry->hermiteElements()[e];
        const Frames f = hermite->frames();
        double best = 1e30;
        for (int i = 0; i <= 20000; i++) best = std::min(best, HermiteEdgeToolBox::position(f, i / 20000.0)[2]);
        EXPECT_NEAR(output[e].first->getPosition()[2], best, 1e-5) << "curve " << e;
        EXPECT_NEAR(output[e].second->getPosition()[2], 0.0, 1e-9);
    }
}

TEST_F(HermiteEdgeGeometryTest, PointElementsAreTheFrameCentres) {
    ASSERT_NE(load(makeScene("")), nullptr);
    auto* geometry = dynamic_cast<HermiteEdgeGeometry<sofa::defaulttype::Rigid3dTypes>*>(
        root->getChild("rod")->getObject("geometry"));
    ASSERT_NE(geometry, nullptr);
    ASSERT_EQ(geometry->getSize(), 3u);
    EXPECT_NEAR((geometry->getPosition(1) - Vec3(8, 0, 3)).norm(), 0.0, 1e-12);
    EXPECT_NEAR((geometry->getPosition(2) - Vec3(16, 4, 3)).norm(), 0.0, 1e-12);
}

TEST_F(HermiteEdgeGeometryTest, EdgeOutsideTheStateBuildsNothing) {
    EXPECT_MSG_EMIT(Error);  // the geometry says what is wrong
    std::string scene = makeScene("");
    const std::string bad = "edges='0 1  1 2'";
    scene.replace(scene.find(bad), bad.size(), "edges='0 1  1 7'");
    ASSERT_NE(load(scene), nullptr);
    auto* geometry = dynamic_cast<HermiteEdgeGeometry<sofa::defaulttype::Rigid3dTypes>*>(
        root->getChild("rod")->getObject("geometry"));
    ASSERT_NE(geometry, nullptr);
    EXPECT_EQ(geometry->hermiteElements().size(), 0u);
}

TEST_F(HermiteEdgeGeometryTest, CurvedCurveContactIsNotMissedByTheMidpointPrefilter) {
    // The two frames are close (chord half-length 1) but the curve leaves them along +Y with long tangents, so it
    // bulges far from the chord midpoint. A surface is placed only under the bulge: the midpoint is far from it, but
    // the curve touches it.
    std::stringstream scene;
    scene << "<Node name='root'><Node name='rod'>"
          << "<EdgeSetTopologyContainer name='topology' position='-1 0 10  1 0 10' edges='0 1'/>"
          << "<MechanicalObject name='state' template='Rigid3d' position='-1 0 10 0 0 0.70710678 0.70710678  "
             "1 0 10 0 0 0.70710678 0.70710678'/>"
          << "<HermiteEdgeGeometry name='geometry' mstate='@state' topology='@topology' tangentScale='100'/>"
          << "</Node><Node name='surface'>"
          << "<TriangleSetTopologyContainer name='topology' position='-10 10 9.5  10 10 9.5  -10 20 9.5  10 20 9.5' "
             "triangles='0 1 2  1 3 2'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='-10 10 9.5  10 10 9.5  -10 20 9.5  10 20 9.5'/>"
          << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
          << "<AABBBroadPhase name='broadphase' geometry='@geometry' isStatic='true' method='2' nbox='3 3 1'/>"
          << "</Node>"
          << "<ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@surface/geometry' distance='1'/>"
          << "<DistanceFilter name='filter' algo='@algorithm' distance='1'/>"
          << "</Node>";

    auto* algorithm = load(scene.str());
    ASSERT_NE(algorithm, nullptr);
    algorithm->doDetection();

    const auto& output = algorithm->d_output.getValue();
    ASSERT_EQ(output.size(), 1u);
    EXPECT_NEAR(output[0].first->getPosition()[2], 10.0, 1e-9);
    EXPECT_NEAR(output[0].second->getPosition()[2], 9.5, 1e-9);
}

// Sphere-swept volumes (toolbox/SweptSphere.h) against brute force
#include <CollisionAlgorithm/toolbox/SweptSphere.h>

#include <random>

namespace {

namespace swept = sofa::collisionalgorithm::toolbox::swept;
using sofa::type::Vec3;

struct SweptRandom {
    std::mt19937 generator{7};
    double value(double a, double b) {
        return std::uniform_real_distribution<double>(a, b)(generator);
    }
    Vec3 vector(double h) {
        // drawn one by one: the order of evaluation of the arguments of a call depends on the compiler
        const double z = value(-h, h), y = value(-h, h), x = value(-h, h);
        return Vec3(x, y, z);
    }
    swept::Segment segment() {
        const Vec3 a = vector(5), chord = vector(5) + Vec3(8, 0, 0);
        return {a, a + chord, chord + vector(4), chord + vector(4), value(0.1, 1.5), value(0.1, 1.5)};
    }
};

template <class F>
double bruteMinimum(const F& f, int n) {
    double best = std::numeric_limits<double>::max();
    for (int k = 0; k <= n; k++) best = std::min(best, f(double(k) / n));
    return best;
}

TEST(SweptSphere, pointAndTriangleGapsMatchBruteForce) {
    SweptRandom random;
    double worstPoint = 0.0, worstTriangle = 0.0;
    for (int i = 0; i < 100; i++) {
        const swept::Segment s = random.segment();
        const Vec3 p = random.vector(12), q = p + random.vector(8), r = p + random.vector(8);
        auto toPoint = [&](double u) { return (s.position(u) - p).norm() - s.radius(u); };
        auto toTriangle = [&](double u) {
            const Vec3 x = s.position(u), w = swept::closestBarycentric(x, p, q, r);
            return (x - p * w[0] - q * w[1] - r * w[2]).norm() - s.radius(u);
        };
        // The value found is that of the function at the point given, hence not below the minimum; the sampling cannot
        // do better.  It may do worse, at a sharp minimum (the axis crosses the triangle).
        double point = 1e30, triangle = 1e30;
        for (const auto& m : swept::segmentPoint(s, p)) {
            point = std::min(point, m.value);
            EXPECT_NEAR(m.value, toPoint(m.u), 1e-12);
        }
        for (const auto& m : swept::segmentTriangle(s, p, q, r)) {
            triangle = std::min(triangle, m.value);
            EXPECT_NEAR(m.value, toTriangle(m.u), 1e-12);
        }
        worstPoint = std::max(worstPoint, point - bruteMinimum(toPoint, 200000));
        worstTriangle = std::max(worstTriangle, triangle - bruteMinimum(toTriangle, 200000));
    }
    std::cout << "worst error: point " << worstPoint << ", triangle " << worstTriangle << std::endl;
    EXPECT_LT(worstPoint, 1e-6);
    EXPECT_LT(worstTriangle, 1e-6);
}

TEST(SweptSphere, curveCurveGapMatchesBruteForce) {
    SweptRandom random;
    double worst = 0.0;
    for (int i = 0; i < 40; i++) {
        const swept::Segment a = random.segment(), b = random.segment();
        double found = 1e30;
        for (const auto& m : swept::segmentSegment(a, b)) found = std::min(found, m.value);
        std::vector<std::pair<Vec3, double>> onB;
        for (int k = 0; k <= 2000; k++) onB.push_back({b.position(k / 2000.0), b.radius(k / 2000.0)});
        const double truth = bruteMinimum(
            [&](double u) {
                const Vec3 x = a.position(u);
                double g = 1e30;
                for (const auto& y : onB) g = std::min(g, (x - y.first).norm() - y.second);
                return g - a.radius(u);
            },
            2000);
        // the brute force samples 2000 x 2000 points: it is above the minimum by up to ds^2 / d
        EXPECT_LE(found, truth + 1e-8);
        worst = std::max(worst, truth - found);
    }
    std::cout << "worst difference with brute force: " << worst << std::endl;
    EXPECT_LT(worst, 1e-4);
}

TEST(SweptSphere, gradientOfTheGapAccountsForTheRadiusSlope) {
    const swept::Segment s = swept::Segment::line(Vec3(0, 0, 0), Vec3(10, 0, 0), 0.5, 4.5);
    const Vec3 p(5, 6, 0);
    auto gap = [&](const Vec3& x) {
        double g = 1e30;
        for (const auto& m : swept::segmentPoint(s, x)) g = std::min(g, m.value);
        return g;
    };
    const auto m = swept::segmentPoint(s, p).front();
    const Vec3 normal = (p - s.position(m.u)).normalized();
    for (int i = 0; i < 3; i++) {
        Vec3 d(0, 0, 0);
        d[i] = 1e-5;
        EXPECT_NEAR((gap(p + d) - gap(p - d)) / 2e-5, normal[i], 1e-6);
    }
    // at the minimum the distance to the centre curve grows as fast as the radius: it is not the closest centre point
    EXPECT_NEAR(dot(s.position(m.u) - p, s.derivative(m.u).normalized()) / (s.position(m.u) - p).norm(), 0.4, 1e-6);
    EXPECT_GT(m.u, 0.7);  // the closest point of the axis is at u = 0.5
}

TEST(SweptSphere, parallelContainedAndSteepCases) {
    const swept::Segment a = swept::Segment::line(Vec3(0, 0, 0), Vec3(10, 0, 0), 1, 1);
    const swept::Segment b = swept::Segment::line(Vec3(0, 3, 0), Vec3(10, 3, 0), 1, 1);
    const auto pairs = swept::segmentSegment(a, b);
    ASSERT_EQ(pairs.size(), 2u);  // parallel: held at both ends
    EXPECT_NEAR(pairs[0].value, 1.0, 1e-9);
    EXPECT_NEAR(pairs[1].u, 1.0, 1e-9);
    const swept::Segment rod = swept::Segment::line(Vec3(2, 0.3, 0), Vec3(8, 0.3, 0), 0.5, 0.5);
    EXPECT_NEAR(swept::playInBore(rod, 0.5, a).value, 1.0 - 0.3 - 0.5, 1e-8);
    EXPECT_GE(swept::Segment::line(Vec3(0, 0, 0), Vec3(1, 0, 0), 0, 2).radiusSlope(), 1.0);
}

}  // namespace

#include <CollisionAlgorithm/proximity/SweptSurfaceProximity.h>

namespace {

using sofa::collisionalgorithm::SweptSurfaceProximity;
using Rigid = sofa::defaulttype::Rigid3dTypes;
using Quat = sofa::type::Quat<double>;

TEST(SweptSurface, jacobianAndVelocityMatchFiniteDifferences) {
    SweptRandom random;
    for (int i = 0; i < 50; i++) {
        const Vec3 c[2] = {random.vector(1), random.vector(1) + Vec3(8, 0, 0)};
        const Quat q[2] = {Quat::fromEuler(random.value(-.5, .5), random.value(-.5, .5), random.value(-.5, .5)),
                           Quat::fromEuler(random.value(-.5, .5), random.value(-.5, .5), random.value(-.5, .5))};
        const double t = random.value(0, 1), scale = 1.0;
        const Vec3 arm = random.vector(3), n = random.vector(1).normalized();
        Rigid::Deriv v[2];
        for (auto& d : v) d.getVCenter() = random.vector(1), d.getVOrientation() = random.vector(1);

        auto frames = [&](double h) {
            sofa::collisionalgorithm::HermiteEdgeElement::Frames f;
            f.c0 = c[0] + v[0].getVCenter() * h, f.c1 = c[1] + v[1].getVCenter() * h;
            Vec3* e[2] = {&f.e0, &f.e1};
            for (int k = 0; k < 2; k++) {
                const Vec3 w = v[k].getVOrientation() * h;
                const Quat dq = Quat::createQuaterFromEuler(Vec3(0, 0, 0));
                const Quat r = w.norm() > 0 ? Quat(w.normalized(), w.norm()) : dq;
                *e[k] = (r * q[k]).rotate(Vec3(1, 0, 0));
            }
            f.length = (f.c1 - f.c0).norm(), f.u = (f.c1 - f.c0) / f.length, f.scale = scale;
            return f;
        };
        auto surface = [&](double h) {  // the material point of the surface after a time h
            const Vec3 theta = (v[0].getVOrientation() * (1 - t) + v[1].getVOrientation() * t) * h;
            return Vec3(sofa::collisionalgorithm::toolbox::HermiteEdgeToolBox::position(frames(h), t) + arm +
                        cross(theta, arm));
        };
        const double h = 1e-6;
        const Vec3 numerical = (surface(h) - surface(-h)) / (2 * h);
        const Vec3 velocity = SweptSurfaceProximity::velocity(frames(0), t, arm, v[0], v[1]);
        EXPECT_LT((numerical - velocity).norm(), 1e-6);
        Rigid::Deriv r0, r1;
        SweptSurfaceProximity::jacobian(frames(0), t, arm, n, 1.0, r0, r1);
        EXPECT_NEAR(r0 * v[0] + r1 * v[1], dot(n, velocity), 1e-9);  // same power: J^T is the transpose of J
    }
}

TEST(SweptSurface, rotationBetweenOrientations) {
    const Vec3 axis = Vec3(1, 2, -1).normalized();
    const Quat a = Quat::fromEuler(0.3, -0.2, 1.0), b = Quat(axis, 0.7) * a;
    EXPECT_LT((SweptSurfaceProximity::rotationBetween(a, b) - axis * 0.7).norm(), 1e-12);
    EXPECT_LT(SweptSurfaceProximity::rotationBetween(a, a).norm(), 1e-12);
}

}  // namespace
