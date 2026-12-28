#include <CollisionAlgorithm/toolbox/TimeOfImpact.h>
#include <gtest/gtest.h>

#include <chrono>
#include <random>

namespace ccd = sofa::collisionalgorithm::toolbox::ccd;
using ccd::Vec3;
using Tri = std::array<Vec3, 3>;
using Seg = std::array<Vec3, 2>;

namespace {

const Tri kFloor = {Vec3(-1, -1, 0), Vec3(1, -1, 0), Vec3(0, 1, 0)};
const Tri kStill = {Vec3(0, 0, 0), Vec3(0, 0, 0), Vec3(0, 0, 0)};

struct Rng {
    std::mt19937 gen{12345};
    double u(double a, double b) {
        return std::uniform_real_distribution<double>(a, b)(gen);
    }
    Vec3 v(double a, double b) {
        return Vec3(u(a, b), u(a, b), u(a, b));
    }
};

}  // namespace

TEST(TimeOfImpactTest, DistanceFunctions) {
    // point above the interior, an edge and a corner of the floor triangle
    EXPECT_NEAR(ccd::pointTriangleDistance(Vec3(0, -0.5, 2), kFloor[0], kFloor[1], kFloor[2]), 2.0, 1e-12);
    EXPECT_NEAR(ccd::pointTriangleDistance(Vec3(0, -3, 0), kFloor[0], kFloor[1], kFloor[2]), 2.0, 1e-12);
    EXPECT_NEAR(ccd::pointTriangleDistance(Vec3(3, -1, 0), kFloor[0], kFloor[1], kFloor[2]), 2.0, 1e-12);
    // skew segments at distance 1
    EXPECT_NEAR(ccd::segmentSegmentDistance(Vec3(-1, 0, 0), Vec3(1, 0, 0), Vec3(0, -1, 1), Vec3(0, 1, 1)), 1.0, 1e-12);
    // parallel segments
    EXPECT_NEAR(ccd::segmentSegmentDistance(Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 2, 0), Vec3(1, 2, 0)), 2.0, 1e-12);
    // a segment that crosses the triangle is at distance 0, one that stops above it is not
    EXPECT_EQ(ccd::segmentTriangleDistance(Vec3(0, -0.5, -1), Vec3(0, -0.5, 1), kFloor[0], kFloor[1], kFloor[2]), 0.0);
    EXPECT_NEAR(ccd::segmentTriangleDistance(Vec3(0, -0.5, 0.3), Vec3(0, -0.5, 1), kFloor[0], kFloor[1], kFloor[2]),
                0.3, 1e-12);
}

TEST(TimeOfImpactTest, PointStraightDownOnAFloor) {
    // analytic: the point reaches z = 0 at t = 0.5; the result is conservative and within the tolerance
    const auto r = ccd::pointTriangle(Vec3(0, -0.4, 1), Vec3(0, 0, -2), kFloor, kStill, 0.0, 0.1);
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 0.5 + 1e-12);
    EXPECT_GE(r.t, 0.5 - 0.1 * 1.0 / 2.0 - 1e-12);  // gap0 = 1, relative speed = 2
    EXPECT_GE(r.distanceAtT, 0.0);
}

TEST(TimeOfImpactTest, PointWithSeparation) {
    // with a separation of 0.2 the impact is at z = 0.2, i.e. t = 0.4
    const auto r = ccd::pointTriangle(Vec3(0, -0.4, 1), Vec3(0, 0, -2), kFloor, kStill, 0.2, 0.05);
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 0.4 + 1e-12);
    EXPECT_GE(r.t, 0.4 - 0.05 * 0.8 / 2.0 - 1e-12);
    EXPECT_GE(r.distanceAtT, 0.2 - 1e-12);
}

TEST(TimeOfImpactTest, NoImpactCases) {
    // parallel to the floor, and aimed at the side of the triangle
    EXPECT_FALSE(ccd::pointTriangle(Vec3(0, 0, 1), Vec3(3, 0, 0), kFloor, kStill).hit);
    EXPECT_FALSE(ccd::pointTriangle(Vec3(5, 0, 1), Vec3(0, 0, -2), kFloor, kStill).hit);
    // too short to arrive
    EXPECT_FALSE(ccd::pointTriangle(Vec3(0, 0, 1), Vec3(0, 0, -0.5), kFloor, kStill).hit);
    // no motion at all
    EXPECT_FALSE(ccd::pointTriangle(Vec3(0, 0, 1), Vec3(0, 0, 0), kFloor, kStill).hit);
}

TEST(TimeOfImpactTest, AlreadyInContactIsAnImpactAtZero) {
    const auto r = ccd::pointTriangle(Vec3(0, -0.4, 0.05), Vec3(0, 0, 1), kFloor, kStill, 0.1);
    EXPECT_TRUE(r.hit);
    EXPECT_EQ(r.t, 0.0);
}

TEST(TimeOfImpactTest, MovingTriangleTowardAPoint) {
    // the triangle rises by 2 toward a fixed point at height 1: impact at t = 0.5
    const Tri rise = {Vec3(0, 0, 2), Vec3(0, 0, 2), Vec3(0, 0, 2)};
    const auto r = ccd::pointTriangle(Vec3(0, -0.4, 1), Vec3(0, 0, 0), kFloor, rise, 0.0, 0.05);
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 0.5 + 1e-12);
    EXPECT_GE(r.t, 0.5 - 0.05 * 0.5 - 1e-12);
}

TEST(TimeOfImpactTest, EdgeGrazingAFloor) {
    // an edge parallel to the floor, above its interior, falls by 2
    const Seg edge = {Vec3(-0.3, -0.5, 1), Vec3(0.3, -0.5, 1)};
    const Seg fall = {Vec3(0, 0, -2), Vec3(0, 0, -2)};
    const auto r = ccd::edgeTriangle(edge, fall, kFloor, kStill, 0.0, 0.05);
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 0.5 + 1e-12);
    EXPECT_GE(r.t, 0.5 - 0.05 * 0.5 - 1e-12);
    // the same edge shifted so that it misses the triangle
    const Seg distant = {Vec3(3, -0.5, 1), Vec3(4, -0.5, 1)};
    EXPECT_FALSE(ccd::edgeTriangle(distant, fall, kFloor, kStill).hit);
}

TEST(TimeOfImpactTest, EdgeCrossingAtTheStart) {
    const Seg through = {Vec3(0, -0.5, -1), Vec3(0, -0.5, 1)};
    const auto r = ccd::edgeTriangle(through, {Vec3(0, 0, 0), Vec3(0, 0, 0)}, kFloor, kStill);
    EXPECT_TRUE(r.hit);
    EXPECT_EQ(r.t, 0.0);
}

TEST(TimeOfImpactTest, CoplanarMotion) {
    // degenerate case: the point moves inside the plane of the triangle and reaches its side (x = 0.7 at y = -0.4)
    // at t = (3 - 0.7) / 4 = 0.575
    const auto r = ccd::pointTriangle(Vec3(3, -0.4, 0), Vec3(-4, 0, 0), kFloor, kStill, 0.0, 0.05);
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 0.575 + 1e-12);
    EXPECT_GE(r.t, 0.4);
}

// Reference: dense sampling of the step. The first sample at which the distance is <= minDistance is later than or
// equal to the true first contact, so a conservative result must be <= that sample.
namespace {
template <class Dist>
double firstContactBySampling(Dist&& dist, double minDistance, int samples) {
    for (int i = 0; i <= samples; i++) {
        const double t = double(i) / samples;
        if (dist(t) <= minDistance) return t;
    }
    return -1;
}
}  // namespace

TEST(TimeOfImpactTest, PointTriangleNoFalseNegativeOnRandomConfigurations) {
    Rng rng;
    int hits = 0, missedBySampling = 0, tooLate = 0, tooEarly = 0;
    const int N = 10000;
    for (int n = 0; n < N; n++) {
        const Vec3 p = rng.v(-1, 1), dp = rng.v(-1.5, 1.5);
        Tri tri, dtri;
        for (int k = 0; k < 3; k++) {
            tri[k] = rng.v(-1, 1);
            dtri[k] = rng.v(-1, 1);
        }
        const double minD = (n % 2) ? 0.0 : 0.03;
        const double tol = 0.1;
        const auto r = ccd::pointTriangle(p, dp, tri, dtri, minD, tol);
        auto dist = [&](double t) {
            return ccd::pointTriangleDistance(p + dp * t, tri[0] + dtri[0] * t, tri[1] + dtri[1] * t,
                                              tri[2] + dtri[2] * t);
        };
        const double ts = firstContactBySampling(dist, minD, 4000);
        if (ts >= 0) {
            if (!r.hit || r.t > ts + 1e-12) tooLate++;  // false negative or late result
        }
        if (r.hit) {
            hits++;
            if (ts < 0) missedBySampling++;  // an impact the sampling did not see (grazing, between two samples)
            // the returned time is safe: not closer than the separation, and not farther than the tolerance
            const double d0 = dist(0);
            if (r.t > 0 && (r.distanceAtT < minD - 1e-12 || r.distanceAtT > minD + tol * (d0 - minD) + 1e-9))
                tooEarly++;
        }
    }
    std::printf(
        "[ info ] %d configurations: %d impacts, %d not seen by the sampling, %d late or missed, %d out of the "
        "tolerance\n",
        N, hits, missedBySampling, tooLate, tooEarly);
    EXPECT_EQ(tooLate, 0);
    EXPECT_EQ(tooEarly, 0);
    EXPECT_GT(hits, 500);  // the test is not vacuous
    EXPECT_LT(hits, N - 500);
}

TEST(TimeOfImpactTest, EdgeTriangleNoFalseNegativeOnRandomConfigurations) {
    Rng rng;
    int hits = 0, tooLate = 0, tooEarly = 0;
    const int N = 10000;
    for (int n = 0; n < N; n++) {
        Seg e, de;
        Tri tri, dtri;
        for (int k = 0; k < 2; k++) {
            e[k] = rng.v(-1, 1);
            de[k] = rng.v(-1.5, 1.5);
        }
        for (int k = 0; k < 3; k++) {
            tri[k] = rng.v(-1, 1);
            dtri[k] = rng.v(-1, 1);
        }
        const double minD = (n % 2) ? 0.0 : 0.03;
        const double tol = 0.1;
        const auto r = ccd::edgeTriangle(e, de, tri, dtri, minD, tol);
        auto dist = [&](double t) {
            return ccd::segmentTriangleDistance(e[0] + de[0] * t, e[1] + de[1] * t, tri[0] + dtri[0] * t,
                                                tri[1] + dtri[1] * t, tri[2] + dtri[2] * t);
        };
        const double ts = firstContactBySampling(dist, minD, 4000);
        if (ts >= 0 && (!r.hit || r.t > ts + 1e-12)) tooLate++;
        if (r.hit) {
            hits++;
            const double d0 = dist(0);
            if (r.t > 0 && (r.distanceAtT < minD - 1e-12 || r.distanceAtT > minD + tol * (d0 - minD) + 1e-9))
                tooEarly++;
        }
    }
    std::printf("[ info ] %d configurations: %d impacts, %d late or missed, %d out of the tolerance\n", N, hits,
                tooLate, tooEarly);
    EXPECT_EQ(tooLate, 0);
    EXPECT_EQ(tooEarly, 0);
    EXPECT_GT(hits, 500);
    EXPECT_LT(hits, N - 500);
}

TEST(TimeOfImpactTest, CostOfARodAgainstAMesh) {
    // 70 edges of a rod against 5000 triangles, each pair tested without any pruning: an upper bound of the cost
    // (the broad phase would keep a few percent of the pairs)
    Rng rng;
    std::vector<Tri> tris(5000);
    for (auto& t : tris) {
        const Vec3 c = rng.v(-1, 1);
        for (auto& v : t) v = c + rng.v(-0.05, 0.05);
    }
    std::vector<Seg> edges(70), dedges(70);
    for (int i = 0; i < 70; i++) {
        const Vec3 c = rng.v(-1, 1);
        edges[i] = {c, c + rng.v(-0.05, 0.05)};
        dedges[i] = {Vec3(0.05, 0, 0), Vec3(0.05, 0, 0)};
    }
    const Tri still = kStill;
    int hits = 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < 70; i++)
        for (const auto& t : tris) hits += ccd::edgeTriangle(edges[i], dedges[i], t, still, 0.0, 0.1).hit;
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    std::printf("[ info ] 350000 edge-triangle tests without pruning: %.1f ms (%.3f us per test), %d impacts\n", ms,
                ms * 1000 / 350000, hits);
    SUCCEED();
}

TEST(TimeOfImpactTest, EdgeEdgeAnalyticAndRandom) {
    // two skew edges at distance 1 in z; the upper one falls by 2: contact at t = 0.5
    const Seg a = {Vec3(-1, 0, 0), Vec3(1, 0, 0)}, b = {Vec3(0, -1, 1), Vec3(0, 1, 1)};
    const Seg still = {Vec3(0, 0, 0), Vec3(0, 0, 0)}, fall = {Vec3(0, 0, -2), Vec3(0, 0, -2)};
    const auto r = ccd::edgeEdge(a, still, b, fall, 0.0, 0.05);
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 0.5 + 1e-12);
    EXPECT_GE(r.t, 0.5 - 0.05 * 0.5 - 1e-12);
    EXPECT_FALSE(ccd::edgeEdge(a, still, b, {Vec3(0, 0, -0.5), Vec3(0, 0, -0.5)}).hit);

    Rng rng;
    int hits = 0, tooLate = 0, tooEarly = 0;
    for (int n = 0; n < 10000; n++) {
        Seg e1, d1, e2, d2;
        for (int k = 0; k < 2; k++) {
            e1[k] = rng.v(-1, 1);
            d1[k] = rng.v(-1.5, 1.5);
            e2[k] = rng.v(-1, 1);
            d2[k] = rng.v(-1.5, 1.5);
        }
        const double minD = (n % 2) ? 0.0 : 0.03, tol = 0.1;
        const auto r2 = ccd::edgeEdge(e1, d1, e2, d2, minD, tol);
        auto dist = [&](double t) {
            return ccd::segmentSegmentDistance(e1[0] + d1[0] * t, e1[1] + d1[1] * t, e2[0] + d2[0] * t,
                                               e2[1] + d2[1] * t);
        };
        double ts = -1;
        for (int i = 0; i <= 4000 && ts < 0; i++)
            if (dist(i / 4000.0) <= minD) ts = i / 4000.0;
        if (ts >= 0 && (!r2.hit || r2.t > ts + 1e-12)) tooLate++;
        if (r2.hit) {
            hits++;
            if (r2.t > 0 && (r2.distanceAtT < minD - 1e-12 || r2.distanceAtT > minD + tol * (dist(0) - minD) + 1e-9))
                tooEarly++;
        }
    }
    std::printf("[ info ] edge-edge: %d impacts of 10000, %d late or missed, %d out of the tolerance\n", hits, tooLate,
                tooEarly);
    EXPECT_EQ(tooLate, 0);
    EXPECT_EQ(tooEarly, 0);
    EXPECT_GT(hits, 500);
}

TEST(TimeOfImpactTest, PolylineTriangle) {
    // a polyline of 4 points parallel to the floor, one dip in the middle: only the lowest segment reaches it
    const std::vector<Vec3> pts = {Vec3(-0.5, -0.5, 1), Vec3(-0.2, -0.5, 1), Vec3(0.2, -0.5, 1), Vec3(0.5, -0.5, 1)};
    std::vector<Vec3> d = {Vec3(0, 0, -0.5), Vec3(0, 0, -2), Vec3(0, 0, -2), Vec3(0, 0, -0.5)};
    const auto r = ccd::polylineTriangle(pts, d, kFloor, kStill, 0.0, 0.05);
    EXPECT_TRUE(r.hit);
    EXPECT_LE(r.t, 0.5 + 1e-12);
    // with the same motion applied to the ends only the polyline stays above
    std::vector<Vec3> slow(4, Vec3(0, 0, -0.5));
    EXPECT_FALSE(ccd::polylineTriangle(pts, slow, kFloor, kStill).hit);
    // single point and size mismatch
    EXPECT_TRUE(ccd::polylineTriangle({Vec3(0, -0.4, 1)}, {Vec3(0, 0, -2)}, kFloor, kStill).hit);
    EXPECT_FALSE(ccd::polylineTriangle(pts, {Vec3(0, 0, -2)}, kFloor, kStill).hit);
}

TEST(TimeOfImpactTest, PrimitivesThatMoveTogetherDoNotMeet) {
    // a common translation, large compared with the gap, does not bring them closer
    const Vec3 distant(300, -200, 1000);
    const Tri triFar = {distant, distant, distant};
    const Seg above = {Vec3(-0.3, -0.5, 0.01), Vec3(0.3, -0.5, 0.01)}, segFar = {distant, distant};
    const auto point = ccd::pointTriangle(above[0], distant, kFloor, triFar);
    const auto edge = ccd::edgeTriangle(above, segFar, kFloor, triFar);
    const auto edges = ccd::edgeEdge(above, segFar, {kFloor[0], kFloor[1]}, segFar);
    const auto polyline = ccd::polylineTriangle({above[0], above[1]}, {distant, distant}, kFloor, triFar);
    for (const auto& r : {point, edge, edges, polyline}) {
        EXPECT_FALSE(r.hit);
        EXPECT_LE(r.iterations, 2);
    }
}

TEST(TimeOfImpactTest, ACommonTranslationDoesNotHideAnImpact) {
    // random motions with and without a common translation: never later than the first contact seen by sampling
    Rng rng;
    int hits = 0, tooLate = 0;
    for (int n = 0; n < 3000; n++) {
        const Vec3 common = rng.v(-20, 20);
        std::vector<Vec3> rod(3), drod(3);
        for (int k = 0; k < 3; k++) {
            rod[k] = rng.v(-1, 1);
            drod[k] = common + rng.v(-1, 1);
        }
        Tri tri, dtri;
        for (int k = 0; k < 3; k++) {
            tri[k] = rng.v(-1, 1);
            dtri[k] = common + rng.v(-1, 1);
        }
        const auto r = ccd::polylineTriangle(rod, drod, tri, dtri, 0.03, 0.1);
        const double ts = firstContactBySampling(
            [&](double t) { return ccd::polylineTriangleClosest(rod, drod, tri, dtri, t).distance; }, 0.03, 1000);
        hits += r.hit;
        if (ts >= 0 && (!r.hit || r.t > ts + 1e-12)) tooLate++;
    }
    EXPECT_EQ(tooLate, 0);
    EXPECT_GT(hits, 300);
    EXPECT_LT(hits, 2700);
}
