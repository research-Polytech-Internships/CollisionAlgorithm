#pragma once

/**
 * Continuous collision detection (step 1.4 of the contact-methods plan).
 *
 * Time of impact of a point or an edge against a triangle, each vertex moving on a straight line over the step
 * (positions p(t) = p0 + t * dp, t in [0, 1]). The method is the additive conservative advancement of the C-IPC
 * paper (Li et al., 2021): the time is advanced by the largest step that cannot close the remaining gap, given an
 * upper bound of the relative speed. The bound makes the result conservative: the returned time is never later than
 * the first time at which the distance reaches the minimum separation (no false negative); it can be earlier, by a
 * gap of at most `relativeTolerance` times the initial gap.
 *
 * The functions only use positions, so that the same code serves points, edge ends and triangle vertices read from
 * any state. They are header-only and independent of SOFA.
 */

#include <sofa/type/Vec.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace sofa::collisionalgorithm::toolbox::ccd {

using Vec3 = sofa::type::Vec3d;

/// Closest point of the triangle (a, b, c) to p (Ericson, Real-Time Collision Detection, 5.1.5).
inline Vec3 closestPointOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    // a triangle 1e6 times longer than wide: its area is only round-off, the closest point of the sides is taken
    const double longest = std::max(ab * ab, ac * ac);
    if (!(cross(ab, ac).norm2() > 1.0e-12 * longest * longest)) {
        Vec3 best = a;
        const std::array<std::array<Vec3, 2>, 3> sides = {std::array<Vec3, 2>{a, b}, {a, c}, {b, c}};
        for (const auto& side : sides) {
            const Vec3 e = side[1] - side[0];
            const double e2 = e * e;
            const Vec3 q = e2 > 0 ? side[0] + e * std::clamp((e * (p - side[0])) / e2, 0.0, 1.0) : side[0];
            if ((p - q).norm() < (p - best).norm()) best = q;
        }
        return best;
    }
    const double d1 = ab * ap, d2 = ac * ap;
    if (d1 <= 0 && d2 <= 0) return a;
    const Vec3 bp = p - b;
    const double d3 = ab * bp, d4 = ac * bp;
    if (d3 >= 0 && d4 <= d3) return b;
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + ab * (d1 / (d1 - d3));
    const Vec3 cp = p - c;
    const double d5 = ab * cp, d6 = ac * cp;
    if (d6 >= 0 && d5 <= d6) return c;
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + ac * (d2 / (d2 - d6));
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    const double denom = 1.0 / (va + vb + vc);
    return a + ab * (vb * denom) + ac * (vc * denom);
}

/// Barycentric coordinates in the triangle (a, b, c) of a point `p` of its plane (the vertex a if it is degenerate).
inline Vec3 barycentricCoordinates(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const double d00 = ab * ab, d01 = ab * ac, d11 = ac * ac, d20 = ap * ab, d21 = ap * ac;
    const double denom = d00 * d11 - d01 * d01;
    if (denom <= 0) return Vec3(1, 0, 0);
    const double v = (d11 * d20 - d01 * d21) / denom, w = (d00 * d21 - d01 * d20) / denom;
    return Vec3(1.0 - v - w, v, w);
}

inline double pointTriangleDistance(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    return (p - closestPointOnTriangle(p, a, b, c)).norm();
}

/// Distance between a segment and another primitive, with the parameter of the closest point on the segment
/// (0: its first end, 1: its second end).
struct SegmentClosest {
    double distance = 0;
    double s = 0;
};

/// Closest approach of the segments [p1, q1] and [p2, q2] (Ericson, 5.1.9).
inline SegmentClosest segmentSegmentClosest(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2) {
    const Vec3 d1 = q1 - p1, d2 = q2 - p2, r = p1 - p2;
    const double a = d1 * d1, e = d2 * d2, f = d2 * r;
    const double eps = 1e-18;
    double s, t;
    if (a <= eps && e <= eps) {
        s = t = 0;
    } else if (a <= eps) {
        s = 0;
        t = std::clamp(f / e, 0.0, 1.0);
    } else {
        const double c = d1 * r;
        if (e <= eps) {
            t = 0;
            s = std::clamp(-c / a, 0.0, 1.0);
        } else {
            const double b = d1 * d2, denom = a * e - b * b;
            s = denom > eps * a * e ? std::clamp((b * f - c * e) / denom, 0.0, 1.0) : 0.0;
            t = (b * s + f) / e;
            if (t < 0) {
                t = 0;
                s = std::clamp(-c / a, 0.0, 1.0);
            } else if (t > 1) {
                t = 1;
                s = std::clamp((b - c) / a, 0.0, 1.0);
            }
        }
    }
    return {((p1 + d1 * s) - (p2 + d2 * t)).norm(), s};
}

inline double segmentSegmentDistance(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2) {
    return segmentSegmentClosest(p1, q1, p2, q2).distance;
}

/// Closest approach of the segment [p, q] and the triangle (a, b, c): distance 0 when they cross. When several
/// points of the segment are equally close (a segment parallel to the triangle), the first end is preferred.
inline SegmentClosest segmentTriangleClosest(const Vec3& p, const Vec3& q, const Vec3& a, const Vec3& b,
                                             const Vec3& c) {
    // crossing: the ends are on both sides of the plane and the crossing point is inside the triangle
    const Vec3 n = (b - a).cross(c - a);
    const double dp = n * (p - a), dq = n * (q - a);
    if ((dp <= 0 && dq >= 0) || (dp >= 0 && dq <= 0)) {
        const double den = dp - dq;
        if (std::abs(den) > 0) {
            const Vec3 x = p + (q - p) * (dp / den);
            if ((x - closestPointOnTriangle(x, a, b, c)).norm() <= 1e-14 * (1.0 + x.norm())) return {0.0, dp / den};
        }
    }
    SegmentClosest best{pointTriangleDistance(p, a, b, c), 0.0};
    auto keepIfCloser = [&best](const SegmentClosest& other) {
        if (other.distance < best.distance) best = other;
    };
    keepIfCloser({pointTriangleDistance(q, a, b, c), 1.0});
    keepIfCloser(segmentSegmentClosest(p, q, a, b));
    keepIfCloser(segmentSegmentClosest(p, q, b, c));
    keepIfCloser(segmentSegmentClosest(p, q, c, a));
    return best;
}

inline double segmentTriangleDistance(const Vec3& p, const Vec3& q, const Vec3& a, const Vec3& b, const Vec3& c) {
    return segmentTriangleClosest(p, q, a, b, c).distance;
}

struct TimeOfImpactResult {
    bool hit = false;  ///< the distance reaches minDistance during the step
    double t = 1.0;    ///< time of impact in [0, 1] (conservative); 1 when there is no hit
    int iterations = 0;
    double distanceAtT = 0;  ///< distance at the returned time
};

/**
 * Generic additive conservative advancement. `distance(t)` returns the distance of the primitives at time t and
 * `speedBound` is an upper bound of the rate of approach: the distance never decreases faster than speedBound per
 * unit of time.
 */
template <class DistanceFunc>
TimeOfImpactResult advance(DistanceFunc&& distance, double speedBound, double minDistance, double relativeTolerance,
                           int maxIterations) {
    TimeOfImpactResult res;
    double d = distance(0.0);
    res.distanceAtT = d;
    if (d <= minDistance) {  // already closer than the separation: impact at the start
        res.hit = true;
        res.t = 0.0;
        return res;
    }
    if (speedBound <= 0) return res;
    const double gap0 = d - minDistance;
    const double stopGap = relativeTolerance * gap0;  // accept an impact when the remaining gap is below this
    double t = 0.0;
    for (int it = 0; it < maxIterations; it++) {
        res.iterations = it + 1;
        const double gap = d - minDistance;
        if (gap <= stopGap) {
            res.hit = true;
            res.t = t;
            res.distanceAtT = d;
            return res;
        }
        // the largest step that cannot reach minDistance; the tolerance keeps a small gap so that the loop stops
        t += (gap - stopGap * 0.5) / speedBound;
        if (t > 1.0) {
            res.distanceAtT = distance(1.0);
            return res;  // no hit
        }
        d = distance(t);
        res.distanceAtT = d;
    }
    // not converged: be conservative and report an impact at the last safe time
    res.hit = true;
    res.t = t;
    return res;
}

/**
 * Upper bound of the rate at which two primitives, given by the displacements of their vertices, can approach. A
 * translation common to both does not change their distance: the bound is the smallest of the ones obtained with the
 * displacements as they are and relative to the mean displacement of the second primitive (as in C-IPC). Without it,
 * two primitives carried together by a large motion would need many steps, up to a false impact at `maxIterations`.
 */
template <class First, class Second>
double approachSpeedBound(const First& first, const Second& second) {
    Vec3 mean(0, 0, 0);
    for (const auto& d : second) mean += d;
    mean /= static_cast<double>(second.size());
    auto largest = [](const auto& displacements, const Vec3& origin) {
        double v = 0;
        for (const auto& d : displacements) v = std::max(v, (d - origin).norm());
        return v;
    };
    const Vec3 zero(0, 0, 0);
    return std::min(largest(first, zero) + largest(second, zero), largest(first, mean) + largest(second, mean));
}

/// Time of impact of a point and a triangle. dx are the displacements over the step.
inline TimeOfImpactResult pointTriangle(const Vec3& p, const Vec3& dp, const std::array<Vec3, 3>& tri,
                                        const std::array<Vec3, 3>& dtri, double minDistance = 0.0,
                                        double relativeTolerance = 0.1, int maxIterations = 1000) {
    const double bound = approachSpeedBound(std::array<Vec3, 1>{dp}, dtri);
    auto dist = [&](double t) {
        return pointTriangleDistance(p + dp * t, tri[0] + dtri[0] * t, tri[1] + dtri[1] * t, tri[2] + dtri[2] * t);
    };
    return advance(dist, bound, minDistance, relativeTolerance, maxIterations);
}

/// Time of impact of an edge and a triangle (an edge that crosses the triangle at the start is an impact at t = 0).
inline TimeOfImpactResult edgeTriangle(const std::array<Vec3, 2>& edge, const std::array<Vec3, 2>& dedge,
                                       const std::array<Vec3, 3>& tri, const std::array<Vec3, 3>& dtri,
                                       double minDistance = 0.0, double relativeTolerance = 0.1,
                                       int maxIterations = 1000) {
    auto dist = [&](double t) {
        return segmentTriangleDistance(edge[0] + dedge[0] * t, edge[1] + dedge[1] * t, tri[0] + dtri[0] * t,
                                       tri[1] + dtri[1] * t, tri[2] + dtri[2] * t);
    };
    return advance(dist, approachSpeedBound(dedge, dtri), minDistance, relativeTolerance, maxIterations);
}

/// Time of impact of two edges (both may move: deformable tissue, edge against edge).
inline TimeOfImpactResult edgeEdge(const std::array<Vec3, 2>& e1, const std::array<Vec3, 2>& d1,
                                   const std::array<Vec3, 2>& e2, const std::array<Vec3, 2>& d2,
                                   double minDistance = 0.0, double relativeTolerance = 0.1, int maxIterations = 1000) {
    auto dist = [&](double t) {
        return segmentSegmentDistance(e1[0] + d1[0] * t, e1[1] + d1[1] * t, e2[0] + d2[0] * t, e2[1] + d2[1] * t);
    };
    return advance(dist, approachSpeedBound(d1, d2), minDistance, relativeTolerance, maxIterations);
}

/// Closest approach of a polyline and a triangle: the closest segment and the parameter on it.
struct PolylineClosest {
    double distance = std::numeric_limits<double>::max();
    size_t segment = 0;  ///< index of the first point of the closest segment
    double s = 0;        ///< parameter on that segment (0 for a polyline of a single point)
};

/// Closest approach of the polyline and the triangle at time `t` of their motions (see polylineTriangle).
inline PolylineClosest polylineTriangleClosest(const std::vector<Vec3>& points, const std::vector<Vec3>& displacements,
                                               const std::array<Vec3, 3>& tri, const std::array<Vec3, 3>& dtri,
                                               double t) {
    const Vec3 a = tri[0] + dtri[0] * t, b = tri[1] + dtri[1] * t, c = tri[2] + dtri[2] * t;
    PolylineClosest best;
    if (points.size() == 1) {
        best.distance = pointTriangleDistance(points[0] + displacements[0] * t, a, b, c);
        return best;
    }
    for (size_t i = 0; i + 1 < points.size(); i++) {
        const SegmentClosest r =
            segmentTriangleClosest(points[i] + displacements[i] * t, points[i + 1] + displacements[i + 1] * t, a, b, c);
        if (r.distance < best.distance) best = {r.distance, i, r.s};
    }
    return best;
}

/**
 * Time of impact of a polyline (points joined by segments, each point on a straight line) and a triangle. A single
 * point and a single segment are the polylines of one and two points. A Hermite curve is handled by sampling: the
 * samples at the start and at the end of the step give the points and their displacements. It is then conservative for
 * the polyline only: the bulge of the curve between two samples, and the curved path of a sample, are not covered.
 */
inline TimeOfImpactResult polylineTriangle(const std::vector<Vec3>& points, const std::vector<Vec3>& displacements,
                                           const std::array<Vec3, 3>& tri, const std::array<Vec3, 3>& dtri,
                                           double minDistance = 0.0, double relativeTolerance = 0.1,
                                           int maxIterations = 1000) {
    TimeOfImpactResult none;
    if (points.size() != displacements.size() || points.empty()) return none;
    auto dist = [&](double t) { return polylineTriangleClosest(points, displacements, tri, dtri, t).distance; };
    return advance(dist, approachSpeedBound(displacements, dtri), minDistance, relativeTolerance, maxIterations);
}

/**
 * Part of a motion, in [0, 1], that keeps a fraction of the distance between a polyline (a point, a segment, samples of
 * a curve: see polylineTriangle) and a triangle, for a solver that must not follow its step into the contact.
 *
 * Over the returned part, the distance d of each segment stays above floor + keptFraction * (d(0) - floor), where floor
 * is minDistance, or 0 for a segment that starts below it: that one is only kept from the triangle itself, so that a
 * pair already too close does not block every motion. A segment that crosses the triangle at the start has no distance
 * to keep and is ignored. The motion is not cut more than needed: it stops within a tenth of the way to the bound.
 *
 * Each advance uses the plane between the two closest points: along its normal every vertex moves at a constant speed,
 * so the time until which the two convex sets stay separated by the bound is known.  It is never shorter than the
 * additive advance of `advance`, and a motion along the surface, with a gap that stays the same, is accepted at once
 * instead of one gap at a time.
 */
inline double safeStep(const std::vector<Vec3>& points, const std::vector<Vec3>& displacements,
                       const std::array<Vec3, 3>& tri, const std::array<Vec3, 3>& dtri, double minDistance,
                       double keptFraction, int maxIterations = 1000) {
    if (points.size() != displacements.size() || points.empty()) return 1.0;
    double safe = 1.0;
    const size_t last = points.size() - 1;
    for (size_t i = 0; i < std::max<size_t>(1, last); i++) {
        const std::array<Vec3, 2> x = {points[i], points[std::min(i + 1, last)]};
        const std::array<Vec3, 2> dx = {displacements[i], displacements[std::min(i + 1, last)]};
        double t = 0.0, bound = 0.0, tolerance = 0.0;
        for (int it = 0; it < maxIterations && t < safe; it++) {
            const Vec3 p = x[0] + dx[0] * t, q = x[1] + dx[1] * t;
            const Vec3 a = tri[0] + dtri[0] * t, b = tri[1] + dtri[1] * t, c = tri[2] + dtri[2] * t;
            const SegmentClosest closest = segmentTriangleClosest(p, q, a, b, c);
            const double d = closest.distance;
            if (it == 0) {
                if (!(d > 0.0)) {
                    t = 1.0;
                    break;
                }
                const double floor = d > minDistance ? minDistance : 0.0;
                bound = floor + keptFraction * (d - floor);
                tolerance = 0.1 * (d - bound);
            }
            if (it > 0 && d - bound <= tolerance) break;

            const Vec3 on = p + (q - p) * closest.s;
            const Vec3 n = (on - closestPointOnTriangle(on, a, b, c)) / d;
            double separated = 1.0;  // while every vertex of the segment is above every vertex of the triangle by bound
            for (int k = 0; k < 2; k++)
                for (int j = 0; j < 3; j++) {
                    const double rate = n * (dx[k] - dtri[j]);
                    if (rate >= 0.0) continue;
                    const double gap = n * ((k ? q : p) - (j == 0 ? a : (j == 1 ? b : c)));
                    separated = std::min(separated, std::max(0.0, gap - bound) / -rate);
                }
            t += separated;
        }
        safe = std::min(safe, t);
    }
    return safe;
}

/**
 * True if a polyline starts strictly behind a triangle, whose vertices turn counterclockwise seen from the front, and
 * none of its points can come to the front of its plane and go back behind during the motion (false: it may).
 *
 * The height of a point p over the plane, (p - a) . n with n not normalized, is a polynomial of degree 3 of the time,
 * and stays between its Bernstein coefficients c0..c3.  If they are all negative, p stays behind.  If they never
 * decrease (but for round-off: p may not move), neither does the height.  Both hold for the points between two vertices
 * when they hold for the vertices.  If the triangle does not turn, n is constant and the heights are linear: whatever
 * the vertices do, a point that comes to the front does not go back.
 */
inline bool onlyComesOut(const std::vector<Vec3>& points, const std::vector<Vec3>& displacements,
                         const std::array<Vec3, 3>& tri, const std::array<Vec3, 3>& dtri) {
    const Vec3 e1 = tri[1] - tri[0], e2 = tri[2] - tri[0];
    const Vec3 f1 = e1 + dtri[1] - dtri[0], f2 = e2 + dtri[2] - dtri[0];
    const Vec3 n0 = cross(e1, e2), n1 = (cross(e1, f2) + cross(f1, e2)) * 0.5, n2 = cross(f1, f2);
    bool behind = true, increasing = true;
    for (size_t i = 0; i < points.size(); i++) {
        const Vec3 d0 = points[i] - tri[0], d1 = d0 + displacements[i] - dtri[0];
        const double tolerance = 1.0e-9 * d0.norm() * n0.norm();
        if (!(d0 * n0 < -tolerance)) return false;
        const std::array<double, 4> c = {d0 * n0, (2.0 * (d0 * n1) + d1 * n0) / 3.0, (d0 * n2 + 2.0 * (d1 * n1)) / 3.0,
                                         d1 * n2};
        for (int k = 1; k < 4; k++) {
            behind = behind && c[k] <= 0.0;
            increasing = increasing && c[k] >= c[k - 1] - tolerance;
        }
    }
    const double still = 1.0e-12 * n0.norm();
    return behind || increasing || ((n1 - n0).norm() <= still && (n2 - n0).norm() <= still);
}

/**
 * safeStep of a segment against a triangle that has a front (see onlyComesOut): the part of the segment that starts
 * behind the plane of the triangle is free to come out.
 */
inline double safeStepInFront(const std::array<Vec3, 2>& points, const std::array<Vec3, 2>& displacements,
                              const std::array<Vec3, 3>& tri, const std::array<Vec3, 3>& dtri, double minDistance,
                              double keptFraction) {
    std::vector<Vec3> x = {points[0], points[1]}, dx = {displacements[0], displacements[1]};
    const Vec3 n = cross(tri[1] - tri[0], tri[2] - tri[0]);
    const double h0 = (x[0] - tri[0]) * n, h1 = (x[1] - tri[0]) * n;
    // cut just behind the plane, so that the part behind is strictly behind
    const double cut = -1.0e-8 * std::max((x[0] - tri[0]).norm(), (x[1] - tri[0]).norm()) * n.norm();
    if (std::min(h0, h1) < cut && std::max(h0, h1) > cut) {
        const int back = h0 < h1 ? 0 : 1;
        const double s = (cut - h0) / (h1 - h0);
        const Vec3 middle = x[0] + (x[1] - x[0]) * s, dMiddle = dx[0] + (dx[1] - dx[0]) * s;
        if (onlyComesOut({x[back], middle}, {dx[back], dMiddle}, tri, dtri)) {
            x[back] = middle;
            dx[back] = dMiddle;
        }
    } else if (onlyComesOut(x, dx, tri, dtri)) {
        return 1.0;
    }
    return safeStep(x, dx, tri, dtri, minDistance, keptFraction);
}

}  // namespace sofa::collisionalgorithm::toolbox::ccd
