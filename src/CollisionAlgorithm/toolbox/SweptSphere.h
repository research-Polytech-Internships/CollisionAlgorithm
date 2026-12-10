#pragma once

#include <sofa/type/Vec.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace sofa::collisionalgorithm::toolbox::swept {

/*!
 * Sphere-swept volumes: the union of the balls centred on a curve, with a radius linear along each segment.
 * The gap between two of them is the minimum of |a - b| - ra - rb over their centre curves: the quantity minimised is
 * the gap itself, not the distance between the centre curves, which differ as soon as a radius varies.
 */

/// A piece of centre curve: cubic Hermite (c0, s0, c1, s1), a straight segment if s0 = s1 = c1 - c0, a point if all
/// coincide.  The radius goes linearly from r0 to r1.
struct Segment {
    type::Vec3 c0, c1, s0, s1;
    double r0 = 0.0, r1 = 0.0;

    static Segment line(const type::Vec3& a, const type::Vec3& b, double ra, double rb) {
        return {a, b, b - a, b - a, ra, rb};
    }

    type::Vec3 position(double u) const {
        const double u2 = u * u, u3 = u2 * u;
        return c0 * (2 * u3 - 3 * u2 + 1) + s0 * (u3 - 2 * u2 + u) + c1 * (-2 * u3 + 3 * u2) + s1 * (u3 - u2);
    }

    type::Vec3 derivative(double u) const {
        const double u2 = u * u;
        return (c0 - c1) * (6 * u2 - 6 * u) + s0 * (3 * u2 - 4 * u + 1) + s1 * (3 * u2 - 2 * u);
    }

    double radius(double u) const {
        return r0 + u * (r1 - r0);
    }

    double maxRadius() const {
        return std::max(r0, r1);
    }

    /// Largest |dr/ds| (sampled).  From 1 on, a ball of the segment contains its neighbours: the volume has no regular
    /// envelope and the contact normal is meaningless.
    double radiusSlope() const {
        if (r0 == r1) return 0.0;
        double speed = std::numeric_limits<double>::max();
        for (int k = 0; k <= 16; k++) speed = std::min(speed, double(derivative(k / 16.0).norm()));
        return speed > 0.0 ? std::abs(r1 - r0) / speed : std::numeric_limits<double>::infinity();
    }
};

/// A local minimum of a function on [0, 1]
struct Minimum {
    double u, value;
};

constexpr int kSamples = 24;

/// Golden-section search of the minimum of f in [lo, hi]
template <class F>
Minimum golden(const F& f, double lo, double hi, double tolerance) {
    constexpr double g = 0.6180339887498949;
    double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo), f1 = f(x1), f2 = f(x2);
    while (hi - lo > tolerance) {
        if (f1 <= f2) {
            hi = x2, x2 = x1, f2 = f1, x1 = hi - g * (hi - lo), f1 = f(x1);
        } else {
            lo = x1, x1 = x2, f1 = f2, x2 = lo + g * (hi - lo), f2 = f(x2);
        }
    }
    return f1 <= f2 ? Minimum{x1, f1} : Minimum{x2, f2};
}

/// All the local minima of f on [0, 1]: the sampled ones, each refined in its bracket.  A constant f (parallel axes)
/// gives the two ends, so that a segment lying along another is held at both.
template <class F>
std::vector<Minimum> localMinima(const F& f, double tolerance = 1e-9, int samples = kSamples) {
    std::vector<double> v(samples + 1);
    for (int k = 0; k <= samples; k++) v[k] = f(double(k) / samples);
    const auto range = std::minmax_element(v.begin(), v.end());
    if (*range.second - *range.first <= 1e-10 * (1.0 + std::abs(*range.first)))
        return {{0.0, v.front()}, {1.0, v.back()}};

    std::vector<Minimum> result;
    for (int k = 0; k <= samples; k++) {
        if ((k > 0 && !(v[k] < v[k - 1])) || (k < samples && !(v[k] <= v[k + 1]))) continue;
        Minimum m =
            golden(f, double(std::max(k - 1, 0)) / samples, double(std::min(k + 1, samples)) / samples, tolerance);
        if (v[k] <= m.value) m = {double(k) / samples, v[k]};
        result.push_back(m);
    }
    return result;
}

template <class F>
Minimum globalMinimum(const F& f, double tolerance = 1e-9, int samples = kSamples) {
    const std::vector<Minimum> all = localMinima(f, tolerance, samples);
    return *std::min_element(all.begin(), all.end(),
                             [](const Minimum& a, const Minimum& b) { return a.value < b.value; });
}

/// Barycentric coordinates of the point of the triangle abc closest to p (Ericson, Real-Time Collision Detection)
inline type::Vec3 closestBarycentric(const type::Vec3& p, const type::Vec3& a, const type::Vec3& b,
                                     const type::Vec3& c) {
    const type::Vec3 ab = b - a, ac = c - a, ap = p - a;
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return {1, 0, 0};
    const type::Vec3 bp = p - b;
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return {0, 1, 0};
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) {
        const double t = d1 / (d1 - d3);
        return {1 - t, t, 0};
    }
    const type::Vec3 cp = p - c;
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return {0, 0, 1};
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) {
        const double t = d2 / (d2 - d6);
        return {1 - t, 0, t};
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) {
        const double t = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return {0, 1 - t, t};
    }
    const double den = 1.0 / (va + vb + vc);
    return {1 - (vb + vc) * den, vb * den, vc * den};
}

/// Gap between the segment (at u) and a ball of radius rp centred on p
inline std::vector<Minimum> segmentPoint(const Segment& a, const type::Vec3& p, double rp = 0.0) {
    return localMinima([&](double u) { return (a.position(u) - p).norm() - a.radius(u) - rp; });
}

/// Gap between the segment and a triangle with a uniform thickness rt
inline std::vector<Minimum> segmentTriangle(const Segment& a, const type::Vec3& p0, const type::Vec3& p1,
                                            const type::Vec3& p2, double rt = 0.0) {
    return localMinima([&](double u) {
        const type::Vec3 p = a.position(u), w = closestBarycentric(p, p0, p1, p2);
        return (p - p0 * w[0] - p1 * w[1] - p2 * w[2]).norm() - a.radius(u) - rt;
    });
}

/// A pair of parameters and its gap
struct PairMinimum {
    double u, v, value;
};

/// Local minima over u of the gap of the ball at a(u) to the whole segment b
inline std::vector<PairMinimum> segmentSegment(const Segment& a, const Segment& b) {
    auto closestOnB = [&](double u) {
        const type::Vec3 p = a.position(u);
        return globalMinimum([&](double v) { return (b.position(v) - p).norm() - b.radius(v); });
    };
    std::vector<PairMinimum> result;
    for (const Minimum& m : localMinima([&](double u) { return closestOnB(u).value - a.radius(u); }, 1e-7))
        result.push_back({m.u, closestOnB(m.u).u, m.value});
    return result;
}

/// Play of the ball of `inner` at u inside the bore swept along `outer` (its radius is the bore radius): positive
/// inside.  v is the bore ball that contains it best.  Exact for a constant bore radius; a lower bound otherwise,
/// since a ball may fit in the union of two bore balls without fitting in one.
inline Minimum playInBore(const Segment& inner, double u, const Segment& outer) {
    const type::Vec3 p = inner.position(u);
    Minimum m = globalMinimum([&](double v) { return (outer.position(v) - p).norm() - outer.radius(v); });
    m.value = -m.value - inner.radius(u);
    return m;
}

}  // namespace sofa::collisionalgorithm::toolbox::swept
