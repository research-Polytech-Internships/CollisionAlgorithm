#include <CollisionAlgorithm/broadphase/BVHBroadPhase.h>
#include <CollisionAlgorithm/elements/HermiteEdgeElement.h>
#include <CollisionAlgorithm/operations/TimeOfImpact.h>
#include <CollisionAlgorithm/proximity/HermiteEdgeProximity.h>
#include <CollisionAlgorithm/toolbox/TimeOfImpact.h>

#include <algorithm>
#include <limits>
#include <set>
#include <tuple>
#include <utility>

namespace sofa::collisionalgorithm::Operations::TimeOfImpact {

namespace {

using toolbox_vec = toolbox::ccd::Vec3;

Result convert(const toolbox::ccd::TimeOfImpactResult& r) {
    Result res;
    res.hit = r.hit;
    res.t = r.t;
    return res;
}

// A point or an edge (given by its element and the displacements of its vertices) against a triangle.
Result movingAgainstTriangle(const BaseElement::SPtr& moving, const std::vector<type::Vec3>& dMoving,
                             const std::vector<type::Vec3>& dSurface, double minDistance, double relativeTolerance,
                             const TriangleElement::SPtr& surface) {
    Result unsupported;
    unsupported.supported = false;
    if (surface == nullptr || dSurface.size() != 3) return unsupported;

    const std::array<toolbox_vec, 3> tri = {surface->getP0()->getPosition(), surface->getP1()->getPosition(),
                                            surface->getP2()->getPosition()};
    const std::array<toolbox_vec, 3> dtri = {dSurface[0], dSurface[1], dSurface[2]};

    if (auto edge = std::dynamic_pointer_cast<EdgeElement>(moving)) {
        if (dMoving.size() != 2) return unsupported;
        const std::array<toolbox_vec, 2> e = {edge->getP0()->getPosition(), edge->getP1()->getPosition()};
        const std::array<toolbox_vec, 2> de = {dMoving[0], dMoving[1]};
        return convert(toolbox::ccd::edgeTriangle(e, de, tri, dtri, minDistance, relativeTolerance));
    }
    if (auto point = std::dynamic_pointer_cast<PointElement>(moving)) {
        if (dMoving.size() != 1) return unsupported;
        return convert(toolbox::ccd::pointTriangle(point->getP0()->getPosition(), dMoving[0], tri, dtri, minDistance,
                                                   relativeTolerance));
    }
    return unsupported;
}

// Box swept by `points` moving by `displacements`.
template <class Points>
std::pair<type::Vec3, type::Vec3> sweptBox(const Points& points, const Points& displacements) {
    type::Vec3 lo = points[0], hi = points[0];
    for (unsigned i = 0; i < points.size(); i++)
        for (const type::Vec3& p : {type::Vec3(points[i]), type::Vec3(points[i] + displacements[i])})
            for (int a = 0; a < 3; a++) {
                lo[a] = std::min(lo[a], p[a]);
                hi[a] = std::max(hi[a], p[a]);
            }
    return {lo, hi};
}

TriangleMotion verticesOf(const TriangleElement& triangle) {
    return {triangle.getP0()->getPosition(), triangle.getP1()->getPosition(), triangle.getP2()->getPosition()};
}

// Surface elements that a motion can reach: those whose bounding box, swept by their own motion, overlaps the box swept
// by `points` moving by `displacements`, inflated by `margin`. With a broad phase, only the elements of the cells that
// overlap that box are looked at, inflated by the largest motion of the surface since the cells hold the elements at
// their positions of the start of the step.
std::set<BaseElement::SPtr> sweptCandidates(const std::vector<type::Vec3>& points,
                                            const std::vector<type::Vec3>& displacements, BaseGeometry* surface,
                                            double margin, const SurfaceMotion& surfaceMotion = SurfaceMotion()) {
    type::Vec3 lo, hi;
    std::tie(lo, hi) = sweptBox(points, displacements);
    for (int a = 0; a < 3; a++) {
        lo[a] -= margin;
        hi[a] += margin;
    }

    std::set<BaseElement::SPtr> candidates;
    auto keepIfReachable = [&](const BaseElement::SPtr& element) {
        if (element == nullptr) return;
        const type::BoundingBox box = element->getBoundingBox();
        type::Vec3 min = box.minBBox(), max = box.maxBBox();
        if (surfaceMotion.displacement) {
            if (const auto triangle = std::dynamic_pointer_cast<TriangleElement>(element))
                std::tie(min, max) = sweptBox(verticesOf(*triangle), surfaceMotion.of(*triangle));
        }
        for (int a = 0; a < 3; a++)
            if (min[a] > hi[a] || max[a] < lo[a]) return;
        candidates.insert(element);
    };

    BaseGeometry::BroadPhase* broadPhase = surface->getBroadPhase();
    if (broadPhase == nullptr) {
        for (auto it = surface->begin(); !it->end(); it++) keepIfReachable(it->element());
        return candidates;
    }
    const type::Vec3 reach(surfaceMotion.largest, surfaceMotion.largest, surfaceMotion.largest);
    if (const auto* tree = dynamic_cast<const BVHBroadPhase*>(broadPhase)) {
        tree->visitBox(lo - reach, hi + reach, keepIfReachable);
        return candidates;
    }
    const type::Vec3i nbox = broadPhase->getNbox();
    type::Vec3i first = broadPhase->getBoxCoord(lo - reach), last = broadPhase->getBoxCoord(hi + reach);
    for (int a = 0; a < 3; a++) {  // the indices of a point outside the grid are not bounded
        first[a] = std::max(0, std::min(nbox[a] - 1, first[a]));
        last[a] = std::max(0, std::min(nbox[a] - 1, last[a]));
    }
    for (int i = first[0]; i <= last[0]; i++)
        for (int j = first[1]; j <= last[1]; j++)
            for (int k = first[2]; k <= last[2]; k++) {
                for (const BaseElement::SPtr& element : broadPhase->getElementSet(i, j, k)) keepIfReachable(element);
            }
    return candidates;
}

// Keeps in `best` the earliest time of impact.
void keepEarliest(FirstImpact& best, bool hit, double t) {
    if (!hit || (best.hit && t >= best.t)) return;
    best.hit = true;
    best.t = t;
}

// The candidate triangle that the moving points are the closest to at time t (nullptr without a triangle). The earliest
// time of impact alone does not designate it: the times are conservative, each within a tolerance of its own gap, and
// neighbouring triangles often share one. The candidates are ordered by their addresses: equally close triangles (the
// closest point is on an edge or a vertex that they share) are told apart by their positions, so that the result does
// not change from one run to the next.
BaseElement::SPtr closestTriangle(const std::set<BaseElement::SPtr>& candidates, const std::vector<toolbox_vec>& points,
                                  const std::vector<toolbox_vec>& displacements, double t,
                                  const SurfaceMotion& surfaceMotion = SurfaceMotion()) {
    BaseElement::SPtr best;
    std::array<toolbox_vec, 3> bestVertices;
    double bestDistance = std::numeric_limits<double>::max();
    for (const BaseElement::SPtr& e : candidates) {
        const auto triangle = std::dynamic_pointer_cast<TriangleElement>(e);
        if (triangle == nullptr) continue;
        const std::array<toolbox_vec, 3> vertices = verticesOf(*triangle);
        const double d =
            toolbox::ccd::polylineTriangleClosest(points, displacements, vertices, surfaceMotion.of(*triangle), t)
                .distance;
        const double tie = 1e-9 * (1.0 + d);
        if (best != nullptr && (d > bestDistance + tie || (d >= bestDistance - tie && !(vertices < bestVertices))))
            continue;
        best = e;
        bestVertices = vertices;
        bestDistance = std::min(bestDistance, d);
    }
    return best;
}

}  // namespace

std::set<BaseElement::SPtr> elementsAround(const type::Vec3& P, BaseGeometry* surface, double distance) {
    return elementsAround(P, P, surface, distance);
}

std::set<BaseElement::SPtr> elementsAround(const type::Vec3& P, const type::Vec3& Q, BaseGeometry* surface,
                                           double distance) {
    if (surface == nullptr) return {};
    return sweptCandidates({P, Q}, {type::Vec3(), type::Vec3()}, surface, distance);
}

TriangleMotion SurfaceMotion::of(const TriangleElement& triangle) const {
    if (!displacement) return {type::Vec3(0, 0, 0), type::Vec3(0, 0, 0), type::Vec3(0, 0, 0)};
    return {displacement(triangle.getP0()), displacement(triangle.getP1()), displacement(triangle.getP2())};
}

SurfaceMotion makeSurfaceMotion(BaseGeometry* surface,
                                const std::function<type::Vec3(const BaseProximity::SPtr&)>& displacement) {
    SurfaceMotion motion;
    if (surface == nullptr || !displacement) return motion;
    motion.displacement = displacement;
    // each vertex once, rather than once per triangle that holds it; the points of the state that no triangle holds are
    // read too: a surface on the state of a large volume mesh is better in its own mapped node
    const auto& vertices = surface->pointElements();
    for (auto it = vertices.cbegin(); it != vertices.cend(); it++)
        motion.largest = std::max(motion.largest, displacement((*it)->getP0()).norm());
    if (vertices.size() == 0) {  // the triangles of a SubsetGeometry belong to another geometry
        for (auto it = surface->begin(); !it->end(); it++)
            if (const auto triangle = std::dynamic_pointer_cast<TriangleElement>(it->element()))
                for (const type::Vec3& d : motion.of(*triangle)) motion.largest = std::max(motion.largest, d.norm());
    }
    if (motion.largest == 0.0) motion.displacement = nullptr;
    return motion;
}

FirstImpact findFirstImpact(const BaseElement::SPtr& moving, const std::vector<type::Vec3>& displacementMoving,
                            BaseGeometry* surface, double minDistance, double relativeTolerance) {
    FirstImpact best;
    // vertices of the moving element
    std::vector<type::Vec3> start;
    if (auto edge = std::dynamic_pointer_cast<EdgeElement>(moving)) {
        start = {edge->getP0()->getPosition(), edge->getP1()->getPosition()};
    } else if (auto point = std::dynamic_pointer_cast<PointElement>(moving)) {
        start = {point->getP0()->getPosition()};
    }
    if (surface == nullptr || start.empty() || start.size() != displacementMoving.size()) {
        best.supported = false;
        return best;
    }

    const auto candidates = sweptCandidates(start, displacementMoving, surface, minDistance);
    best.candidates = static_cast<unsigned>(candidates.size());

    const std::vector<type::Vec3> still(3, type::Vec3(0, 0, 0));
    for (const BaseElement::SPtr& e : candidates) {
        if (e == nullptr) continue;
        auto op = Operation::get(e);
        const Result r = op(moving, displacementMoving, still, minDistance, relativeTolerance, e);
        if (r.supported) keepEarliest(best, r.hit, r.t);
    }
    if (best.hit)
        best.surface = closestTriangle(candidates, {start.begin(), start.end()},
                                       {displacementMoving.begin(), displacementMoving.end()}, best.t);
    return best;
}

FirstImpact findFirstImpactPolyline(const std::vector<type::Vec3>& points, const std::vector<type::Vec3>& displacements,
                                    BaseGeometry* surface, double minDistance, double relativeTolerance,
                                    const SurfaceMotion& surfaceMotion) {
    FirstImpact best;
    if (surface == nullptr || points.empty() || points.size() != displacements.size()) {
        best.supported = false;
        return best;
    }
    const auto candidates = sweptCandidates(points, displacements, surface, minDistance, surfaceMotion);
    best.candidates = static_cast<unsigned>(candidates.size());

    const std::vector<toolbox_vec> pts(points.begin(), points.end()), dps(displacements.begin(), displacements.end());
    for (const BaseElement::SPtr& e : candidates) {
        auto triangle = std::dynamic_pointer_cast<TriangleElement>(e);
        if (triangle == nullptr) continue;
        const auto r = toolbox::ccd::polylineTriangle(pts, dps, verticesOf(*triangle), surfaceMotion.of(*triangle),
                                                      minDistance, relativeTolerance);
        keepEarliest(best, r.hit, r.t);
    }
    if (best.hit) best.surface = closestTriangle(candidates, pts, dps, best.t, surfaceMotion);
    return best;
}

std::vector<BaseProximity::SPtr> sweptPoints(const BaseElement::SPtr& element) {
    constexpr int hermiteSegments = 8;
    std::vector<BaseProximity::SPtr> points;
    if (const auto hermite = std::dynamic_pointer_cast<HermiteEdgeElement>(element)) {
        for (int k = 0; k <= hermiteSegments; k++)
            points.push_back(HermiteEdgeProximity::create(hermite, double(k) / hermiteSegments));
    } else if (const auto edge = std::dynamic_pointer_cast<EdgeElement>(element)) {
        points = {edge->getP0(), edge->getP1()};
    } else if (const auto point = std::dynamic_pointer_cast<PointElement>(element)) {
        points = {point->getP0()};
    }
    return points;
}

double largestSafeStep(BaseGeometry* from, BaseGeometry* dest, core::VecDerivId displacement, double minDistance,
                       double keptFraction) {
    double safe = 1.0;
    if (from == nullptr || dest == nullptr) return safe;
    const auto surfaceMotion = makeSurfaceMotion(
        dest, [displacement](const BaseProximity::SPtr& vertex) { return vertex->getVelocity(displacement); });
    for (auto it = from->begin(); !it->end(); it++) {
        std::vector<toolbox_vec> points, displacements;
        double motion = surfaceMotion.largest;
        for (const BaseProximity::SPtr& point : sweptPoints(it->element())) {
            points.push_back(point->getPosition());
            displacements.push_back(point->getVelocity(displacement));
            motion = std::max(motion, surfaceMotion.largest + displacements.back().norm());
        }
        if (points.empty() || motion == 0.0) continue;
        // a triangle that is not reached can still take more than the allowed part of the distance: with g the gap at
        // the start, that is ending under minDistance + keptFraction * g, hence g <= motion / (1 - keptFraction)
        const double margin = minDistance + keptFraction / std::max(1.0e-3, 1.0 - keptFraction) * motion;
        for (const BaseElement::SPtr& e : sweptCandidates(points, displacements, dest, margin, surfaceMotion))
            if (const auto triangle = std::dynamic_pointer_cast<TriangleElement>(e)) {
                const TriangleMotion vertices = verticesOf(*triangle);
                const TriangleMotion moves = surfaceMotion.of(*triangle);
                for (std::size_t i = 0; i == 0 || i + 1 < points.size(); i++) {
                    const std::size_t j = std::min(i + 1, points.size() - 1);
                    safe = std::min(safe, toolbox::ccd::safeStepInFront({points[i], points[j]},
                                                                        {displacements[i], displacements[j]}, vertices,
                                                                        moves, minDistance, keptFraction));
                }
            }
    }
    return safe;
}

int register_TimeOfImpact_Triangle = Operation::register_func<TriangleElement>(&movingAgainstTriangle);

}  // namespace sofa::collisionalgorithm::Operations::TimeOfImpact
