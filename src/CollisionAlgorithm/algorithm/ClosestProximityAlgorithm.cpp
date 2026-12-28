#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <CollisionAlgorithm/algorithm/SweptSphereAlgorithm.h>
#include <CollisionAlgorithm/elements/TriangleElement.h>
#include <CollisionAlgorithm/filters/DistanceFilter.h>
#include <CollisionAlgorithm/operations/FindClosestProximity.h>
#include <CollisionAlgorithm/operations/TimeOfImpact.h>
#include <CollisionAlgorithm/proximity/EdgeProximity.h>
#include <CollisionAlgorithm/proximity/HermiteEdgeProximity.h>
#include <CollisionAlgorithm/toolbox/TimeOfImpact.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/behavior/BaseAnimationLoop.h>
#include <sofa/helper/ScopedAdvancedTimer.h>
#include <sofa/simulation/events/CollisionBeginEvent.h>

#include <algorithm>
#include <array>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <tuple>

namespace sofa::collisionalgorithm {

void registerClosestProximityAlgorithm(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(
        sofa::core::ObjectRegistrationData("Closest proximity on a surface for samples of the elements of a geometry "
                                           "(contact of a rod with a surface)")
            .add<ClosestProximityAlgorithm>());
    // registered here so that the swept-sphere components, which are header-only, need no new source file
    factory->registerObjects(
        sofa::core::ObjectRegistrationData("Radius of a geometry seen as a sphere-swept volume").add<RadiusProfile>());
    factory->registerObjects(sofa::core::ObjectRegistrationData("Contact detection between sphere-swept volumes")
                                 .add<SweptSphereAlgorithm>());
}

namespace {

constexpr double kInverseGoldenRatio = 0.6180339887498949;

/// Proximity at the parameter t of an element that has one: a straight edge, or a Hermite curve if `hermite`.
BaseProximity::SPtr proximityAlong(const BaseElement::SPtr& element, double t, bool hermite) {
    if (hermite) return HermiteEdgeProximity::create(std::static_pointer_cast<HermiteEdgeElement>(element), t);
    return EdgeProximity::create(std::static_pointer_cast<EdgeElement>(element), 1.0 - t, t);
}

/// Points that describe an element along its length, in the positions `v` (see sweptPoints).
std::vector<type::Vec3> elementPoints(const BaseElement::SPtr& element, core::VecCoordId v) {
    std::vector<type::Vec3> points;
    for (const BaseProximity::SPtr& point : Operations::TimeOfImpact::sweptPoints(element))
        points.push_back(point->getPosition(v));
    return points;
}

/// Largest distance from `center` to the corners of `box` (0 if the box is not valid).
double farthestCorner(const type::BoundingBox& box, const type::Vec3& center) {
    if (!box.isValid()) return 0.0;
    const type::Vec3& min = box.minBBox();
    const type::Vec3& max = box.maxBBox();
    double farthest = 0.0;
    for (unsigned c = 0; c < 8; c++) {
        const type::Vec3 corner((c & 1) ? max[0] : min[0], (c & 2) ? max[1] : min[1], (c & 4) ? max[2] : min[2]);
        farthest = std::max(farthest, (corner - center).norm());
    }
    return farthest;
}

/// The search of the closest proximity of the destination geometry to a sample of `from`.
struct ClosestSearch {
    Operations::FindClosestProximity::FUNC findClosest;
    Operations::Project::FUNC projectOnDest;
    BaseGeometry* dest;
    BaseAlgorithm::FilterFUNC filter;
    BaseAlgorithm::FilterFUNC anyDistance;  // the filter without its limits on the distance
    double maxDistance;

    /// Sets `closest` to the closest proximity to `sample` accepted by `accept` (searched up to `reach`) and returns
    /// the distance to it: infinity if there is none.
    double operator()(const BaseProximity::SPtr& sample, double reach, BaseProximity::SPtr& closest,
                      const BaseAlgorithm::FilterFUNC& accept) const {
        closest = findClosest(sample, dest, projectOnDest, accept, reach);
        if (closest == nullptr) return std::numeric_limits<double>::max();
        closest->normalize();
        return (sample->getPosition() - closest->getPosition()).norm();
    }
};

/*!
 * One pair for the element, at its closest approach to the surface: the distance to the surface along the element is
 * evaluated at both ends and in the middle, then refined by a golden-section search in the best bracket.
 * That distance ignores the limits on the distance: a sample that is too far to give a pair still tells on which side
 * the surface is closer. The pair is the closest one, among the samples, that every filter accepts.
 */
void addClosestApproach(const BaseElement::SPtr& element, bool hermite, int iterations, const ClosestSearch& search,
                        ClosestProximityAlgorithm::AlgorithmOutput& output) {
    // The element lies in its bounding box: the farthest corner of the box from the midpoint bounds its distance from
    // the midpoint (for a straight edge this is the half-length, for a Hermite curve it accounts for the bulge of the
    // curve outside the chord).
    const BaseProximity::SPtr middle = proximityAlong(element, 0.5, hermite);
    const double extent = farthestCorner(element->getBoundingBox(), middle->getPosition());
    const double reach = search.maxDistance + extent;

    // The prefilter must be purely geometric: a filter may reject the midpoint simply because the surface is farther
    // from it than the accepted distance, while the element can still touch it near an end or in between.
    BaseProximity::SPtr closest;
    search(middle, reach, closest, BaseAlgorithm::getDefaultFilterFunc());
    if (closest == nullptr) return;

    double pairDistance = search.maxDistance;
    BaseProximity::SPtr pairSample, pairClosest;
    struct Evaluation {
        double t, d;
    };
    auto evaluate = [&](double t) {
        const BaseProximity::SPtr sample = proximityAlong(element, t, hermite);
        // the surface is within `reach` of the midpoint, hence within `reach + extent` of any sample
        const Evaluation e{t, search(sample, reach + extent, closest, search.anyDistance)};
        if (closest == nullptr || e.d >= pairDistance) return e;
        double d = e.d;
        if (!search.filter(sample, closest)) d = search(sample, pairDistance, closest, search.filter);
        if (d < pairDistance) {
            pairDistance = d;
            pairSample = sample;
            pairClosest = closest;
        }
        return e;
    };

    Evaluation best = evaluate(0.5);
    const Evaluation left = evaluate(0.0), right = evaluate(1.0);
    for (const Evaluation& e : {left, right})
        if (e.d < best.d) best = e;

    // bracket [lo, hi] around the best of the three evaluations
    double lo = (best.t == 1.0) ? 0.5 : 0.0;
    double hi = (best.t == 0.0) ? 0.5 : 1.0;
    double x1 = hi - kInverseGoldenRatio * (hi - lo), x2 = lo + kInverseGoldenRatio * (hi - lo);
    Evaluation e1 = evaluate(x1), e2 = evaluate(x2);
    for (int i = 0; i < iterations; i++) {
        if (e1.d <= e2.d) {
            hi = x2;
            x2 = x1;
            e2 = e1;
            x1 = hi - kInverseGoldenRatio * (hi - lo);
            e1 = evaluate(x1);
        } else {
            lo = x1;
            x1 = x2;
            e1 = e2;
            x2 = lo + kInverseGoldenRatio * (hi - lo);
            e2 = evaluate(x2);
        }
    }
    if (pairClosest != nullptr) output.add(pairSample, pairClosest);
}

/// One pair of `sample` with each element of `dest` closer than the largest distance, the closest first.
void addAllPairs(const BaseProximity::SPtr& sample, const ClosestSearch& search,
                 ClosestProximityAlgorithm::AlgorithmOutput& output) {
    const type::Vec3 p = sample->getPosition();
    struct Found {
        double distance;
        type::Vec3 position, center;
        BaseProximity::SPtr proximity;
    };
    std::vector<Found> found;
    for (const BaseElement::SPtr& element :
         Operations::TimeOfImpact::elementsAround(p, search.dest, search.maxDistance)) {
        const BaseProximity::SPtr closest = search.projectOnDest(p, element).prox;
        if (closest == nullptr) continue;
        closest->normalize();
        const type::Vec3 q = closest->getPosition();
        const double d = (p - q).norm();
        if (d >= search.maxDistance || !search.filter(sample, closest)) continue;
        const type::BoundingBox box = element->getBoundingBox();
        found.push_back({d, q, box.minBBox() + box.maxBBox(), closest});
    }
    // the elements come in the order of their addresses: those that share the closest point are told apart by their
    // positions, so that the result does not change from one run to the next
    std::sort(found.begin(), found.end(), [](const Found& a, const Found& b) {
        return std::tie(a.distance, a.position, a.center) < std::tie(b.distance, b.position, b.center);
    });
    for (const Found& f : found) output.add(sample, f.proximity);
}

/// One pair of the edge `element` with each edge of the triangles of `dest` closer than the largest distance, where
/// they are the closest to each other.
void addEdgePairs(const EdgeElement::SPtr& element, const ClosestSearch& search,
                  ClosestProximityAlgorithm::AlgorithmOutput& output) {
    const type::Vec3 p = element->getP0()->getPosition(), q = element->getP1()->getPosition();
    struct Found {
        double distance;
        type::Vec3 position, center;
        BaseProximity::SPtr first, second;
    };
    std::vector<Found> found;
    std::set<const EdgeElement*> seen;  // two triangles share an edge
    for (const BaseElement::SPtr& e : Operations::TimeOfImpact::elementsAround(p, q, search.dest, search.maxDistance)) {
        const auto& edges = e->edgeElements();
        for (auto it = edges.cbegin(); it != edges.cend(); it++) {
            const EdgeElement::SPtr& edge = *it;
            if (!seen.insert(edge.get()).second) continue;
            const type::Vec3 a = edge->getP0()->getPosition(), b = edge->getP1()->getPosition();
            const toolbox::ccd::SegmentClosest closest = toolbox::ccd::segmentSegmentClosest(p, q, a, b);
            if (closest.distance >= search.maxDistance) continue;
            const double length2 = (b - a).norm2();
            const double t =
                length2 > 0.0 ? std::clamp(dot(p + (q - p) * closest.s - a, b - a) / length2, 0.0, 1.0) : 0.0;
            const BaseProximity::SPtr first = EdgeProximity::create(element, 1.0 - closest.s, closest.s);
            const BaseProximity::SPtr second = EdgeProximity::create(edge, 1.0 - t, t);
            if (search.filter(first, second))
                found.push_back({closest.distance, second->getPosition(), a + b, first, second});
        }
    }
    std::sort(found.begin(), found.end(), [](const Found& a, const Found& b) {  // see addAllPairs
        return std::tie(a.distance, a.position, a.center) < std::tie(b.distance, b.position, b.center);
    });
    for (const Found& f : found) output.add(f.first, f.second);
}

/// What prevents a force from adding up the triangles of `surface` without counting their common edges twice; empty if
/// nothing does.
std::string defectsForAllPairs(const BaseGeometry& surface) {
    std::set<const BaseProximity*> vertices;
    std::set<type::Vec3> positions;
    std::set<std::array<const BaseProximity*, 3>> triangles;
    unsigned repeated = 0, flat = 0;
    for (auto it = surface.begin(); !it->end(); it++) {
        const auto triangle = std::dynamic_pointer_cast<TriangleElement>(it->element());
        if (triangle == nullptr) continue;
        std::array<const BaseProximity*, 3> corners = {triangle->getP0().get(), triangle->getP1().get(),
                                                       triangle->getP2().get()};
        const type::Vec3 a = corners[0]->getPosition(), b = corners[1]->getPosition(), c = corners[2]->getPosition();
        for (const BaseProximity* corner : corners)
            if (vertices.insert(corner).second) positions.insert(corner->getPosition());
        const double longest2 = std::max({(b - a).norm2(), (c - b).norm2(), (a - c).norm2()});
        if (!(cross(b - a, c - a).norm() > 1.0e-6 * longest2)) flat++;
        std::sort(corners.begin(), corners.end());
        if (!triangles.insert(corners).second) repeated++;
    }
    std::stringstream defects;
    if (vertices.size() > positions.size())
        defects << " " << vertices.size() - positions.size()
                << " vertices at the position of another one (merge them);";
    if (repeated > 0) defects << " " << repeated << " triangles given twice;";
    if (flat > 0) defects << " " << flat << " triangles whose vertices are on a line;";
    return defects.str();
}

}  // namespace

ClosestProximityAlgorithm::ClosestProximityAlgorithm()
    : l_from(initLink("from", "Link to the geometry whose elements are sampled (rod, shaft...).")),
      l_dest(initLink("dest", "Link to the geometry on which the closest proximities are searched (surface).")),
      d_output(initData(&d_output, "collisionOutput", "Pairs (sample, closest proximity) closer than 'distance'.")),
      d_samples(initData(&d_samples, 1, "samples", "Samples per edge of 'from' (at the middle of equal parts).")),
      d_projective(initData(&d_projective, true, "projective",
                            "One pair per edge, at the point of the edge closest to the surface (ignores 'samples').")),
      d_projectiveIterations(initData(
          &d_projectiveIterations, 8, "projectiveIterations",
          "Golden-section refinements of the position of the closest approach along the edge (with 'projective').")),
      d_distance(initData(&d_distance, std::numeric_limits<SReal>::max(), "distance",
                          "Farthest distance between the two proximities of a pair.")),
      d_allPairs(initData(&d_allPairs, false, "allPairs",
                          "One pair per sample and per element of 'dest' within 'distance', not only with the closest "
                          "element (for BarrierContactForceField).")),
      d_wholeEdges(
          initData(&d_wholeEdges, false, "wholeEdges",
                   "With allPairs, also the ends of the edges of 'from' and one pair per edge of 'dest' within "
                   "'distance': nothing passes between the samples (which can be 0).")),
      d_drawCollision(initData(&d_drawCollision, false, "drawcollision", "Draw the pairs.")),
      d_mergeDuplicates(initData(
          &d_mergeDuplicates, false, "mergeDuplicates",
          "Keep only the closest of the pairs that have the same point on both geometries (see the tolerances).")),
      d_mergeToleranceFrom(initData(&d_mergeToleranceFrom, 0.1, "mergeToleranceFrom",
                                    "Distance under which two points of 'from' are the same point (with "
                                    "mergeDuplicates and ccdContacts).")),
      d_mergeToleranceDest(initData(&d_mergeToleranceDest, 0.5, "mergeToleranceDest",
                                    "Distance under which two points of 'dest' are the same point (with "
                                    "mergeDuplicates and ccdContacts).")),
      d_numMerged(initData(&d_numMerged, 0, "numMerged", "Pairs removed by mergeDuplicates in the last detection.")),
      d_matchPairs(initData(&d_matchPairs, false, "matchPairs",
                            "Match the pairs with those of the previous step and publish the counts below.")),
      d_numPairs(initData(&d_numPairs, 0, "numPairs", "Pairs of the last detection (with matchPairs).")),
      d_numMatchedExact(
          initData(&d_numMatchedExact, 0, "numMatchedExact",
                   "Pairs found again on the same rod element and the same surface element (with matchPairs).")),
      d_numMatchedCoarse(
          initData(&d_numMatchedCoarse, 0, "numMatchedCoarse",
                   "Pairs found again on the same rod element but another surface element (with matchPairs).")),
      d_ccd(initData(&d_ccd, false, "ccd",
                     "Swept test of the edges/points of 'from' against 'dest' over the last step (report only).")),
      d_ccdMinDistance(
          initData(&d_ccdMinDistance, 0.0, "ccdMinDistance", "Separation that counts as a touch (with ccd).")),
      d_ccdTolerance(initData(&d_ccdTolerance, 0.1, "ccdTolerance",
                              "Relative tolerance of the swept tests (with ccd and ccdContacts).")),
      d_numSweptImpacts(initData(&d_numSweptImpacts, 0, "numSweptImpacts",
                                 "Elements that touched 'dest' during the last step (with ccd).")),
      d_sweptImpactTime(initData(&d_sweptImpactTime, -1.0, "sweptImpactTime",
                                 "Latest contact time in the last step, -1 if none (with ccd).")),
      d_numSweptCandidates(initData(&d_numSweptCandidates, 0, "numSweptCandidates",
                                    "Surface elements tested by the swept tests (with ccd).")),
      d_ccdContacts(initData(&d_ccdContacts, false, "ccdContacts",
                             "Add pairs for the elements without one whose free motion comes within "
                             "'ccdContactDistance' of 'dest' (needs a FreeMotionAnimationLoop).")),
      d_ccdContactDistance(initData(&d_ccdContactDistance, 0.0, "ccdContactDistance",
                                    "Separation at which the free motion gives a pair (with ccdContacts): use the "
                                    "contactDistance of the constraint.")),
      d_numCcdContacts(
          initData(&d_numCcdContacts, 0, "numCcdContacts", "Pairs added by ccdContacts in the last step.")) {
    d_numMerged.setReadOnly(true);
    d_numPairs.setReadOnly(true);
    d_numMatchedExact.setReadOnly(true);
    d_numMatchedCoarse.setReadOnly(true);
    d_numSweptImpacts.setReadOnly(true);
    d_sweptImpactTime.setReadOnly(true);
    d_numSweptCandidates.setReadOnly(true);
    d_numCcdContacts.setReadOnly(true);
}

void ClosestProximityAlgorithm::init() {
    BaseAlgorithm::init();
    // The free positions are known at CollisionBeginEvent only if the animation loop computes the free motion first.
    const auto* loop = getContext()->get<core::behavior::BaseAnimationLoop>(core::objectmodel::BaseContext::SearchRoot);
    const auto* parallel =
        loop ? dynamic_cast<const Data<bool>*>(loop->findData("parallelCollisionDetectionAndFreeMotion")) : nullptr;
    m_hasFreeMotion = parallel != nullptr && !parallel->getValue();
    if (d_ccdContacts.getValue() && !m_hasFreeMotion)
        msg_error() << "ccdContacts needs a FreeMotionAnimationLoop with parallelCollisionDetectionAndFreeMotion "
                       "false: it is ignored.";
}

bool ClosestProximityAlgorithm::givesAllPairs() const {
    return d_allPairs.getValue() && getMaxDistance() < std::numeric_limits<SReal>::max();
}

double ClosestProximityAlgorithm::getMaxDistance() const {
    double maxDistance = d_distance.getValue();
    for (const auto& filter : m_filters) {
        if (const auto* distanceFilter = dynamic_cast<const DistanceFilter*>(filter.get())) {
            // with radius profiles the filter bounds the gap between the surfaces: the points can be farther apart
            double reach = distanceFilter->d_distance.getValue();
            if (distanceFilter->l_radius1) reach += distanceFilter->l_radius1->maxRadius();
            if (distanceFilter->l_radius2) reach += distanceFilter->l_radius2->maxRadius();
            maxDistance = std::min(maxDistance, reach);
        }
    }
    return maxDistance;
}

bool ClosestProximityAlgorithm::acceptAtAnyDistance(const BaseProximity::SPtr& from,
                                                    const BaseProximity::SPtr& dest) const {
    for (const auto& filter : m_filters)
        if (dynamic_cast<const DistanceFilter*>(filter.get()) == nullptr && !filter->accept(from, dest)) return false;
    return true;
}

void ClosestProximityAlgorithm::doDetection() {
    detectSweptImpacts();
    detect();
    if (d_mergeDuplicates.getValue() && !givesAllPairs()) mergeDuplicatePairs();
    if (!d_ccdContacts.getValue()) updateMatching();  // otherwise once all the pairs of the step are known
}

void ClosestProximityAlgorithm::handleEvent(core::objectmodel::Event* event) {
    if (!d_ccdContacts.getValue() || !simulation::CollisionBeginEvent::checkEventType(event)) return;
    if (m_hasFreeMotion) {
        const sofa::helper::ScopedAdvancedTimer timer("ccdContacts - " + getName());
        addCcdContacts();
    }
    updateMatching();
}

void ClosestProximityAlgorithm::updateMatching() {
    if (!d_matchPairs.getValue()) return;
    m_matcher.update(d_output.getValue());
    d_numPairs.setValue(static_cast<int>(m_matcher.count()));
    d_numMatchedExact.setValue(static_cast<int>(m_matcher.exactCount()));
    d_numMatchedCoarse.setValue(static_cast<int>(m_matcher.coarseCount()));
}

void ClosestProximityAlgorithm::detect() {
    auto& output = *d_output.beginEdit();
    output.clear();
    m_detected.clear();

    ElementIterator::SPtr itFrom =
        (l_from != nullptr && l_dest != nullptr) ? l_from->begin() : ElementIterator::empty();
    if (itFrom->end()) {
        d_output.endEdit();
        return;
    }

    const auto createCenterProximity = Operations::CreateCenterProximity::Operation::get(itFrom->getTypeInfo());
    const ClosestSearch search{Operations::FindClosestProximity::Operation::get(l_dest),
                               Operations::Project::Operation::get(l_dest),
                               l_dest.get(),
                               getFilterFunc(),
                               [this](const BaseProximity::SPtr& from, const BaseProximity::SPtr& dest) {
                                   return acceptAtAnyDistance(from, dest);
                               },
                               getMaxDistance()};
    const bool allPairs = givesAllPairs();
    if (d_allPairs.getValue() && !allPairs && !m_allPairsRefused) {  // not in init: the filters may come later
        msg_error() << "allPairs needs a `distance`: only the closest pairs are given.  Reported once.";
        m_allPairsRefused = true;
    }
    if (allPairs && !m_surfaceChecked) {
        m_surfaceChecked = true;
        const std::string defects = defectsForAllPairs(*l_dest);
        if (!defects.empty())
            msg_warning() << "allPairs: the surface " << l_dest->getPathName() << " has" << defects
                          << " the forces that add up the pairs are wrong there.";
    }
    // elements with a parameter along them: straight edges and Hermite curves
    const bool hermite = itFrom->getTypeInfo() == typeid(HermiteEdgeElement);
    const bool edges = hermite || itFrom->getTypeInfo() == typeid(EdgeElement);

    const bool wholeEdges = d_wholeEdges.getValue() && allPairs && edges && !hermite;
    if (d_wholeEdges.getValue() && !wholeEdges && !m_wholeEdgesRefused) {
        msg_error() << "wholeEdges needs allPairs, a `distance` and straight edges in `from`: it is ignored.  Reported "
                       "once.";
        m_wholeEdgesRefused = true;
    }
    const int samples = std::max(wholeEdges ? 0 : 1, d_samples.getValue());
    std::set<const BaseProximity*> nodes;  // sampled already (with wholeEdges)

    for (; !itFrom->end(); itFrom++) {
        const BaseElement::SPtr element = itFrom->element();
        if (element == nullptr) continue;

        const unsigned before = output.size();
        if (wholeEdges) {
            const auto edge = std::static_pointer_cast<EdgeElement>(element);
            if (nodes.insert(edge->getP0().get()).second) addAllPairs(proximityAlong(edge, 0.0, false), search, output);
            if (nodes.insert(edge->getP1().get()).second) addAllPairs(proximityAlong(edge, 1.0, false), search, output);
            addEdgePairs(edge, search, output);
        }
        if (edges && d_projective.getValue() && !allPairs) {
            addClosestApproach(element, hermite, d_projectiveIterations.getValue(), search, output);
        } else {
            const int count = edges ? samples : 1;
            for (int s = 0; s < count; s++) {
                const BaseProximity::SPtr sample =
                    (count > 1) ? proximityAlong(element, (s + 0.5) / count, hermite) : createCenterProximity(element);
                if (sample == nullptr) continue;
                if (allPairs) {
                    addAllPairs(sample, search, output);
                    continue;
                }

                BaseProximity::SPtr closest;
                const double d = search(sample, search.maxDistance, closest, search.filter);
                if (closest == nullptr || d >= search.maxDistance) continue;
                output.add(sample, closest);
            }
        }
        if (output.size() > before) m_detected.insert(element.get());
    }

    d_output.endEdit();
}

bool ClosestProximityAlgorithm::isSamePair(const type::Vec3& fromA, const type::Vec3& destA, const type::Vec3& fromB,
                                           const type::Vec3& destB) const {
    return (fromA - fromB).norm() <= d_mergeToleranceFrom.getValue() &&
           (destA - destB).norm() <= d_mergeToleranceDest.getValue();
}

void ClosestProximityAlgorithm::mergeDuplicatePairs() {
    auto& output = *d_output.beginEdit();
    const unsigned n = output.size();
    std::vector<type::Vec3> from(n), dest(n);
    std::vector<double> distance(n);
    for (unsigned i = 0; i < n; i++) {
        from[i] = output[i].first->getPosition();
        dest[i] = output[i].second->getPosition();
        distance[i] = (from[i] - dest[i]).norm();
    }
    // a pair is dropped if an earlier-kept pair is the same on both sides and at most as far; if the new one is closer
    // it replaces it
    std::vector<unsigned> kept;
    kept.reserve(n);
    for (unsigned i = 0; i < n; i++) {
        const auto duplicate = std::find_if(kept.begin(), kept.end(),
                                            [&](unsigned j) { return isSamePair(from[i], dest[i], from[j], dest[j]); });
        if (duplicate == kept.end())
            kept.push_back(i);
        else if (distance[i] < distance[*duplicate])
            *duplicate = i;
    }
    d_numMerged.setValue(static_cast<int>(n - kept.size()));
    if (kept.size() == n) {
        d_output.endEdit();
        return;
    }
    std::sort(kept.begin(), kept.end());  // keep the order of detection
    AlgorithmOutput merged;
    for (unsigned j : kept) merged.add(output[j].first, output[j].second);
    output = std::move(merged);
    d_output.endEdit();
}

void ClosestProximityAlgorithm::detectSweptImpacts() {
    d_numSweptImpacts.setValue(0);
    d_sweptImpactTime.setValue(-1.0);
    d_numSweptCandidates.setValue(0);
    if (!d_ccd.getValue() || l_from == nullptr || l_dest == nullptr) {
        m_previousPositions.clear();
        m_previousSurface.clear();
        return;
    }
    // a vertex without history (first detection, topological change) is taken as at rest
    const auto surfaceMotion =
        Operations::TimeOfImpact::makeSurfaceMotion(l_dest.get(), [this](const BaseProximity::SPtr& vertex) {
            const auto previous = m_previousSurface.find(vertex.get());
            if (previous == m_previousSurface.end()) return type::Vec3(0, 0, 0);
            return type::Vec3(previous->second - vertex->getPosition());
        });
    int impacts = 0;
    unsigned candidates = 0;
    double latest = -1.0;
    std::map<const BaseElement*, std::vector<type::Vec3>> now;
    for (auto it = l_from->begin(); !it->end(); it++) {
        const BaseElement::SPtr element = it->element();
        if (element == nullptr) continue;
        const std::vector<type::Vec3> points = elementPoints(element, core::vec_id::write_access::position);
        if (points.empty()) continue;
        now[element.get()] = points;
        const auto previous = m_previousPositions.find(element.get());
        if (previous == m_previousPositions.end() || previous->second.size() != points.size()) continue;  // no history
        std::vector<type::Vec3> back(points.size());
        double moved = 0;
        for (unsigned k = 0; k < points.size(); k++) {
            back[k] = previous->second[k] - points[k];
            moved = std::max(moved, back[k].norm());
        }
        if (moved == 0.0 && surfaceMotion.largest == 0.0) continue;
        const auto r = Operations::TimeOfImpact::findFirstImpactPolyline(
            points, back, l_dest.get(), d_ccdMinDistance.getValue(), d_ccdTolerance.getValue(), surfaceMotion);
        candidates += r.candidates;
        if (!r.hit) continue;
        impacts++;
        latest = std::max(latest, 1.0 - r.t);  // reversed time: the earliest in reverse is the latest in forward time
    }
    m_previousPositions = std::move(now);
    m_previousSurface.clear();
    for (auto it = l_dest->begin(); !it->end(); it++)
        if (const auto triangle = std::dynamic_pointer_cast<TriangleElement>(it->element()))
            for (const auto& vertex : {triangle->getP0(), triangle->getP1(), triangle->getP2()})
                m_previousSurface[vertex.get()] = vertex->getPosition();
    d_numSweptImpacts.setValue(impacts);
    d_sweptImpactTime.setValue(latest);
    d_numSweptCandidates.setValue(static_cast<int>(candidates));
}

void ClosestProximityAlgorithm::addCcdContacts(core::VecCoordId predicted) {
    d_numCcdContacts.setValue(0);
    if (l_from == nullptr || l_dest == nullptr) return;
    ElementIterator::SPtr itFrom = l_from->begin();
    if (itFrom->end()) return;

    const auto createCenterProximity = Operations::CreateCenterProximity::Operation::get(itFrom->getTypeInfo());
    const auto projectOnDest = Operations::Project::Operation::get(l_dest);
    const auto surfaceMotion =
        Operations::TimeOfImpact::makeSurfaceMotion(l_dest.get(), [predicted](const BaseProximity::SPtr& vertex) {
            return type::Vec3(vertex->getPosition(predicted) - vertex->getPosition());
        });
    // An element and a surface that move less than this, together, cannot come within ccdContactDistance from farther
    // than the reach of the detection.
    const double detectedMotion = getMaxDistance() - d_ccdContactDistance.getValue();

    auto& output = *d_output.beginEdit();
    const unsigned detected = output.size();
    for (; !itFrom->end(); itFrom++) {
        const BaseElement::SPtr element = itFrom->element();
        if (element == nullptr || m_detected.count(element.get()) != 0) continue;
        const std::vector<type::Vec3> points = elementPoints(element, core::vec_id::write_access::position);
        if (points.empty()) continue;
        std::vector<type::Vec3> motion = elementPoints(element, predicted);
        double largestMotion = 0.0;
        for (unsigned k = 0; k < points.size(); k++) {
            motion[k] -= points[k];
            largestMotion = std::max(largestMotion, motion[k].norm());
        }
        if (largestMotion + surfaceMotion.largest <= detectedMotion) continue;

        if (!addImpactPair(element, points, motion, surfaceMotion, 0.0, 1.0, createCenterProximity, projectOnDest,
                           output))
            continue;
        if (points.size() == 1) continue;
        // Each end on its own: it can arrive later than the first point of the element that touches the surface (an
        // element that lands flat, or that turns while it arrives).
        addImpactPair(element, {points.front()}, {motion.front()}, surfaceMotion, 0.0, 0.0, createCenterProximity,
                      projectOnDest, output);
        addImpactPair(element, {points.back()}, {motion.back()}, surfaceMotion, 1.0, 1.0, createCenterProximity,
                      projectOnDest, output);
    }
    d_numCcdContacts.setValue(static_cast<int>(output.size() - detected));
    d_output.endEdit();
}

bool ClosestProximityAlgorithm::addImpactPair(const BaseElement::SPtr& element, const std::vector<type::Vec3>& points,
                                              const std::vector<type::Vec3>& motion,
                                              const Operations::TimeOfImpact::SurfaceMotion& surfaceMotion,
                                              double uFirst, double uLast,
                                              const Operations::CreateCenterProximity::FUNC& centerProximity,
                                              const Operations::Project::FUNC& projectOnDest, AlgorithmOutput& output) {
    const auto impact = Operations::TimeOfImpact::findFirstImpactPolyline(
        points, motion, l_dest.get(), d_ccdContactDistance.getValue(), d_ccdTolerance.getValue(), surfaceMotion);
    if (!impact.hit) return false;
    const auto triangle = std::dynamic_pointer_cast<TriangleElement>(impact.surface);
    if (triangle == nullptr) return false;

    // where the moving points are the closest to that triangle at the time of impact
    const std::array<type::Vec3, 3> vertices = {triangle->getP0()->getPosition(), triangle->getP1()->getPosition(),
                                                triangle->getP2()->getPosition()};
    const auto displacements = surfaceMotion.of(*triangle);
    const auto at = toolbox::ccd::polylineTriangleClosest(points, motion, vertices, displacements, impact.t);
    type::Vec3 position = points[at.segment] + motion[at.segment] * impact.t;
    if (points.size() > 1) {
        const type::Vec3 next = points[at.segment + 1] + motion[at.segment + 1] * impact.t;
        position += (next - position) * at.s;
    }

    // the point of the triangle that is met, brought back with the triangle to the current positions
    if (surfaceMotion.displacement) {
        std::array<type::Vec3, 3> met;
        for (int k = 0; k < 3; k++) met[k] = vertices[k] + displacements[k] * impact.t;
        const type::Vec3 weights = toolbox::ccd::barycentricCoordinates(
            toolbox::ccd::closestPointOnTriangle(position, met[0], met[1], met[2]), met[0], met[1], met[2]);
        position = vertices[0] * weights[0] + vertices[1] * weights[1] + vertices[2] * weights[2];
    }

    // the same material points as proximities of `from` and of the surface
    BaseProximity::SPtr sample;
    if (std::dynamic_pointer_cast<PointElement>(element)) {
        sample = centerProximity(element);
    } else {
        const double segments = std::max<double>(1.0, points.size() - 1.0);
        const double u = uFirst + (uLast - uFirst) * (at.segment + at.s) / segments;
        sample = proximityAlong(element, u, std::dynamic_pointer_cast<HermiteEdgeElement>(element) != nullptr);
    }
    const BaseProximity::SPtr closest = projectOnDest(position, impact.surface).prox;
    if (sample == nullptr || closest == nullptr) return true;
    closest->normalize();

    if (!acceptAtAnyDistance(sample, closest)) return true;
    const type::Vec3 from = sample->getPosition(), dest = closest->getPosition();
    for (const auto& pair : output)
        if (isSamePair(from, dest, pair.first->getPosition(), pair.second->getPosition())) return true;
    output.add(sample, closest);
    return true;
}

void ClosestProximityAlgorithm::draw(const core::visual::VisualParams* vparams) {
    if (!vparams->displayFlags().getShowCollisionModels() && !d_drawCollision.getValue()) return;
    vparams->drawTool()->disableLighting();
    for (const auto& pair : d_output.getValue())
        vparams->drawTool()->drawLine(pair.first->getPosition(), pair.second->getPosition(),
                                      type::RGBAColor(0, 1, 0, 1));
}

}  // namespace sofa::collisionalgorithm
