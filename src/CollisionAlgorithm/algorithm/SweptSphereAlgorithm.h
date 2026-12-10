#pragma once

#include <CollisionAlgorithm/BaseAlgorithm.h>
#include <CollisionAlgorithm/DataDetectionOutput.h>
#include <CollisionAlgorithm/geometry/RadiusProfile.h>
#include <CollisionAlgorithm/toolbox/SweptSphere.h>

namespace sofa::collisionalgorithm {

/*!
 * \brief Contact detection between sphere-swept volumes.
 *
 * `from` is a curve (Hermite or straight edges) with a radius; `dest` is a curve, a triangle surface or a set of
 * points, with a radius too (0 by default).  For each pair of elements, the pairs of proximities at the local minima
 * of the gap |a - b| - ra - rb are output when the gap is under `alarm`.  With `contained`, `from` is inside the bore
 * swept along `dest` (whose radii are the bore radii) and the gap is the radial play rb - |a - b| - ra; one pair per
 * element of `from`, at its smallest play, or at its second end with `projective` = false (one pair per node).
 *
 * All element pairs are examined, those whose boxes are farther apart than alarm + radii being skipped: there is no
 * broad phase.
 */
class SweptSphereAlgorithm : public BaseAlgorithm {
public:
    SOFA_CLASS(SweptSphereAlgorithm, BaseAlgorithm);

    typedef core::objectmodel::SingleLink<SweptSphereAlgorithm, RadiusProfile,
                                          BaseLink::FLAG_STOREPATH | BaseLink::FLAG_STRONGLINK>
        ProfileLink;
    typedef DetectionOutput<BaseProximity, BaseProximity> AlgorithmOutput;

    ProfileLink l_from, l_dest;
    Data<AlgorithmOutput> d_output;
    Data<double> d_alarm;
    Data<bool> d_contained, d_projective;
    Data<type::vector<double>> d_gaps;
    Data<double> d_minGap;
    Data<int> d_numPairs;

    SweptSphereAlgorithm()
        : l_from(initLink("from", "radius profile of the curve")),
          l_dest(initLink("dest", "radius profile of the other geometry (curve, triangles or points)")),
          d_output(initData(&d_output, "collisionOutput", "pairs whose gap is under 'alarm'")),
          d_alarm(initData(&d_alarm, std::numeric_limits<double>::max(), "alarm", "gap under which a pair is output")),
          d_contained(initData(&d_contained, false, "contained", "'from' is inside the bore swept along 'dest'")),
          d_projective(initData(&d_projective, true, "projective",
                                "with 'contained': at the smallest play of each element, not at its second end")),
          d_gaps(initData(&d_gaps, "gaps", "gap of each pair, in the order of the output")),
          d_minGap(initData(&d_minGap, 0.0, "minGap", "smallest gap found (even above 'alarm' when examined)")),
          d_numPairs(initData(&d_numPairs, 0, "numPairs", "number of pairs")) {
        d_output.setReadOnly(true);
        d_gaps.setReadOnly(true);
        d_minGap.setReadOnly(true);
        d_numPairs.setReadOnly(true);
    }

    void init() override {
        BaseAlgorithm::init();
        if (!l_from || !l_dest || !l_from->l_geometry || !l_dest->l_geometry)
            msg_error() << "'from' and 'dest' must be radius profiles with a geometry";
    }

    void doDetection() override {
        AlgorithmOutput& output = *d_output.beginWriteOnly();
        output.clear();
        type::vector<double>& gaps = *d_gaps.beginWriteOnly();
        gaps.clear();
        m_minGap = std::numeric_limits<double>::max();
        m_found.clear();
        if (l_from && l_dest && l_from->l_geometry && l_dest->l_geometry) {
            if (d_contained.getValue())
                detectContained();
            else
                detectOutside();
        }
        for (const Found& f : m_found) {
            output.add(f.first, f.second);
            gaps.push_back(f.gap);
        }
        d_numPairs.setValue(int(m_found.size()));
        d_minGap.setValue(m_minGap);
        d_gaps.endEdit();
        d_output.endEdit();
    }

private:
    typedef toolbox::swept::Segment Segment;

    struct Found {
        BaseProximity::SPtr first, second;
        double gap;
    };

    struct Curve {
        BaseElement::SPtr element;
        Segment segment;
        type::BoundingBox box;                              // of the centre curve
        const BaseProximity* node[2] = {nullptr, nullptr};  // its end control points

        BaseProximity::SPtr proximity(double u) const {
            if (const auto h = std::dynamic_pointer_cast<HermiteEdgeElement>(element))
                return HermiteEdgeProximity::create(h, u);
            return EdgeProximity::create(std::static_pointer_cast<EdgeElement>(element), 1.0 - u, u);
        }
    };

    bool curveOf(const BaseElement::SPtr& element, const RadiusProfile& profile, Curve& curve) {
        BaseProximity::SPtr p0, p1;
        if (const auto h = std::dynamic_pointer_cast<HermiteEdgeElement>(element)) {
            const auto f = h->frames();
            p0 = h->getP0(), p1 = h->getP1();
            curve.segment = {f.c0, f.c1, f.e0 * (f.scale * f.length), f.e1 * (f.scale * f.length), 0.0, 0.0};
        } else if (const auto e = std::dynamic_pointer_cast<EdgeElement>(element)) {
            p0 = e->getP0(), p1 = e->getP1();
            curve.segment = Segment::line(p0->getPosition(), p1->getPosition(), 0.0, 0.0);
        } else {
            return false;
        }
        curve.segment.r0 = profile.radiusAt(p0);
        curve.segment.r1 = profile.radiusAt(p1);
        const double slope = curve.segment.radiusSlope();
        if (slope >= 1.0) {
            msg_error() << "radius varying too fast on " << profile.l_geometry->getPathName() << " (|dr/ds| = " << slope
                        << " >= 1): element ignored";
            return false;
        }
        curve.element = element;
        curve.node[0] = p0.get(), curve.node[1] = p1.get();
        curve.box = element->getBoundingBox();
        return true;
    }

    std::vector<Curve> curvesOf(const RadiusProfile& profile) {
        std::vector<Curve> curves;
        BaseGeometry* g = profile.l_geometry.get();
        for (auto it = g->begin(); it != g->end(); it++) {
            Curve c;
            if (curveOf(it->element(), profile, c)) curves.push_back(c);
        }
        return curves;
    }

    /// True if `u` is an end of the curve `a` and the gap, given by gapAt(segment, parameter), is still decreasing on
    /// a curve that continues `a` beyond that end: the minimum found on `a` is then not one of the whole rod.
    template <class F>
    static bool goesOn(const Curve& a, double u, double value, const std::vector<Curve>& curves, const F& gapAt) {
        constexpr double atEnd = 1e-6, step = 1e-4;
        const int end = (u < atEnd) ? 0 : (u > 1.0 - atEnd) ? 1 : -1;
        if (end < 0) return false;
        for (const Curve& other : curves) {
            if (other.element == a.element) continue;
            for (int k = 0; k < 2; k++)
                if (other.node[k] == a.node[end] &&
                    gapAt(other.segment, k == 0 ? step : 1.0 - step) < value - 1e-9 * (1.0 + std::abs(value)))
                    return true;
        }
        return false;
    }

    static bool farApart(const type::BoundingBox& a, const type::BoundingBox& b, double reach) {
        for (int i = 0; i < 3; i++)
            if (a.minBBox()[i] - b.maxBBox()[i] > reach || b.minBBox()[i] - a.maxBBox()[i] > reach) return true;
        return false;
    }

    /// keeps the pair, unless the same two points were already found by a neighbouring element
    void keep(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second, double gap) {
        m_minGap = std::min(m_minGap, gap);
        if (gap >= d_alarm.getValue()) return;
        const type::Vec3 a = first->getPosition(), b = second->getPosition();
        const double tolerance = 1e-6 * (1.0 + (a - b).norm());
        for (const Found& f : m_found)
            if ((f.first->getPosition() - a).norm() < tolerance && (f.second->getPosition() - b).norm() < tolerance)
                return;
        m_found.push_back({first, second, gap});
    }

    void detectOutside() {
        const RadiusProfile& destProfile = *l_dest;
        const std::vector<Curve> curves = curvesOf(*l_from);
        BaseGeometry* dest = destProfile.l_geometry.get();
        const double alarm = d_alarm.getValue();
        std::vector<Curve> destCurves;
        for (auto it = dest->begin(); it != dest->end(); it++) {
            const BaseElement::SPtr element = it->element();
            if (std::dynamic_pointer_cast<TriangleElement>(element) || std::dynamic_pointer_cast<PointElement>(element))
                continue;
            Curve c;
            if (curveOf(element, destProfile, c)) destCurves.push_back(c);
        }
        for (const Curve& a : curves) {
            for (auto it = dest->begin(); it != dest->end(); it++) {
                const BaseElement::SPtr element = it->element();
                const double reach = alarm + a.segment.maxRadius() + destProfile.maxRadius();
                if (farApart(a.box, element->getBoundingBox(), reach)) continue;

                if (const auto triangle = std::dynamic_pointer_cast<TriangleElement>(element)) {
                    const type::Vec3 p0 = triangle->getP0()->getPosition(), p1 = triangle->getP1()->getPosition(),
                                     p2 = triangle->getP2()->getPosition();
                    const double thickness = destProfile.radiusAt(triangle->getP0());
                    for (const auto& m : toolbox::swept::segmentTriangle(a.segment, p0, p1, p2, thickness)) {
                        if (goesOn(a, m.u, m.value, curves, [&](const Segment& s, double u) {
                                const type::Vec3 p = s.position(u),
                                                 w = toolbox::swept::closestBarycentric(p, p0, p1, p2);
                                return (p - p0 * w[0] - p1 * w[1] - p2 * w[2]).norm() - s.radius(u) - thickness;
                            }))
                            continue;
                        const type::Vec3 w = toolbox::swept::closestBarycentric(a.segment.position(m.u), p0, p1, p2);
                        keep(a.proximity(m.u), TriangleProximity::create(triangle, w[0], w[1], w[2]), m.value);
                    }
                } else if (const auto point = std::dynamic_pointer_cast<PointElement>(element)) {
                    const BaseProximity::SPtr p = point->getP0();
                    const type::Vec3 c = p->getPosition();
                    const double rp = destProfile.radiusAt(p);
                    for (const auto& m : toolbox::swept::segmentPoint(a.segment, c, rp))
                        if (!goesOn(a, m.u, m.value, curves, [&](const Segment& s, double u) {
                                return (s.position(u) - c).norm() - s.radius(u) - rp;
                            }))
                            keep(a.proximity(m.u), p, m.value);
                } else {
                    const auto found = std::find_if(destCurves.begin(), destCurves.end(),
                                                    [&](const Curve& c) { return c.element == element; });
                    if (found == destCurves.end()) continue;
                    const Curve& b = *found;
                    for (const auto& m : toolbox::swept::segmentSegment(a.segment, b.segment)) {
                        const type::Vec3 onA = a.segment.position(m.u), onB = b.segment.position(m.v);
                        const double ra = a.segment.radius(m.u), rb = b.segment.radius(m.v);
                        if (goesOn(a, m.u, m.value, curves,
                                   [&](const Segment& s, double u) {
                                       return (s.position(u) - onB).norm() - s.radius(u) - rb;
                                   }) ||
                            goesOn(b, m.v, m.value, destCurves, [&](const Segment& s, double v) {
                                return (s.position(v) - onA).norm() - s.radius(v) - ra;
                            }))
                            continue;
                        keep(a.proximity(m.u), b.proximity(m.v), m.value);
                    }
                }
            }
        }
    }

    void detectContained() {
        const std::vector<Curve> inner = curvesOf(*l_from), outer = curvesOf(*l_dest);
        if (outer.empty()) return;
        for (const Curve& a : inner) {
            const Curve* best = nullptr;
            double bestV = 0.0;
            // largest play over the outer elements, at u
            auto play = [&](double u) {
                double value = -std::numeric_limits<double>::max();
                for (const Curve& b : outer) {
                    const auto m = toolbox::swept::playInBore(a.segment, u, b.segment);
                    if (m.value > value) value = m.value, best = &b, bestV = m.u;
                }
                return value;
            };
            const double u = d_projective.getValue() ? toolbox::swept::globalMinimum(play, 1e-6, 8).u : 1.0;
            const double gap = play(u);
            keep(a.proximity(u), best->proximity(bestV), gap);
        }
    }

    std::vector<Found> m_found;
    double m_minGap = 0.0;
};

}  // namespace sofa::collisionalgorithm
