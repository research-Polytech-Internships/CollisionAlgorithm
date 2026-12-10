#pragma once

#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/config.h>
#include <CollisionAlgorithm/proximity/EdgeProximity.h>
#include <CollisionAlgorithm/proximity/HermiteEdgeProximity.h>
#include <CollisionAlgorithm/proximity/PointProximity.h>
#include <CollisionAlgorithm/proximity/TriangleProximity.h>

#include <map>

namespace sofa::collisionalgorithm {

/*!
 * \brief The radius of a geometry seen as a sphere-swept volume: one value per control point (or one for all), linear
 * along the edges, curves and triangles.  The geometry itself is unchanged: the same one can be used with or without
 * a radius.  No radii: a radius of 0.
 */
class RadiusProfile : public core::objectmodel::BaseObject {
public:
    SOFA_CLASS(RadiusProfile, core::objectmodel::BaseObject);

    core::objectmodel::SingleLink<RadiusProfile, BaseGeometry, BaseLink::FLAG_STOREPATH | BaseLink::FLAG_STRONGLINK>
        l_geometry;
    Data<type::vector<double>> d_radii;

    RadiusProfile()
        : l_geometry(initLink("geometry", "geometry that gets a radius")),
          d_radii(initData(&d_radii, "radii", "one radius per control point of the geometry, or a single one")) {
    }

    void init() override {
        if (!l_geometry) msg_error() << "a geometry is required";
        for (double r : d_radii.getValue())
            if (!(r >= 0.0)) msg_error() << "radii must not be negative";
    }

    /// radius of the control point `index`
    double radius(std::size_t index) const {
        const auto& r = d_radii.getValue();
        if (r.empty()) return 0.0;
        if (r.size() == 1) return r[0];
        if (index < r.size()) return r[index];
        msg_error() << "no radius for the control point " << index << " (" << r.size() << " given)";
        return 0.0;
    }

    double maxRadius() const {
        double m = 0.0;
        for (double r : d_radii.getValue()) m = std::max(m, r);
        return m;
    }

    /// radius at a proximity of the geometry (or at one of its control points)
    double radiusAt(const BaseProximity::SPtr& proximity) const {
        if (d_radii.getValue().size() <= 1) return radius(0);
        if (const auto h = std::dynamic_pointer_cast<HermiteEdgeProximity>(proximity))
            return (1.0 - h->t()) * radiusAt(h->element()->getP0()) + h->t() * radiusAt(h->element()->getP1());
        if (const auto e = std::dynamic_pointer_cast<EdgeProximity>(proximity))
            return e->f0() * radiusAt(e->element()->getP0()) + e->f1() * radiusAt(e->element()->getP1());
        if (const auto t = std::dynamic_pointer_cast<TriangleProximity>(proximity))
            return t->f0() * radiusAt(t->element()->getP0()) + t->f1() * radiusAt(t->element()->getP1()) +
                   t->f2() * radiusAt(t->element()->getP2());
        if (const auto p = std::dynamic_pointer_cast<PointProximity>(proximity)) return radiusAt(p->element()->getP0());

        auto& points = l_geometry->pointElements();
        if (m_index.size() != points.size() || !m_index.count(proximity.get())) {
            m_index.clear();
            for (unsigned i = 0; i < points.size(); i++) m_index[points[i]->getP0().get()] = i;
        }
        const auto found = m_index.find(proximity.get());
        if (found != m_index.end()) return radius(found->second);
        msg_error() << "this proximity is not one of " << l_geometry->getPathName();
        return 0.0;
    }

private:
    mutable std::map<const BaseProximity*, std::size_t> m_index;
};

}  // namespace sofa::collisionalgorithm
