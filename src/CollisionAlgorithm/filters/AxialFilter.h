#pragma once

#include <CollisionAlgorithm/BaseAlgorithm.h>
#include <CollisionAlgorithm/config.h>
#include <CollisionAlgorithm/proximity/HermiteEdgeProximity.h>

#include <string>

namespace sofa::collisionalgorithm {

/*!
 * \brief The AxialFilter class
 * Keeps the pairs (p1, p2), p2 on a Hermite curve, according to the axial part a = (p1 - p2).tangent of the offset.
 *
 * At the closest point inside a curve the offset is orthogonal to the tangent (a = 0).  At the end of the curve the
 * closest point is clamped and the offset has an axial part: positive past the forward end (the tip of a tube: the rod
 * has left it, nothing to keep it in), negative behind the start end (the base of a tube).  A constraint on the
 * transverse offset of a pair behind the base acts as a straight extension of the tube, a guide, behind its base.
 *
 * `keep`:
 *   notBeyond (default)  a <= tolerance: the interior and the guide behind the start, not the part past the tip
 *   inside               |a| <= tolerance: the interior only
 *   behind               a < -tolerance: the part behind the start of the curve.  Only for a curve of ONE edge: on a
 *                        curve of several edges the clamped start of every edge, ahead of the point, passes
 * Proximities that are not on a Hermite curve are accepted.
 */
class SOFA_COLLISIONALGORITHM_API AxialFilter : public BaseAlgorithm::BaseFilter {
public:
    SOFA_CLASS(AxialFilter, BaseFilter);

    Data<double> d_tolerance;
    Data<std::string> d_keep;

    AxialFilter()
        : d_tolerance(
              initData(&d_tolerance, 0.01, "tolerance",
                       "Largest axial part of the offset still taken as zero (of the length unit of the scene)")),
          d_keep(initData(&d_keep, std::string("notBeyond"), "keep", "notBeyond, inside or behind (see the class)")) {
    }

    void init() override {
        BaseFilter::init();
        const std::string& keep = d_keep.getValue();
        if (keep != "notBeyond" && keep != "inside" && keep != "behind")
            msg_error() << "keep must be notBeyond, inside or behind, got " << keep;
    }

    bool accept(const BaseProximity::SPtr& p1, const BaseProximity::SPtr& p2) const override {
        const auto hermite = std::dynamic_pointer_cast<HermiteEdgeProximity>(p2);
        if (hermite == nullptr) return true;
        const type::Vec3 tangent = hermite->getTangent();
        if (tangent.norm2() == 0.0) return true;
        const double axial = dot(p1->getPosition() - p2->getPosition(), tangent);
        const double tolerance = d_tolerance.getValue();
        const std::string& keep = d_keep.getValue();
        if (keep == "inside") return std::abs(axial) <= tolerance;
        if (keep == "behind") return axial < -tolerance;
        return axial <= tolerance;
    }
};

}  // namespace sofa::collisionalgorithm
