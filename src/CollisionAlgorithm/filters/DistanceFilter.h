#pragma once

#include <CollisionAlgorithm/BaseAlgorithm.h>
#include <CollisionAlgorithm/config.h>
#include <CollisionAlgorithm/geometry/RadiusProfile.h>

namespace sofa::collisionalgorithm {

/*!
 * \brief The DistanceFilter class
 * accepts proximities which positions are within a limited distance from each other
 */
class SOFA_COLLISIONALGORITHM_API DistanceFilter : public BaseAlgorithm::BaseFilter {
public:
    SOFA_CLASS(DistanceFilter, BaseFilter);

    Data<double> d_distance;

    typedef core::objectmodel::SingleLink<DistanceFilter, RadiusProfile,
                                          BaseLink::FLAG_STOREPATH | BaseLink::FLAG_STRONGLINK>
        ProfileLink;
    /// optional radii of the first and of the second proximity: the distance is then the gap between the surfaces
    ProfileLink l_radius1, l_radius2;

    DistanceFilter()
        : d_distance(initData(&d_distance, std::numeric_limits<double>::max(), "distance", "Min distance")),
          l_radius1(initLink("radius1", "radius profile of the first proximity (optional)")),
          l_radius2(initLink("radius2", "radius profile of the second proximity (optional)")) {
    }

    bool accept(const BaseProximity::SPtr& p1, const BaseProximity::SPtr& p2) const override {
        double gap = (p1->getPosition() - p2->getPosition()).norm();
        if (l_radius1) gap -= l_radius1->radiusAt(p1);
        if (l_radius2) gap -= l_radius2->radiusAt(p2);
        return gap < d_distance.getValue();
    }
};

}  // namespace sofa::collisionalgorithm
