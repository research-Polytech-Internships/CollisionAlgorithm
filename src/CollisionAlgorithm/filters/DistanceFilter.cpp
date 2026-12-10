#include <CollisionAlgorithm/filters/AxialFilter.h>
#include <CollisionAlgorithm/filters/DistanceFilter.h>
#include <sofa/core/ObjectFactory.h>

namespace sofa::collisionalgorithm {
void registerDistanceFilter(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(sofa::core::ObjectRegistrationData(
                                 "This class filters detected proximities based on their distance from source")
                                 .add<DistanceFilter>());
    // registered here so that the header-only filter needs no new source file
    factory->registerObjects(sofa::core::ObjectRegistrationData(
                                 "Rejects the pairs whose first proximity lies beyond the forward end of the Hermite "
                                 "curve of the second one")
                                 .add<AxialFilter>());
}
}  // namespace sofa::collisionalgorithm
