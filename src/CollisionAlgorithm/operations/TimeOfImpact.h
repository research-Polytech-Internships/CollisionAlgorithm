#pragma once

#include <CollisionAlgorithm/BaseOperation.h>
#include <CollisionAlgorithm/config.h>
#include <CollisionAlgorithm/elements/EdgeElement.h>
#include <CollisionAlgorithm/elements/PointElement.h>
#include <CollisionAlgorithm/elements/TriangleElement.h>

#include <array>
#include <functional>
#include <set>
#include <vector>

namespace sofa::collisionalgorithm::Operations::TimeOfImpact {

struct Result {
    bool hit = false;       ///< the distance reaches minDistance during the step
    double t = 1.0;         ///< conservative time of impact in [0, 1] (1 when there is no hit)
    bool supported = true;  ///< false when the type of the moving element is not handled
};

/**
 * Time of impact of a moving element (point or edge) against a surface element, each vertex moving on a straight
 * line over the step. The operation is looked up with the type of the SURFACE element (triangle for now), which must
 * be the LAST parameter: the registry only checks the type of the last parameter.
 * Parameters: moving element, its vertex displacements, the surface vertex displacements, minDistance,
 * relativeTolerance, surface element.
 *
 * displacementMoving / displacementSurface give the displacement of each vertex over the step, in the order of the
 * vertices of the element (P0, P1, ...). The element positions are the positions at the start of the step.
 * See toolbox/TimeOfImpact.h for the guarantee (never later than the first contact).
 */
class SOFA_COLLISIONALGORITHM_API Operation
    : public GenericOperation<Operation, Result, const BaseElement::SPtr&, const std::vector<type::Vec3>&,
                              const std::vector<type::Vec3>&, double, double, const BaseElement::SPtr&> {
public:
    Result defaultFunc(const BaseElement::SPtr&, const std::vector<type::Vec3>&, const std::vector<type::Vec3>&, double,
                       double, const BaseElement::SPtr&) const override {
        Result r;
        r.supported = false;
        return r;
    }

    void notFound(const std::type_info& id) const override {
        std::cerr << "ERROR the operation TimeOfImpact is not registered for type = "
                  << sofa::helper::NameDecoder::decodeFullName(id) << std::endl;
    }
};

typedef Operation::FUNC FUNC;

struct FirstImpact {
    bool hit = false;
    double t = 1.0;             ///< earliest conservative time of impact over the candidates
    BaseElement::SPtr surface;  ///< the surface element the closest to the moving element at that time
    unsigned candidates = 0;    ///< surface elements whose box the motion can reach, hence tested (cost indicator)
    bool supported = true;
};

/**
 * Earliest impact of a moving element (point or edge, vertex displacements given) against a STATIC surface geometry.
 * Candidates are the surface elements whose bounding box overlaps the box swept by the element over the step, inflated
 * by minDistance; the broad phase of the surface, if any, limits the elements looked at. For a moving surface,
 * see findFirstImpactPolyline.
 */
SOFA_COLLISIONALGORITHM_API FirstImpact findFirstImpact(const BaseElement::SPtr& moving,
                                                        const std::vector<type::Vec3>& displacementMoving,
                                                        BaseGeometry* surface, double minDistance = 0.0,
                                                        double relativeTolerance = 0.1);

/// Displacements of the vertices of a triangle, in the order P0, P1, P2.
typedef std::array<type::Vec3, 3> TriangleMotion;

/// Motion of the triangles of a surface over the step. A default-constructed one is that of a surface at rest.
struct SOFA_COLLISIONALGORITHM_API SurfaceMotion {
    std::function<type::Vec3(const BaseProximity::SPtr&)> displacement;  ///< of a vertex; empty: at rest
    double largest = 0.0;  ///< largest displacement of a vertex, which bounds how far a triangle can come from

    TriangleMotion of(const TriangleElement& triangle) const;
};

/// Motion of the triangles of `surface` given by the displacement of each vertex (at rest if none of them moves).
SOFA_COLLISIONALGORITHM_API SurfaceMotion
makeSurfaceMotion(BaseGeometry* surface, const std::function<type::Vec3(const BaseProximity::SPtr&)>& displacement);

/**
 * Same as findFirstImpact for a polyline given by explicit points, each with its displacement (a point, an edge, or a
 * Hermite curve sampled at the start of the step) against the TRIANGLES of a surface, at rest or moving
 * by `surfaceMotion` (each vertex on a straight line). The positions of the elements, and the broad phase of the
 * surface if any, are those of the start of the step. See toolbox::ccd::polylineTriangle for what the sampling does and
 * does not cover.
 */
SOFA_COLLISIONALGORITHM_API FirstImpact findFirstImpactPolyline(const std::vector<type::Vec3>& points,
                                                                const std::vector<type::Vec3>& displacements,
                                                                BaseGeometry* surface, double minDistance = 0.0,
                                                                double relativeTolerance = 0.1,
                                                                const SurfaceMotion& surfaceMotion = SurfaceMotion());

/// Elements of `surface` whose bounding box comes within `distance` of P along each axis: all those within that
/// distance, and a few others. In a set ordered by addresses, which changes from one run to the next.
SOFA_COLLISIONALGORITHM_API std::set<BaseElement::SPtr> elementsAround(const type::Vec3& P, BaseGeometry* surface,
                                                                       double distance);

/// Same for the segment [P, Q].
SOFA_COLLISIONALGORITHM_API std::set<BaseElement::SPtr> elementsAround(const type::Vec3& P, const type::Vec3& Q,
                                                                       BaseGeometry* surface, double distance);

/// Proximities that describe an element along its length, for the sweeps: the vertices of a point or of an edge, 9
/// samples of a Hermite curve. Empty for any other element.
SOFA_COLLISIONALGORITHM_API std::vector<BaseProximity::SPtr> sweptPoints(const BaseElement::SPtr& element);

/**
 * Part of a displacement, in [0, 1], over which no element of `from` (points, edges, Hermite curves) loses more than
 * the fraction 1 - keptFraction of its distance to a triangle of `dest`, counted from minDistance: see
 * toolbox::ccd::safeStep, also for the elements that start under minDistance. It is meant to limit the step of a
 * solver.
 *
 * The surface is oriented: its front is the side from which the vertices of the triangles turn counterclockwise. The
 * part of an element that starts behind the plane of a triangle is not limited by it, and can thus come back, unless
 * the triangle turns and a point of that part could come to the front and go behind again. It may then end closer to
 * that triangle than the kept fraction. Nothing is lost on a closed surface, where an element that is outside meets the
 * front of a triangle first.
 *
 * `displacement` is a vector of the states of both geometries (each reads its own); the positions, and the broad phase
 * of `dest` if any, must be the current ones: a surface that moved since its cells were filled is not found. Every
 * vertex is moved on a straight line. A point carried by a frame that turns by an angle a leaves that line by about
 * a^2 / 2 times its distance to the frame: it can go through a wall thinner than that. The same holds between the
 * samples of a curve. The gaps must stay larger than about 1e-6 times the size of the triangles.
 */
SOFA_COLLISIONALGORITHM_API double largestSafeStep(BaseGeometry* from, BaseGeometry* dest,
                                                   core::VecDerivId displacement, double minDistance,
                                                   double keptFraction);

}  // namespace sofa::collisionalgorithm::Operations::TimeOfImpact
