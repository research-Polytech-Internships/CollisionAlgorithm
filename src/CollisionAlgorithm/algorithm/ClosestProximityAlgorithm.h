#pragma once

#include <CollisionAlgorithm/BaseAlgorithm.h>
#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/BaseOperation.h>
#include <CollisionAlgorithm/DataDetectionOutput.h>
#include <CollisionAlgorithm/config.h>
#include <CollisionAlgorithm/operations/CreateCenterProximity.h>
#include <CollisionAlgorithm/operations/Project.h>
#include <CollisionAlgorithm/operations/TimeOfImpact.h>
#include <CollisionAlgorithm/toolbox/ProximityKey.h>

#include <map>
#include <set>
#include <vector>

namespace sofa::collisionalgorithm {

/*!
 * \brief For samples taken on the elements of a geometry (`from`), finds the closest proximity on another geometry
 * (`dest`) and outputs the pairs (sample, closest) that are within `distance`.
 *
 * It is the contact detection of a thin object (rod, wire, needle shaft) against a surface, without the puncture and
 * insertion phases of InsertionAlgorithm.  Per element of `from`:
 *  - `samples` points are taken at the middle of `samples` equal parts of the element (edges only; any other kind of
 *    element, a point for instance, gives one sample, itself or its centre);
 *  - the closest proximity on `dest` is searched for each sample, within `distance` and accepted by the filters;
 *  - with `projective` (edges only), the samples are replaced by one pair per edge, placed where the edge is closest
 *    to the surface: the distance to `dest` is evaluated at both ends and in the middle, then refined by
 *    `projectiveIterations` golden-section steps in the best bracket (a few closest-proximity queries per edge that is
 *    within reach, a single one for the others).
 *  - with `allPairs`, every sample gives one pair with each element of `dest` within `distance`, the closest first, and
 *    not only with the closest element.  A point in a concave corner is then held by both faces: with one pair, the
 *    direction of the contact jumps from one face to the other, and an iteration that detects again at every position
 *    does not converge.  It is made for the forces that know how to add up the elements that share an edge
 *    (BarrierContactForceField of ConstraintGeometry); a constraint would count them several times.  The pairs of a
 *    sample follow each other and share the same proximity of `from`.  The edges take their `samples`: `projective`
 *    and `mergeDuplicates` are ignored.  `distance` must be set, and the triangles
 *    that touch must share their vertices (a warning tells of a mesh with vertices or triangles given twice).
 *  - with `wholeEdges` as well (straight edges, against triangles), no part of an edge is left out: besides its
 *    `samples`, which can then be 0, its two ends are sampled (a node shared by two edges once), and the edge gives one
 *    pair with each edge of the triangles of `dest` within `distance`, at the points where they are the closest.  Both
 *    proximities of these pairs are EdgeProximity.  This is all that can touch: a node against a face, the inside of
 *    an edge against an edge or a vertex of the surface.
 * Without `wholeEdges`, use a PointGeometry on the same positions as `from` to also test the nodes of an EdgeGeometry.
 *
 * Fast motions.  The detection above looks at the positions at the start of the step: an element that is farther than
 * `distance` and moves more than that in one step can cross a thin surface without ever giving a pair.  Two options
 * based on a continuous collision detection (toolbox/TimeOfImpact.h) deal with it, both off by default.  The surface
 * can move and deform during the step, each vertex on a straight line (its broad phase must then not be static):
 *  - `ccd` only reports, after the fact, the elements whose path over the last step touched the surface;
 *  - `ccdContacts` prevents it: once the free motion is known (CollisionBeginEvent of a FreeMotionAnimationLoop), the
 *    elements to which the detection gave no pair are swept from `position` to `freePosition`, against the surface that
 *    moves from `position` to `freePosition` as well, and a pair is added for
 *    each one, and each of its ends, that comes within `ccdContactDistance` of the surface.  The constraint built on
 *    that pair then acts in the same step.  The elements that have a pair are left to it, and so are those whose
 *    motion, added to the largest one of the surface, is less than `distance - ccdContactDistance`: with an unlimited
 * `distance` nothing is added. The added pairs are ordinary pairs: the constraint keeps the sample on one side of the
 * plane given by its normal. Near the border of an open surface this can block a motion that would pass beside it.
 */
class SOFA_COLLISIONALGORITHM_API ClosestProximityAlgorithm : public BaseAlgorithm {
public:
    SOFA_CLASS(ClosestProximityAlgorithm, BaseAlgorithm);

    typedef core::objectmodel::SingleLink<ClosestProximityAlgorithm, BaseGeometry,
                                          BaseLink::FLAG_STOREPATH | BaseLink::FLAG_STRONGLINK>
        GeomLink;
    typedef DetectionOutput<BaseProximity, BaseProximity> AlgorithmOutput;

    GeomLink l_from, l_dest;
    Data<AlgorithmOutput> d_output;
    Data<int> d_samples;
    Data<bool> d_projective;
    Data<int> d_projectiveIterations;
    Data<SReal> d_distance;
    Data<bool> d_allPairs;
    Data<bool> d_wholeEdges;
    Data<bool> d_drawCollision;
    /// Keep one pair of several that have the same point on both sides (two edges of the rod keep the same node, facing
    /// the same point of the surface).  The pair with the smallest distance is kept.  Off by default.
    Data<bool> d_mergeDuplicates;
    Data<SReal> d_mergeToleranceFrom;  ///< two pairs are duplicates if their points on 'from' are closer than this ...
    Data<SReal> d_mergeToleranceDest;  ///< ... and their points on 'dest' are closer than this
    Data<int> d_numMerged;             ///< pairs removed from the last detection (with mergeDuplicates)
    /// Match the pairs of every step with those of the previous step (see PairMatcher) and publish the counts.
    Data<bool> d_matchPairs;
    Data<int> d_numPairs;  ///< pairs of the last detection
    /// pairs on the same rod element AND the same surface element as in the previous step
    Data<int> d_numMatchedExact;
    /// pairs on the same rod element only (the contact moved to another surface element)
    Data<int> d_numMatchedCoarse;

    /// Swept test (continuous collision detection): are the edges (or points) of `from` that moved since the previous
    /// detection, or that `dest` moved toward, crossing or touching `dest` along their paths?  The paths of the last
    /// step are swept in reverse, from the current positions back to the previous ones, because the elements of `dest`
    /// and its broad phase are at the current positions. It only reports: the pairs are not changed.
    Data<bool> d_ccd;
    Data<SReal> d_ccdMinDistance;  ///< separation under which the past path is said to touch the surface (with ccd)
    Data<SReal> d_ccdTolerance;    ///< relative tolerance of the conservative advancement (see toolbox/TimeOfImpact.h)
    Data<int> d_numSweptImpacts;   ///< elements whose path touched `dest` during the last step
    /// latest contact time in the last step ([0, 1], 0 = previous positions); -1 if none
    Data<SReal> d_sweptImpactTime;
    Data<int> d_numSweptCandidates;  ///< surface elements tested by the swept tests of the last detection
    /// Add pairs for the elements whose predicted motion (position to freePosition) comes close to `dest`.
    Data<bool> d_ccdContacts;
    Data<SReal> d_ccdContactDistance;  ///< separation at which the predicted motion gives a pair (with ccdContacts)
    Data<int> d_numCcdContacts;        ///< pairs added by ccdContacts in the last step

    ClosestProximityAlgorithm();

    void init() override;

    void doDetection() override;

    /// Adds the pairs of `ccdContacts` when the free motion has been computed.
    void handleEvent(core::objectmodel::Event* event) override;

    /*!
     * \brief Adds to the output a pair for every element of `from`, and every end of element, whose straight motion
     * from the current positions to the positions `predicted` comes within `ccdContactDistance` of `dest`.  Only the
     * elements to which the last detection gave no pair, and whose motion added to the largest one of `dest` is
     * more than `distance - ccdContactDistance`.  `dest` moves to the positions `predicted` of its own state.  The
     * pair is made of the point of the element that arrives first (a proximity of `from`) and of the point of
     * the surface that it meets (a material point: where it is now, not where they meet).  A pair that duplicates an
     * existing one (merge tolerances) is not added.  The filters apply, except DistanceFilter: the two proximities of
     * such a pair can be far apart at the current positions.
     *
     * Called with the free positions by handleEvent; public so that it can be used with other predicted positions.
     */
    void addCcdContacts(core::VecCoordId predicted = core::vec_id::write_access::freePosition);

    /// Matching of the pairs with the previous step's (filled when `matchPairs` is true).
    const PairMatcher& pairMatcher() const {
        return m_matcher;
    }

    void draw(const core::visual::VisualParams* vparams) override;

    /// Smallest of `distance` and of the `distance` of the DistanceFilters of this algorithm.
    double getMaxDistance() const;
    /// Whether every filter accepts the pair, except the limits on its distance (DistanceFilter).
    bool acceptAtAnyDistance(const BaseProximity::SPtr& from, const BaseProximity::SPtr& dest) const;

protected:
    void detect();
    /// `allPairs` is set, and `distance` makes it usable
    bool givesAllPairs() const;
    void mergeDuplicatePairs();
    void updateMatching();
    void detectSweptImpacts();

    /*!
     * Sweeps `points` (an element of `from`, or one of its ends) moving by `motion` and adds the pair of its first
     * impact, if any.  The points are spread along the element from the parameter `uFirst` to `uLast`.
     * Returns true if there is an impact, whether or not the pair was kept.
     */
    bool addImpactPair(const BaseElement::SPtr& element, const std::vector<type::Vec3>& points,
                       const std::vector<type::Vec3>& motion,
                       const Operations::TimeOfImpact::SurfaceMotion& surfaceMotion, double uFirst, double uLast,
                       const Operations::CreateCenterProximity::FUNC& centerProximity,
                       const Operations::Project::FUNC& projectOnDest, AlgorithmOutput& output);

    /// True if two pairs have the same points on both geometries (merge tolerances).
    bool isSamePair(const type::Vec3& fromA, const type::Vec3& destA, const type::Vec3& fromB,
                    const type::Vec3& destB) const;

    /// vertices of `from` (samples of a Hermite curve) at the previous detection (with ccd)
    std::map<const BaseElement*, std::vector<type::Vec3>> m_previousPositions;
    /// vertices of `dest` at the previous detection (with ccd)
    std::map<const BaseProximity*, type::Vec3> m_previousSurface;
    PairMatcher m_matcher;
    bool m_allPairsRefused = false;           ///< reported already
    bool m_wholeEdgesRefused = false;         ///< reported already
    bool m_surfaceChecked = false;            ///< the mesh of `dest`, for allPairs
    std::set<const BaseElement*> m_detected;  ///< elements of `from` to which the last detection gave a pair
    bool m_hasFreeMotion = false;             ///< freePosition is computed before CollisionBeginEvent
};

}  // namespace sofa::collisionalgorithm
