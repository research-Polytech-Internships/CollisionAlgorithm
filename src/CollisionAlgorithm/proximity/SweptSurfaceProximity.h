#pragma once

#include <CollisionAlgorithm/proximity/HermiteEdgeProximity.h>

namespace sofa::collisionalgorithm {

/*!
 * \brief The point of the surface of a swept volume that touches: the point C(t) of a Hermite curve between two rigid
 * frames plus an arm (from the axis to the surface, world frame) carried by the cross section, whose rotation is the
 * linear interpolation of those of the frames.
 *
 * A force on it gives the force of the centre point and the moment arm x force on the frames.  Along the arm (the
 * contact normal of a circular section) there is no moment: only the tangential forces, friction, change.
 *
 * getPosition() is the point of the axis, so that directions and radii are those of the centre curve.  The free
 * position adds the displacement of the surface point due to the rotation of the section during the free motion,
 * theta x arm, which is what a friction constraint must cancel; it is orthogonal to the arm, so that the gap along the
 * normal is unchanged.
 */
class SweptSurfaceProximity : public BaseProximity {
public:
    typedef std::shared_ptr<SweptSurfaceProximity> SPtr;
    typedef sofa::defaulttype::Rigid3dTypes RigidTypes;
    typedef HermiteEdgeElement::Frames Frames;

    SweptSurfaceProximity(const HermiteEdgeProximity::SPtr& centre, const type::Vec3& arm)
        : m_centre(centre), m_arm(arm) {
    }

    static SPtr create(const HermiteEdgeProximity::SPtr& centre, const type::Vec3& arm) {
        return std::make_shared<SweptSurfaceProximity>(centre, arm);
    }

    /// rows of the Jacobian of the surface point for a direction n
    static void jacobian(const Frames& f, double t, const type::Vec3& arm, const type::Vec3& n, double fact,
                         RigidTypes::Deriv& onFrame0, RigidTypes::Deriv& onFrame1) {
        toolbox::HermiteEdgeToolBox::jacobian(f, t, n, fact, onFrame0, onFrame1);
        const type::Vec3 moment = cross(arm, n) * fact;
        onFrame0.getVOrientation() += moment * (1.0 - t);
        onFrame1.getVOrientation() += moment * t;
    }

    static type::Vec3 velocity(const Frames& f, double t, const type::Vec3& arm, const RigidTypes::Deriv& v0,
                               const RigidTypes::Deriv& v1) {
        return toolbox::HermiteEdgeToolBox::velocity(f, t, v0, v1) +
               cross(v0.getVOrientation() * (1.0 - t) + v1.getVOrientation() * t, arm);
    }

    /// rotation vector (world frame) that takes the orientation `from` to `to`
    template <class Quat>
    static type::Vec3 rotationBetween(const Quat& from, const Quat& to) {
        const Quat d = to * from.inverse();
        const double sign = d[3] < 0.0 ? -1.0 : 1.0;
        const type::Vec3 v(sign * d[0], sign * d[1], sign * d[2]);
        const double s = v.norm();
        return s > 1e-15 ? type::Vec3(v * (2.0 * std::atan2(s, sign * d[3]) / s)) : type::Vec3(v * 2.0);
    }

    type::Vec3 getPosition(core::VecCoordId v = core::vec_id::write_access::position) const override {
        const type::Vec3 p = m_centre->getPosition(v);
        if (!(v == core::vec_id::write_access::freePosition)) return p;
        const auto element = m_centre->element();
        const double t = m_centre->t();
        const type::Vec3 theta0 = rotationBetween(element->getP0()->getRigidPosition().getOrientation(),
                                                  element->getP0()->getRigidPosition(v).getOrientation());
        const type::Vec3 theta1 = rotationBetween(element->getP1()->getRigidPosition().getOrientation(),
                                                  element->getP1()->getRigidPosition(v).getOrientation());
        return p + cross(theta0 * (1.0 - t) + theta1 * t, m_arm);
    }

    type::Vec3 getVelocity(core::VecDerivId v = core::vec_id::write_access::velocity) const override {
        const auto element = m_centre->element();
        return velocity(element->frames(), m_centre->t(), m_arm, element->getP0()->getRigidVelocity(v),
                        element->getP1()->getRigidVelocity(v));
    }

    void buildJacobianConstraint(core::MultiMatrixDerivId cId, const sofa::type::vector<sofa::type::Vec3>& dir,
                                 double fact, Index constraintId) const override {
        const auto element = m_centre->element();
        const Frames f = element->frames();
        sofa::type::vector<RigidTypes::Deriv> rows0, rows1;
        for (const auto& n : dir) {
            RigidTypes::Deriv r0, r1;
            jacobian(f, m_centre->t(), m_arm, n, fact, r0, r1);
            rows0.push_back(r0);
            rows1.push_back(r1);
        }
        element->getP0()->buildDerivJacobianConstraint(cId, rows0, 1.0, constraintId);
        element->getP1()->buildDerivJacobianConstraint(cId, rows1, 1.0, constraintId);
    }

    void storeLambda(const core::ConstraintParams* cParams, core::MultiVecDerivId res, Index cid_global,
                     Index cid_local, const sofa::linearalgebra::BaseVector* lambda) const override {
        m_centre->storeLambda(cParams, res, cid_global, cid_local, lambda);
    }

    const HermiteEdgeProximity::SPtr& centre() const {
        return m_centre;
    }

    const type::Vec3& arm() const {
        return m_arm;
    }

    BaseProximity::SPtr copy() override {
        return create(m_centre, m_arm);
    }

    const std::type_info& getTypeInfo() const override {
        return typeid(SweptSurfaceProximity);
    }

    ProximityType getProximityType() const override {
        return ProximityType::HermiteEdge;
    }

    bool isNormalized() const override {
        return m_centre->isNormalized();
    }

    void normalize() override {
        m_centre->normalize();
    }

    double* getBaryCoord() override {
        return m_centre->getBaryCoord();
    }

private:
    HermiteEdgeProximity::SPtr m_centre;
    type::Vec3 m_arm;
};

}  // namespace sofa::collisionalgorithm
