#include <CollisionAlgorithm/elements/EdgeElement.h>
#include <CollisionAlgorithm/elements/PointElement.h>
#include <CollisionAlgorithm/elements/TetrahedronElement.h>
#include <CollisionAlgorithm/elements/TriangleElement.h>
#include <CollisionAlgorithm/proximity/TetrahedronProximity.h>
#include <sofa/gl/gl.h>

namespace sofa::collisionalgorithm {

template class SOFA_COLLISIONALGORITHM_API ElementContainer<TetrahedronElement>;

void TetrahedronElement::update() {
    m_tinfo.update(getP0()->getPosition(), getP1()->getPosition(), getP2()->getPosition(), getP3()->getPosition());
}

void TetrahedronElement::draw(const core::visual::VisualParams* vparams) {
    type::Vec3 p0 = getP0()->getPosition();
    type::Vec3 p1 = getP1()->getPosition();
    type::Vec3 p2 = getP2()->getPosition();
    type::Vec3 p3 = getP3()->getPosition();

    if (vparams && vparams->displayFlags().getShowWireFrame()) {
        glBegin(GL_LINES);
        // Base triangle edges
        glVertex3dv(p0.data());
        glVertex3dv(p1.data());
        glVertex3dv(p1.data());
        glVertex3dv(p2.data());
        glVertex3dv(p2.data());
        glVertex3dv(p0.data());

        // Edges connecting to apex p3
        glVertex3dv(p0.data());
        glVertex3dv(p3.data());
        glVertex3dv(p1.data());
        glVertex3dv(p3.data());
        glVertex3dv(p2.data());
        glVertex3dv(p3.data());
        glEnd();
    } else {
        glBegin(GL_TRIANGLES);
        // Face 0: (p0, p1, p2)
        glVertex3dv(p0.data());
        glVertex3dv(p1.data());
        glVertex3dv(p2.data());

        // Face 1: (p0, p2, p3)
        glVertex3dv(p0.data());
        glVertex3dv(p2.data());
        glVertex3dv(p3.data());

        // Face 2: (p0, p3, p1)
        glVertex3dv(p0.data());
        glVertex3dv(p3.data());
        glVertex3dv(p1.data());

        // Face 3: (p1, p3, p2)
        glVertex3dv(p1.data());
        glVertex3dv(p3.data());
        glVertex3dv(p2.data());
        glEnd();
    }
}

TetrahedronElement::SPtr TetrahedronElement::create(
    const PointElement::SPtr& p0, const PointElement::SPtr& p1, const PointElement::SPtr& p2,
    const PointElement::SPtr& p3, const EdgeElement::SPtr& e0, const EdgeElement::SPtr& e1, const EdgeElement::SPtr& e2,
    const EdgeElement::SPtr& e3, const EdgeElement::SPtr& e4, const EdgeElement::SPtr& e5,
    const TriangleElement::SPtr& tri0, const TriangleElement::SPtr& tri1, const TriangleElement::SPtr& tri2,
    const TriangleElement::SPtr& tri3) {
    TetrahedronElement::SPtr res = TetrahedronElement::SPtr(new TetrahedronElement());

    res->m_pointElements.insert(p0);
    res->m_pointElements.insert(p1);
    res->m_pointElements.insert(p2);
    res->m_pointElements.insert(p3);

    res->m_edgeElements.insert(e0);
    res->m_edgeElements.insert(e1);
    res->m_edgeElements.insert(e2);
    res->m_edgeElements.insert(e3);
    res->m_edgeElements.insert(e4);
    res->m_edgeElements.insert(e5);

    res->m_triangleElements.insert(tri0);
    res->m_triangleElements.insert(tri1);
    res->m_triangleElements.insert(tri2);
    res->m_triangleElements.insert(tri3);

    return res;
}

TetrahedronElement::SPtr TetrahedronElement::create(const BaseProximity::SPtr& prox0, const BaseProximity::SPtr& prox1,
                                                    const BaseProximity::SPtr& prox2,
                                                    const BaseProximity::SPtr& prox3) {
    PointElement::SPtr p0 = PointElement::create(prox0);
    PointElement::SPtr p1 = PointElement::create(prox1);
    PointElement::SPtr p2 = PointElement::create(prox2);
    PointElement::SPtr p3 = PointElement::create(prox3);

    EdgeElement::SPtr e0 = EdgeElement::create(p0, p1);
    EdgeElement::SPtr e1 = EdgeElement::create(p1, p2);
    EdgeElement::SPtr e2 = EdgeElement::create(p2, p0);

    EdgeElement::SPtr e3 = EdgeElement::create(p3, p0);
    EdgeElement::SPtr e4 = EdgeElement::create(p3, p1);
    EdgeElement::SPtr e5 = EdgeElement::create(p3, p2);

    TriangleElement::SPtr t0 = TriangleElement::create(p0, p1, p2, e0, e1, e2);
    TriangleElement::SPtr t1 = TriangleElement::create(p0, p1, p3, e0, e4, e3);
    TriangleElement::SPtr t2 = TriangleElement::create(p1, p2, p3, e1, e5, e4);
    TriangleElement::SPtr t3 = TriangleElement::create(p0, p2, p3, e2, e5, e3);

    return TetrahedronElement::create(p0, p1, p2, p3, e0, e1, e2, e3, e4, e5, t0, t1, t2, t3);
}

}  // namespace sofa::collisionalgorithm
