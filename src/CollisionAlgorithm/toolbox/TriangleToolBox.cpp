#include <CollisionAlgorithm/proximity/TriangleProximity.h>
#include <CollisionAlgorithm/toolbox/EdgeToolBox.h>
#include <CollisionAlgorithm/toolbox/TriangleToolBox.h>

#include <limits>

namespace sofa::collisionalgorithm::toolbox {

Operations::CreateCenterProximity::Result TriangleToolBox::createCenterProximity(const TriangleElement::SPtr& tri) {
    return TriangleProximity::create(tri, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
}

Operations::ContainsPointInElement::Result TriangleToolBox::containsPoint(const type::Vec3& P,
                                                                          const TriangleElement::SPtr& tri) {
    TriangleProximity::SPtr prox = TriangleProximity::create(tri, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
    double f0(prox->f0()), f1(prox->f1()), f2(prox->f2());
    return isInTriangle(P, tri->getTriangleInfo(), f0, f1, f2);
}

// Barycentric coordinates are computed according to
// http://gamedev.stackexchange.com/questions/23743/whats-the-most-efficient-way-to-find-barycentric-coordinates
Operations::Project::Result TriangleToolBox::project(const type::Vec3& P, const TriangleElement::SPtr& tri) {
    double fact_u, fact_v, fact_w;
    projectOnTriangle(P, tri->getTriangleInfo(), fact_u, fact_v, fact_w);

    TriangleProximity::SPtr prox = TriangleProximity::create(tri, fact_u, fact_v, fact_w);
    prox->normalize();

    double dist = (prox->getPosition() - P).norm();

    return Operations::Project::Result(dist, prox);
}

void TriangleToolBox::computeTriangleBaryCoords(const type::Vec3d& proj_P, const TriangleElement::TriangleInfo& tinfo,
                                                double& fact_u, double& fact_v, double& fact_w) {
    type::Vec3d v2 = proj_P - tinfo.P0;

    double d20 = dot(v2, tinfo.v0);
    double d21 = dot(v2, tinfo.v1);

    fact_v = (tinfo.d11 * d20 - tinfo.d01 * d21) * tinfo.invDenom;
    fact_w = (tinfo.d00 * d21 - tinfo.d01 * d20) * tinfo.invDenom;
    fact_u = 1.0 - fact_v - fact_w;
}

void TriangleToolBox::projectOnTriangle(const type::Vec3d projectP, const TriangleElement::TriangleInfo& tinfo,
                                        double& fact_u, double& fact_v, double& fact_w) {
    type::Vec3d x1x2 = projectP - tinfo.P0;

    // corrdinate on the plane
    double c0 = dot(x1x2, tinfo.ax1);
    double c1 = dot(x1x2, tinfo.ax2);
    type::Vec3d proj_P = tinfo.P0 + tinfo.ax1 * c0 + tinfo.ax2 * c1;

    computeTriangleBaryCoords(proj_P, tinfo, fact_u, fact_v, fact_w);
}

bool TriangleToolBox::isInTriangle(const type::Vec3d& P, const TriangleElement::TriangleInfo& tinfo, double& fact_u,
                                   double& fact_v, double& fact_w) {
    computeTriangleBaryCoords(P, tinfo, fact_u, fact_v, fact_w);
    if ((fact_u < 0 || fact_u > 1) || (fact_v < 0 || fact_v > 1) || (fact_w < 0 || fact_w > 1)) return false;
    return true;
}

void TriangleToolBox::normalize(const type::Vec3d& P0, const type::Vec3d& P1, const type::Vec3d& P2, double& f0,
                                double& f1, double& f2) {
    // The closest point is on an edge that has P on its outer side.  Past an obtuse angle there are two of them, and
    // either may be the one.
    const type::Vec3d vertices[3] = {P0, P1, P2};
    const double f[3] = {f0, f1, f2};
    const type::Vec3 P = (P0 * f0) + (P1 * f1) + (P2 * f2);
    double closest = std::numeric_limits<double>::max();
    for (unsigned i = 0; i < 3; i++) {
        if (!(f[i] < 0)) continue;
        const unsigned a = i == 0 ? 1 : 0, b = i == 2 ? 1 : 2;  // the edge opposite to the vertex i
        double fa, fb;
        toolbox::EdgeToolBox::projectOnEdge(P, vertices[a], vertices[b], fa, fb);
        toolbox::EdgeToolBox::normalize(vertices[a], vertices[b], fa, fb);
        const double distance = (vertices[a] * fa + vertices[b] * fb - P).norm2();
        if (!(distance < closest)) continue;
        closest = distance;
        double result[3];
        result[i] = 0;
        result[a] = fa;
        result[b] = fb;
        f0 = result[0];
        f1 = result[1];
        f2 = result[2];
    }
}

}  // namespace sofa::collisionalgorithm::toolbox
