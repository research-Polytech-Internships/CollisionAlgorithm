#include <CollisionAlgorithm/elements/TetrahedronElement.h>
#include <CollisionAlgorithm/operations/CreateCenterProximity.h>
#include <CollisionAlgorithm/operations/Project.h>
#include <CollisionAlgorithm/proximity/TetrahedronProximity.h>
#include <CollisionAlgorithm/toolbox/TetrahedronToolBox.h>

#include <limits>

namespace sofa::collisionalgorithm::toolbox {

Operations::CreateCenterProximity::Result TetrahedronToolBox::createCenterProximity(
    const TetrahedronElement::SPtr& tetra) {
    return TetrahedronProximity::create(tetra, 1.0 / 4.0, 1.0 / 4.0, 1.0 / 4.0, 1.0 / 4.0);
}

Operations::ContainsPointInElement::Result TetrahedronToolBox::containsPoint(const type::Vec3& P,
                                                                             const TetrahedronElement::SPtr& tetra) {
    TetrahedronProximity::SPtr prox = TetrahedronProximity::create(tetra, 1.0 / 4.0, 1.0 / 4.0, 1.0 / 4.0, 1.0 / 4.0);
    double f0(prox->f0()), f1(prox->f1()), f2(prox->f2()), f3(prox->f3());
    return isInTetra(P, tetra->getTetrahedronInfo(), f0, f1, f2, f3);
}

Operations::Project::Result TetrahedronToolBox::project(const type::Vec3& P, const TetrahedronElement::SPtr& tetra) {
    double fact[4];
    projectOnTetra(P, tetra->getTetrahedronInfo(), fact[0], fact[1], fact[2], fact[3]);

    BaseProximity::SPtr prox = TetrahedronProximity::create(tetra, fact[0], fact[1], fact[2], fact[3]);
    prox->normalize();

    double dist = (prox->getPosition() - P).norm();

    return Operations::Project::Result(dist, prox);
}

void TetrahedronToolBox::projectOnTetra(const type::Vec3d projectP, const TetrahedronElement::TetraInfo& teinfo,
                                        double& fact_u, double& fact_v, double& fact_w, double& fact_x) {
    computeTetraBaryCoords(projectP, teinfo, fact_u, fact_v, fact_w, fact_x);
}

void TetrahedronToolBox::computeTetraBaryCoords(const type::Vec3d& P, const TetrahedronElement::TetraInfo& tinfo,
                                                double& fact_u, double& fact_v, double& fact_w, double& fact_x) {
    type::Vec3d e = P - tinfo.P0;

    if (tinfo.V0 == 0.0) {
        fact_v = 0.0;
        fact_w = 0.0;
        fact_x = 0.0;
        fact_u = 1.0;
        return;
    }

    double Va = 1.0 / 6.0 * dot(e, tinfo.ax2Cax3);
    double Vb = 1.0 / 6.0 * dot(tinfo.ax1, e.cross(tinfo.ax3));
    double Vc = 1.0 / 6.0 * dot(tinfo.ax1, tinfo.ax2.cross(e));

    fact_v = Va / tinfo.V0;
    fact_w = Vb / tinfo.V0;
    fact_x = Vc / tinfo.V0;
    fact_u = 1.0 - (fact_v + fact_w + fact_x);
}

bool TetrahedronToolBox::isInTetra(const type::Vec3d& P, const TetrahedronElement::TetraInfo& tinfo, double& fact_u,
                                   double& fact_v, double& fact_w, double& fact_x) {
    computeTetraBaryCoords(P, tinfo, fact_u, fact_v, fact_w, fact_x);
    if (tinfo.V0 == 0.0) return false;
    // The rounding can put a point of a face, an edge or a vertex slightly out of all the tetrahedra that share it.
    constexpr double tolerance = 1.0e-9;
    return fact_u >= -tolerance && fact_v >= -tolerance && fact_w >= -tolerance && fact_x >= -tolerance;
}

void TetrahedronToolBox::normalize(const type::Vec3d& P0, const type::Vec3d& P1, const type::Vec3d& P2,
                                   const type::Vec3d& P3, double& f0, double& f1, double& f2, double& f3) {
    // The closest point is on a face that has P on its outer side.  Near an edge or a vertex there are two or three of
    // them, and any may be the one.
    const type::Vec3d vertices[4] = {P0, P1, P2, P3};
    const double f[4] = {f0, f1, f2, f3};
    const type::Vec3 P = (P0 * f0) + (P1 * f1) + (P2 * f2) + (P3 * f3);
    double closest = std::numeric_limits<double>::max();
    for (unsigned i = 0; i < 4; i++) {
        if (!(f[i] < 0)) continue;
        const unsigned a = i == 0 ? 1 : 0, b = i <= 1 ? 2 : 1, c = i == 3 ? 2 : 3;  // the face opposite to the vertex i
        TriangleElement::TriangleInfo tinfo;
        tinfo.update(vertices[a], vertices[b], vertices[c]);
        double fa, fb, fc;
        toolbox::TriangleToolBox::projectOnTriangle(P, tinfo, fa, fb, fc);
        toolbox::TriangleToolBox::normalize(vertices[a], vertices[b], vertices[c], fa, fb, fc);
        const double distance = (vertices[a] * fa + vertices[b] * fb + vertices[c] * fc - P).norm2();
        if (!(distance < closest)) continue;
        closest = distance;
        double result[4];
        result[i] = 0;
        result[a] = fa;
        result[b] = fb;
        result[c] = fc;
        f0 = result[0];
        f1 = result[1];
        f2 = result[2];
        f3 = result[3];
    }
}

}  // namespace sofa::collisionalgorithm::toolbox
