#include <CollisionAlgorithm/elements/EdgeElement.h>
#include <CollisionAlgorithm/elements/PointElement.h>
#include <CollisionAlgorithm/elements/TetrahedronElement.h>
#include <CollisionAlgorithm/elements/TriangleElement.h>
#include <CollisionAlgorithm/proximity/FixedProximity.h>
#include <CollisionAlgorithm/toolbox/EdgeToolBox.h>
#include <CollisionAlgorithm/toolbox/PointToolBox.h>
#include <CollisionAlgorithm/toolbox/TetrahedronToolBox.h>
#include <CollisionAlgorithm/toolbox/TriangleToolBox.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

using namespace sofa::collisionalgorithm;

namespace {

BaseProximity::SPtr fixedPoint(double x, double y, double z) {
    return BaseProximity::SPtr(new FixedProximity(sofa::type::Vec3(x, y, z)));
}

}  // namespace

TEST(ProjectTest, EdgeProjectionIsClampedToTheSegment) {
    const auto edge = EdgeElement::create(fixedPoint(0, 0, 0), fixedPoint(1, 0, 0));
    const sofa::type::Vec3 P(2, 0, 0);

    const Operations::Project::Result result = toolbox::EdgeToolBox::project(P, edge);

    ASSERT_NE(result.prox, nullptr);
    EXPECT_TRUE(result.prox->isNormalized());
    EXPECT_NEAR(result.prox->getPosition()[0], 1.0, 1e-12);
    EXPECT_NEAR(result.prox->getPosition()[1], 0.0, 1e-12);
    EXPECT_NEAR(result.prox->getPosition()[2], 0.0, 1e-12);
    // The returned point and the returned distance must describe the same point.
    EXPECT_NEAR(result.distance, (P - result.prox->getPosition()).norm(), 1e-12);
}

TEST(ProjectTest, TriangleProjectionIsClampedToTheTriangle) {
    const auto triangle = TriangleElement::create(fixedPoint(0, 0, 0), fixedPoint(1, 0, 0), fixedPoint(0, 1, 0));
    const sofa::type::Vec3 P(2, 2, 0);

    const Operations::Project::Result result = toolbox::TriangleToolBox::project(P, triangle);

    ASSERT_NE(result.prox, nullptr);
    EXPECT_TRUE(result.prox->isNormalized());
    // The projection of P on the triangle's plane is outside the triangle: the
    // closest point is the middle of the hypotenuse.
    EXPECT_NEAR(result.prox->getPosition()[0], 0.5, 1e-12);
    EXPECT_NEAR(result.prox->getPosition()[1], 0.5, 1e-12);
    EXPECT_NEAR(result.prox->getPosition()[2], 0.0, 1e-12);
    EXPECT_NEAR(result.distance, (P - result.prox->getPosition()).norm(), 1e-12);
    EXPECT_NEAR(result.distance, std::sqrt(4.5), 1e-12);
}

// Past an obtuse angle, a point is outside two edges at once and the closest one may be either.
TEST(ProjectTest, TriangleProjectionIsTheClosestPointPastAnObtuseAngle) {
    const sofa::type::Vec3 vertices[3] = {{0, 0, 0}, {1, 0, 0}, {-2, 1, 0}};
    for (int shift = 0; shift < 3; shift++) {  // whatever the vertex where the angle is
        const sofa::type::Vec3 a = vertices[shift], b = vertices[(shift + 1) % 3], c = vertices[(shift + 2) % 3];
        const auto triangle = TriangleElement::create(fixedPoint(a[0], a[1], a[2]), fixedPoint(b[0], b[1], b[2]),
                                                      fixedPoint(c[0], c[1], c[2]));
        for (int i = 0; i < 400; i++) {
            const sofa::type::Vec3 P(3 * std::sin(1.7 * i), 2 * std::cos(2.9 * i), 0.5 * std::sin(0.3 * i));
            const Operations::Project::Result result = toolbox::TriangleToolBox::project(P, triangle);
            double closest = 1e9;
            const int n = 60;
            for (int j = 0; j <= n; j++)
                for (int k = 0; k <= n - j; k++)
                    closest = std::min(closest, (a + (b - a) * (double(j) / n) + (c - a) * (double(k) / n) - P).norm());
            EXPECT_LE(result.distance, closest + 1e-12) << P;
            EXPECT_TRUE(result.prox->isNormalized());
        }
    }
}

TEST(ProjectTest, TetrahedronProjectionIsClampedToTheTetrahedron) {
    const auto tetrahedron =
        TetrahedronElement::create(fixedPoint(0, 0, 0), fixedPoint(1, 0, 0), fixedPoint(0, 1, 0), fixedPoint(0, 0, 1));
    const sofa::type::Vec3 P(-1, -1, -1);

    const Operations::Project::Result result = toolbox::TetrahedronToolBox::project(P, tetrahedron);

    ASSERT_NE(result.prox, nullptr);
    EXPECT_TRUE(result.prox->isNormalized());
    // P is behind the tetrahedron along all axes: its closest point is vertex 0.
    EXPECT_NEAR(result.prox->getPosition().norm(), 0.0, 1e-12);
    EXPECT_NEAR(result.distance, (P - result.prox->getPosition()).norm(), 1e-12);
    EXPECT_NEAR(result.distance, std::sqrt(3.0), 1e-12);
}

// Near an edge or a vertex a point is outside several faces at once, and the closest one may be any of them.
TEST(ProjectTest, TetrahedronProjectionIsTheClosestPointWhateverTheFacesAround) {
    const sofa::type::Vec3 shapes[3][4] = {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},        // right angles
                                           {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}},  // regular
                                           {{0, 0, 0}, {1, 0, 0.1}, {-0.8, 0.6, 0}, {-0.7, -0.6, 0.2}}};  // flattened
    for (const auto& shape : shapes) {
        for (int shift = 0; shift < 4; shift++) {  // whatever the order of the vertices
            sofa::type::Vec3 v[4];
            BaseProximity::SPtr points[4];
            for (int i = 0; i < 4; i++) {
                v[i] = shape[(i + shift) % 4];
                points[i] = fixedPoint(v[i][0], v[i][1], v[i][2]);
            }
            const auto tetrahedron = TetrahedronElement::create(points[0], points[1], points[2], points[3]);
            for (int k = 0; k < 300; k++) {
                const sofa::type::Vec3 P(2 * std::sin(1.7 * k), 2 * std::cos(2.9 * k), 2 * std::sin(0.3 * k + 1));
                const Operations::Project::Result result = toolbox::TetrahedronToolBox::project(P, tetrahedron);
                double closest = 1e9;
                const int n = 16;
                for (int a = 0; a <= n; a++)
                    for (int b = 0; b <= n - a; b++)
                        for (int c = 0; c <= n - a - b; c++) {
                            const int d = n - a - b - c;
                            const sofa::type::Vec3 Q = (v[0] * a + v[1] * b + v[2] * c + v[3] * d) / double(n);
                            closest = std::min(closest, (Q - P).norm());
                        }
                EXPECT_LE(result.distance, closest + 1e-12) << P;
                EXPECT_TRUE(result.prox->isNormalized());
                EXPECT_NEAR(result.distance, (P - result.prox->getPosition()).norm(), 1e-12);
            }
        }
    }
}

TEST(ProjectTest, ATetrahedronContainsItsFacesEdgesAndVertices) {
    for (const double scale : {1e-3, 1.0, 100.0}) {
        const sofa::type::Vec3 origin(3.7 * scale, -2.1 * scale, 5.3 * scale);  // the rounding grows with the positions
        const sofa::type::Vec3 v[4] = {origin, origin + sofa::type::Vec3(1, 0.13, 0.1) * scale,
                                       origin + sofa::type::Vec3(-0.8, 0.6, 0.07) * scale,
                                       origin + sofa::type::Vec3(-0.7, -0.6, 0.9) * scale};
        BaseProximity::SPtr points[4];
        for (int i = 0; i < 4; i++) points[i] = fixedPoint(v[i][0], v[i][1], v[i][2]);
        const auto tetrahedron = TetrahedronElement::create(points[0], points[1], points[2], points[3]);
        const sofa::type::Vec3 center = (v[0] + v[1] + v[2] + v[3]) / 4;
        const int n = 20;
        for (int a = 0; a <= n; a++)
            for (int b = 0; b <= n - a; b++)
                for (int c = 0; c <= n - a - b; c++) {
                    const int d = n - a - b - c;
                    const sofa::type::Vec3 P = (v[0] * a + v[1] * b + v[2] * c + v[3] * d) / double(n);
                    EXPECT_TRUE(toolbox::TetrahedronToolBox::containsPoint(P, tetrahedron)) << P;
                    if (a == 0 || b == 0 || c == 0 || d == 0)  // on the boundary: just out of it
                        EXPECT_FALSE(toolbox::TetrahedronToolBox::containsPoint(P + (P - center) * 1e-6, tetrahedron))
                            << P;
                }
    }
}

TEST(ProjectTest, AFlatTetrahedronContainsNothing) {
    const auto tetrahedron =
        TetrahedronElement::create(fixedPoint(0, 0, 0), fixedPoint(1, 0, 0), fixedPoint(0, 1, 0), fixedPoint(1, 1, 0));
    EXPECT_FALSE(toolbox::TetrahedronToolBox::containsPoint(sofa::type::Vec3(5, 5, 5), tetrahedron));
}

TEST(ProjectTest, PointProjectionKeepsTheDistanceConsistent) {
    const auto point = PointElement::create(fixedPoint(1, 2, 3));
    const sofa::type::Vec3 P(1, 2, 5);

    const Operations::Project::Result result = toolbox::PointToolBox::project(P, point);

    ASSERT_NE(result.prox, nullptr);
    EXPECT_NEAR(result.prox->getPosition()[2], 3.0, 1e-12);
    EXPECT_NEAR(result.distance, (P - result.prox->getPosition()).norm(), 1e-12);
}
