#include <CollisionAlgorithm/broadphase/AABBBroadPhase.h>
#include <CollisionAlgorithm/operations/FindClosestProximity.h>
#include <CollisionAlgorithm/operations/Project.h>
#include <CollisionAlgorithm/proximity/FixedProximity.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <algorithm>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;

namespace {

std::string makeScene(const std::string& positions, const std::string& nbox, int method) {
    std::stringstream scene;
    scene << "<Node name='root'>"
          << "<MechanicalObject name='mstate' template='Vec3' position='" << positions << "'/>"
          << "<PointGeometry name='geometry' mstate='@mstate'/>"
          << "<AABBBroadPhase name='broadPhase' geometry='@geometry' nbox='" << nbox << "' method='" << method << "'/>"
          << "</Node>";
    return scene.str();
}

unsigned indexedCount(sofa::collisionalgorithm::AABBBroadPhase* broadPhase) {
    const sofa::type::Vec3i nbox = broadPhase->getNbox();
    unsigned count = 0;
    for (int i = 0; i < nbox[0]; ++i)
        for (int j = 0; j < nbox[1]; ++j)
            for (int k = 0; k < nbox[2]; ++k) count += static_cast<unsigned>(broadPhase->getElementSet(i, j, k).size());
    return count;
}

}  // namespace

class AABBBroadPhaseTest : public BaseSimulationTest {
public:
    Node::SPtr root;

    void doSetUp() override {
        this->loadPlugins(
            {"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm"});
    }

    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    sofa::collisionalgorithm::AABBBroadPhase* load(const std::string& scene) {
        root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        if (!root) return nullptr;
        root->init(sofa::core::execparams::defaultInstance());
        return dynamic_cast<sofa::collisionalgorithm::AABBBroadPhase*>(root->getObject("broadPhase"));
    }
};

TEST_F(AABBBroadPhaseTest, ReportsCellCount) {
    auto* broadPhase = load(makeScene("0 0 0  1 1 1", "2 2 2", 2));
    ASSERT_NE(broadPhase, nullptr);

    const sofa::type::Vec3i nbox = broadPhase->getNbox();
    EXPECT_EQ(nbox[0], 3);
    EXPECT_EQ(nbox[1], 3);
    EXPECT_EQ(nbox[2], 3);
}

TEST_F(AABBBroadPhaseTest, IndexesEveryPoint) {
    const std::string positions = "0 0 0  1 0 0  1 1 0  0 1 0  0 0 1  1 0 1  1 1 1  0 1 1";

    for (int method : {0, 1, 2}) {
        auto* broadPhase = load(makeScene(positions, "2 2 2", method));
        ASSERT_NE(broadPhase, nullptr) << "method=" << method;

        broadPhase->updateElemInBoxes();
        EXPECT_EQ(indexedCount(broadPhase), 8u) << "method=" << method;
    }
}

TEST_F(AABBBroadPhaseTest, HandlesZeroExtentAxis) {
    auto* broadPhase = load(makeScene("0 0 0  1 0 0  1 1 0  0 1 0", "2 2 2", 2));
    ASSERT_NE(broadPhase, nullptr);

    const sofa::type::Vec3i nbox = broadPhase->getNbox();
    EXPECT_EQ(nbox[2], 1);

    const sofa::type::Vec3i coord = broadPhase->getBoxCoord(sofa::type::Vec3(0.5, 0.5, 0.0));
    EXPECT_GE(coord[2], 0);
    EXPECT_LT(coord[2], nbox[2]);

    EXPECT_EQ(indexedCount(broadPhase), 4u);
}

TEST_F(AABBBroadPhaseTest, OutOfRangeQueryIsEmpty) {
    auto* broadPhase = load(makeScene("0 0 0  1 1 1", "2 2 2", 2));
    ASSERT_NE(broadPhase, nullptr);

    EXPECT_TRUE(broadPhase->getElementSet(100, 100, 100).empty());
}

// ---------------------------------------------------------------------------------------------------------------------
// Extended elements (edges, triangles): the grid must hold an element in every cell it crosses, otherwise the exact
// search of FindClosestProximity (which relies on that) can miss it. Added 2026-11-17 to settle the three
// "second m_Bmax was Bmin => bug ?" comments of BaseAABBBroadPhase.h; the tests above only use PointGeometry.
// ---------------------------------------------------------------------------------------------------------------------
namespace {

using sofa::type::Vec3;

struct Mesh {
    bool triangles = false;
    std::vector<Vec3> vertices;  // 2 (edges) or 3 (triangles) vertices per element, in element order
    unsigned perElement() const {
        return triangles ? 3u : 2u;
    }
    unsigned elementCount() const {
        return static_cast<unsigned>(vertices.size()) / perElement();
    }
};

// Reproducible elements spread over [0.3, 9.7]^3: long ones, so that they cross several cells
Mesh randomMesh(bool triangles, unsigned count, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> coord(0.3, 9.7);
    Mesh mesh;
    mesh.triangles = triangles;
    for (unsigned i = 0; i < count * mesh.perElement(); i++)
        mesh.vertices.emplace_back(coord(gen), coord(gen), coord(gen));
    return mesh;
}

std::string meshScene(const Mesh& mesh, const std::string& nbox, int method) {
    std::stringstream positions, elements;
    for (const Vec3& v : mesh.vertices) positions << v[0] << " " << v[1] << " " << v[2] << "  ";
    for (unsigned i = 0; i < mesh.vertices.size(); i++) elements << i << " ";

    std::stringstream scene;
    scene << "<Node name='root'>";
    if (mesh.triangles) {
        scene << "<TriangleSetTopologyContainer name='topology' position='" << positions.str() << "' triangles='"
              << elements.str() << "'/>";
    } else {
        scene << "<EdgeSetTopologyContainer name='topology' position='" << positions.str() << "' edges='"
              << elements.str() << "'/>";
    }
    scene << "<MechanicalObject name='mstate' template='Vec3d' position='" << positions.str() << "'/>"
          << (mesh.triangles ? "<TriangleGeometry" : "<EdgeGeometry")
          << " name='geometry' mstate='@mstate' topology='@topology'/>"
          << "<AABBBroadPhase name='broadPhase' geometry='@geometry' nbox='" << nbox << "' method='" << method << "'/>"
          << "</Node>";
    return scene.str();
}

// Sample points of element e: the vertices, the edge points or a barycentric grid on the triangle
std::vector<Vec3> samples(const Mesh& mesh, unsigned e) {
    std::vector<Vec3> out;
    const unsigned n = 12;
    if (!mesh.triangles) {
        const Vec3& a = mesh.vertices[2 * e];
        const Vec3& b = mesh.vertices[2 * e + 1];
        for (unsigned k = 0; k <= n; k++) out.push_back(a + (b - a) * (double(k) / n));
    } else {
        const Vec3& a = mesh.vertices[3 * e];
        const Vec3& b = mesh.vertices[3 * e + 1];
        const Vec3& c = mesh.vertices[3 * e + 2];
        for (unsigned i = 0; i <= n; i++)
            for (unsigned j = 0; i + j <= n; j++)
                out.push_back(a + (b - a) * (double(i) / n) + (c - a) * (double(j) / n));
    }
    return out;
}

}  // namespace

TEST_F(AABBBroadPhaseTest, ExtendedElementsAreIndexedInEveryCellTheyCross) {
    for (bool triangles : {false, true}) {
        const Mesh mesh = randomMesh(triangles, 12, 4242);
        for (const char* nbox : {"4 4 4", "7 7 7"}) {
            for (int method : {0, 1, 2}) {
                root = SceneLoaderXML::loadFromMemory("testscene", meshScene(mesh, nbox, method).c_str());
                ASSERT_NE(root, nullptr);
                root->init(sofa::core::execparams::defaultInstance());
                auto* geometry = dynamic_cast<sofa::collisionalgorithm::BaseGeometry*>(root->getObject("geometry"));
                ASSERT_NE(geometry, nullptr);
                auto* broadPhase = geometry->getBroadPhase();
                ASSERT_NE(broadPhase, nullptr);
                const sofa::type::Vec3i size = broadPhase->getNbox();

                unsigned e = 0, checked = 0, missed = 0;
                for (auto it = geometry->begin(); it != geometry->end(); it++, e++) {
                    sofa::collisionalgorithm::BaseElement::SPtr element = it->element();
                    for (const Vec3& p : samples(mesh, e)) {
                        sofa::type::Vec3i cell = broadPhase->getBoxCoord(p);
                        ASSERT_TRUE(cell[0] >= 0 && cell[0] < size[0] && cell[1] >= 0 && cell[1] < size[1] &&
                                    cell[2] >= 0 && cell[2] < size[2])
                            << "a point of an element is outside the grid";
                        checked++;
                        if (!broadPhase->getElementSet(cell[0], cell[1], cell[2]).count(element)) missed++;
                    }
                }
                EXPECT_EQ(e, mesh.elementCount());
                EXPECT_EQ(missed, 0u) << (triangles ? "triangles" : "edges") << ", nbox=" << nbox
                                      << ", method=" << method << ": " << missed << " of " << checked
                                      << " sample points lie in a cell that does not hold their element";
            }
        }
    }
}

TEST_F(AABBBroadPhaseTest, GridSearchMatchesExhaustiveSearchOnExtendedElements) {
    using namespace sofa::collisionalgorithm;
    for (bool triangles : {false, true}) {
        const Mesh mesh = randomMesh(triangles, 12, 777);
        for (const char* nbox : {"4 4 4", "7 7 7"}) {
            for (int method : {0, 1, 2}) {
                root = SceneLoaderXML::loadFromMemory("testscene", meshScene(mesh, nbox, method).c_str());
                ASSERT_NE(root, nullptr);
                root->init(sofa::core::execparams::defaultInstance());
                auto* geometry = dynamic_cast<BaseGeometry*>(root->getObject("geometry"));
                ASSERT_NE(geometry, nullptr);

                auto find = Operations::FindClosestProximity::Operation::get(geometry);
                auto project = Operations::Project::Operation::get(geometry);
                BaseAlgorithm::FilterFUNC acceptAll = [](const BaseProximity::SPtr&, const BaseProximity::SPtr&) {
                    return true;
                };

                std::mt19937 gen(99);
                std::uniform_real_distribution<double> coord(-1.0, 11.0);
                unsigned wrong = 0;
                double worst = 0.0;
                for (unsigned q = 0; q < 200; q++) {
                    const Vec3 p(coord(gen), coord(gen), coord(gen));

                    double exhaustive = std::numeric_limits<double>::max();
                    for (auto it = geometry->begin(); it != geometry->end(); it++) {
                        auto r = project(p, it->element());
                        if (r.prox) exhaustive = std::min(exhaustive, r.distance);
                    }
                    // otherwise two searches that both find nothing would agree
                    ASSERT_LT(exhaustive, std::numeric_limits<double>::max()) << "the exhaustive search found nothing";

                    BaseProximity::SPtr query(new FixedProximity(p));
                    BaseProximity::SPtr found = find(query, geometry, project, acceptAll, 1e30);
                    const double gridDistance =
                        found ? (found->getPosition() - p).norm() : std::numeric_limits<double>::max();
                    if (std::abs(gridDistance - exhaustive) > 1e-9) {
                        wrong++;
                        worst = std::max(worst, gridDistance - exhaustive);
                    }
                }
                EXPECT_EQ(wrong, 0u) << (triangles ? "triangles" : "edges") << ", nbox=" << nbox
                                     << ", method=" << method << ": " << wrong
                                     << " of 200 queries differ from the exhaustive search (worst excess " << worst
                                     << ")";
            }
        }
    }
}
