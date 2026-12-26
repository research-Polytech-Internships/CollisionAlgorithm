#include <CollisionAlgorithm/broadphase/BVHBroadPhase.h>
#include <CollisionAlgorithm/elements/TriangleElement.h>
#include <CollisionAlgorithm/geometry/SubsetGeometry.h>
#include <CollisionAlgorithm/operations/FindClosestProximity.h>
#include <CollisionAlgorithm/operations/Project.h>
#include <CollisionAlgorithm/operations/TimeOfImpact.h>
#include <CollisionAlgorithm/proximity/FixedProximity.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <cmath>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace sofa::collisionalgorithm;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::type::Vec3;

namespace {

constexpr double kFar = std::numeric_limits<double>::max();
const std::string kTree = "<BVHBroadPhase name='broadPhase' geometry='@geometry'/>";
const std::vector<std::string> kShapes = {"Point", "Edge", "Triangle", "Tetrahedron", "HermiteEdge"};

class Random {
public:
    explicit Random(unsigned seed) : m_gen(seed) {
    }
    double operator()(double a, double b) {
        return std::uniform_real_distribution<double>(a, b)(m_gen);
    }
    Vec3 vec(double a, double b) {
        return Vec3((*this)(a, b), (*this)(a, b), (*this)(a, b));
    }

private:
    std::mt19937 m_gen;
};

/// `count` elements of a shape, each with its own vertices, of a size of about 1 in a box of side 10.
std::string soup(const std::string& shape, unsigned count, const std::string& broadPhase, bool sameplace = false) {
    static const std::map<std::string, std::pair<int, std::string>> topologies = {{"Point", {1, ""}},
                                                                                  {"Edge", {2, "edges"}},
                                                                                  {"Triangle", {3, "triangles"}},
                                                                                  {"Tetrahedron", {4, "tetrahedra"}},
                                                                                  {"HermiteEdge", {2, "edges"}}};
    const auto& [size, attribute] = topologies.at(shape);
    const bool rigid = shape == "HermiteEdge";
    Random u(5);
    std::stringstream position, vertices, elements;
    for (unsigned e = 0; e < count; e++) {
        const Vec3 center = sameplace ? Vec3(5, 5, 5) : u.vec(0, 10);
        for (int k = 0; k < size; k++) {
            const Vec3 p = sameplace ? center + Vec3(k == 1, k == 2, k == 3) : center + u.vec(-0.5, 0.5);
            vertices << p << "  ";
            position << p << (rigid ? " 0 0 0 1  " : "  ");
            elements << e * size + k << " ";
        }
    }
    const std::string container = (rigid ? "Edge" : shape) + "SetTopologyContainer";
    std::stringstream scene;
    scene << "<Node name='root'><" << container << " name='topology' position='" << vertices.str() << "' ";
    if (!attribute.empty()) scene << attribute << "='" << elements.str() << "' ";
    scene << "/><MechanicalObject name='state' template='" << (rigid ? "Rigid3d" : "Vec3d") << "' position='"
          << position.str() << "'/><" << shape << "Geometry name='geometry' mstate='@state' "
          << (shape == "Point" ? "" : "topology='@topology'") << "/>" << broadPhase << "</Node>";
    return scene.str();
}

/// Square sheet of side n, made of 2 n^2 triangles.
std::string sheet(int n, const std::string& broadPhase) {
    std::stringstream position, triangles;
    for (int j = 0; j <= n; j++)
        for (int i = 0; i <= n; i++) position << i << " " << j << " 0  ";
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++) {
            const int a = j * (n + 1) + i, c = a + n + 1;
            triangles << a << " " << a + 1 << " " << c << "  " << a + 1 << " " << c + 1 << " " << c << "  ";
        }
    return "<Node name='root'><TriangleSetTopologyContainer name='topology' position='" + position.str() +
           "' triangles='" + triangles.str() + "'/><MechanicalObject name='state' template='Vec3d' position='" +
           position.str() + "'/><TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>" + broadPhase +
           "</Node>";
}

}  // namespace

class BVHBroadPhaseTest : public sofa::testing::BaseSimulationTest {
public:
    Node::SPtr root;
    BaseGeometry* geometry = nullptr;
    BVHBroadPhase* tree = nullptr;

    void doSetUp() override {
        loadPlugins(
            {"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm"});
    }
    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    void load(const std::string& scene) {
        doTearDown();
        root = SceneLoaderXML::loadFromMemory("scene", scene.c_str());
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        geometry = dynamic_cast<BaseGeometry*>(root->getObject("geometry"));
        ASSERT_NE(geometry, nullptr);
        tree = dynamic_cast<BVHBroadPhase*>(geometry->getBroadPhase());
    }

    /// Moves each vertex, without telling the geometry.
    void move(const std::function<Vec3(const Vec3&)>& motion) {
        auto* state = root->getObject("state");
        if (auto* vec = dynamic_cast<sofa::core::behavior::MechanicalState<sofa::defaulttype::Vec3Types>*>(state)) {
            auto x = sofa::helper::getWriteAccessor(*vec->write(sofa::core::vec_id::write_access::position));
            for (auto& p : x) p = motion(p);
        } else if (auto* rigid =
                       dynamic_cast<sofa::core::behavior::MechanicalState<sofa::defaulttype::Rigid3Types>*>(state)) {
            auto x = sofa::helper::getWriteAccessor(*rigid->write(sofa::core::vec_id::write_access::position));
            for (auto& p : x) p.getCenter() = motion(p.getCenter());
        }
    }

    static bool acceptAll(const BaseProximity::SPtr&, const BaseProximity::SPtr&) {
        return true;
    }

    /// Distance found by the operation that the algorithms use; kFar without a result.
    double find(const Vec3& p, BaseAlgorithm::FilterFUNC filter = acceptAll, double maxDistance = kFar) const {
        const auto found = Operations::FindClosestProximity::Operation::get(geometry)(
            BaseProximity::SPtr(new FixedProximity(p)), geometry, Operations::Project::Operation::get(geometry), filter,
            maxDistance);
        return found ? (found->getPosition() - p).norm() : kFar;
    }

    /// Same thing, by looking at every element.
    double findAmongAll(const Vec3& p, BaseAlgorithm::FilterFUNC filter = acceptAll, double maxDistance = kFar) const {
        const auto project = Operations::Project::Operation::get(geometry);
        const BaseProximity::SPtr query(new FixedProximity(p));
        double best = kFar;
        for (auto it = geometry->begin(); !it->end(); it++) {
            const auto r = project(p, it->element());
            if (r.prox == nullptr || r.distance > maxDistance) continue;
            r.prox->normalize();
            if (filter(query, r.prox)) best = std::min(best, r.distance);
        }
        return best;
    }

    unsigned visited(const Vec3& min, const Vec3& max) const {
        unsigned count = 0;
        tree->visitBox(min, max, [&](const BaseElement::SPtr&) { count++; });
        return count;
    }
};

TEST_F(BVHBroadPhaseTest, FindsTheClosestPointOfASurfaceThatMoves) {
    for (const std::string& shape : kShapes) {
        load(soup(shape, 300, kTree));
        ASSERT_NE(tree, nullptr) << shape;
        Random u(11);
        for (int step = 0; step < 6; step++) {
            for (int q = 0; q < 60; q++) {
                const Vec3 p = u.vec(-4, 14);
                EXPECT_NEAR(find(p), findAmongAll(p), 1e-9) << shape << ", step " << step;
            }
            // more and more different from the positions that the tree was built with
            move([&](const Vec3& x) {
                return Vec3(x[1] + std::sin(x[2]), 1.3 * x[2], x[0] - 0.1 * x[1] * x[1]) + u.vec(-0.2, 0.2);
            });
            geometry->prepareDetection();
        }
    }
}

TEST_F(BVHBroadPhaseTest, FindsTheClosestPointThatTheFilterAccepts) {
    // the closest element is often refused: the search must go on after it
    const auto filter = [](const BaseProximity::SPtr&, const BaseProximity::SPtr& found) {
        return std::fmod(std::abs(found->getPosition()[0]), 2.0) < 0.3;
    };
    for (const std::string& shape : kShapes) {
        load(soup(shape, 300, kTree));
        Random u(12);
        int refused = 0, tooFar = 0;
        for (int q = 0; q < 200; q++) {
            const Vec3 p = u.vec(-2, 12);
            const double expected = findAmongAll(p, filter);
            EXPECT_NEAR(find(p, filter), expected, 1e-9) << shape;
            EXPECT_EQ(find(p, filter, 0.5) < kFar, findAmongAll(p, filter, 0.5) < kFar) << shape;
            if (expected > findAmongAll(p) + 1e-9) refused++;
            if (expected > 0.5) tooFar++;
        }
        EXPECT_GT(refused, 20) << shape;
        EXPECT_GT(tooFar, 20) << shape;
    }
}

TEST_F(BVHBroadPhaseTest, FindsAnElementThatIsExactlyAtTheMaximumDistance) {
    load(soup("Point", 300, kTree));
    Random u(16);
    for (int q = 0; q < 500; q++) {
        const Vec3 p = u.vec(-2, 12);
        const double d = findAmongAll(p);
        EXPECT_EQ(find(p, acceptAll, d), d);
    }
}

TEST_F(BVHBroadPhaseTest, ABoxGivesEachElementThatTouchesItOnce) {
    for (const std::string& shape : kShapes) {
        load(soup(shape, 300, kTree));
        Random u(13);
        move([&](const Vec3& x) { return Vec3(x[2], x[0], x[1]) + u.vec(-0.3, 0.3); });
        geometry->prepareDetection();
        unsigned total = 0;
        for (int q = 0; q < 100; q++) {
            const Vec3 min = u.vec(-1, 10), max = min + u.vec(0, 5);
            std::map<BaseElement::SPtr, int> visits;
            tree->visitBox(min, max, [&](const BaseElement::SPtr& e) { visits[e]++; });
            for (auto it = geometry->begin(); !it->end(); it++) {
                const auto box = it->element()->getBoundingBox();
                bool touches = true;
                for (int a = 0; a < 3; a++)
                    touches = touches && box.minBBox()[a] <= max[a] && box.maxBBox()[a] >= min[a];
                EXPECT_EQ(visits.count(it->element()) ? visits[it->element()] : 0, touches ? 1 : 0) << shape;
                total += touches;
            }
        }
        EXPECT_GT(total, 100u) << shape;
    }
}

TEST_F(BVHBroadPhaseTest, ABoxThatOnlyTouchesTheElementsGivesThem) {
    load(sheet(4, kTree));  // in the plane z = 0
    EXPECT_EQ(visited(Vec3(0, 0, 0), Vec3(4, 4, 1)), 32u);
    EXPECT_EQ(visited(Vec3(0, 0, -1), Vec3(4, 4, 0)), 32u);
    EXPECT_EQ(visited(Vec3(0, 0, 1e-9), Vec3(4, 4, 1)), 0u);
}

TEST_F(BVHBroadPhaseTest, FewElementsAreLookedAt) {
    load(sheet(40, kTree));  // 3200 triangles
    move([](const Vec3& x) { return Vec3(x[0], x[1], std::sin(0.3 * x[0])); });
    geometry->prepareDetection();
    unsigned looked = 0;
    double best = kFar;
    const Vec3 p(20.3, 20.4, 1.5);
    const auto project = Operations::Project::Operation::get(geometry);
    tree->visitClosest(
        p, [&] { return best; },
        [&](const BaseElement::SPtr& e) {
            looked++;
            best = std::min(best, project(p, e).distance);
        });
    EXPECT_NEAR(best, findAmongAll(p), 1e-12);
    EXPECT_LT(looked, 40u);
    EXPECT_LT(visited(Vec3(20.1, 20.1, -2), Vec3(20.9, 20.9, 2)), 3u);

    // nothing is projected when everything is farther than the maximum distance
    static unsigned projected;
    const Operations::Project::FUNC counting = [](const Vec3& x, const BaseElement::SPtr& e) {
        projected++;
        return Operations::Project::Operation::get(e)(x, e);
    };
    const BaseProximity::SPtr query(new FixedProximity(Vec3(20, 20, 5)));
    const auto findClosest = Operations::FindClosestProximity::Operation::get(geometry);
    projected = 0;
    EXPECT_EQ(findClosest(query, geometry, counting, acceptAll, 3.0), nullptr);
    EXPECT_EQ(projected, 0u);
    EXPECT_NE(findClosest(query, geometry, counting, acceptAll, 6.0), nullptr);
    EXPECT_GT(projected, 0u);
}

TEST_F(BVHBroadPhaseTest, TheSweepsGiveTheSameResultAsWithoutBroadPhase) {
    // the same sheet and the same motions, with and without the tree
    std::vector<std::vector<double>> results;
    for (const std::string& broadPhase : {std::string(), kTree}) {
        load(sheet(20, broadPhase));
        ASSERT_EQ(tree != nullptr, !broadPhase.empty());
        move([](const Vec3& x) { return Vec3(x[0], x[1], 0.5 * std::sin(0.6 * x[0]) * std::cos(0.4 * x[1])); });
        geometry->prepareDetection();
        Random u(14);
        results.emplace_back();
        for (int q = 0; q < 300; q++) {
            const Vec3 p(u(2, 18), u(2, 18), u(0.6, 2)), dp(u(-1, 1), u(-1, 1), u(-3, 0));
            const double lift = q % 2 ? u(0, 1.5) : 0.0;
            const auto motion = Operations::TimeOfImpact::makeSurfaceMotion(
                geometry,
                [&](const BaseProximity::SPtr& x) { return Vec3(0, 0, lift * std::sin(x->getPosition()[0])); });
            const auto impact = Operations::TimeOfImpact::findFirstImpactPolyline({p, p + Vec3(1, 0.3, 0.2)}, {dp, dp},
                                                                                  geometry, 0.05, 0.1, motion);
            results.back().push_back(impact.hit ? impact.t : 2.0);
            results.back().push_back(impact.hit ? impact.surface->getBoundingBox().minBBox()[0] : -1.0);
        }
    }
    EXPECT_EQ(results[0], results[1]);
    int hits = 0;
    for (std::size_t i = 0; i < results[0].size(); i += 2) hits += results[0][i] < 2.0;
    EXPECT_GT(hits, 50);
    EXPECT_LT(hits, 250);
}

TEST_F(BVHBroadPhaseTest, AStaticTreeKeepsItsBoxes) {
    load(sheet(4, "<BVHBroadPhase name='broadPhase' geometry='@geometry' isStatic='true'/>"));
    ASSERT_NE(tree, nullptr);
    move([](const Vec3& x) { return x + Vec3(0, 0, 10); });
    geometry->prepareDetection();
    EXPECT_EQ(visited(Vec3(0, 0, -1), Vec3(4, 4, 1)), 32u);
    tree->d_static.setValue(false);
    geometry->prepareDetection();
    EXPECT_EQ(visited(Vec3(0, 0, -1), Vec3(4, 4, 1)), 0u);
    EXPECT_EQ(visited(Vec3(0, 0, 9), Vec3(4, 4, 11)), 32u);
}

TEST_F(BVHBroadPhaseTest, TheTreeFollowsTheElementsWhenTheGeometryIsInitialisedAgain) {
    for (const std::string isStatic : {"false", "true"}) {
        load(sheet(4, "<BVHBroadPhase name='broadPhase' geometry='@geometry' isStatic='" + isStatic + "'/>"));
        EXPECT_EQ(tree->getElementSet(0, 0, 0).size(), 32u);
        geometry->init();
        std::set<BaseElement::SPtr> now, held;
        for (auto it = geometry->begin(); !it->end(); it++) now.insert(it->element());
        tree->visitBox(Vec3(-1, -1, -1), Vec3(5, 5, 1), [&](const BaseElement::SPtr& e) { held.insert(e); });
        EXPECT_EQ(held, now) << "isStatic " << isStatic;
        EXPECT_EQ(tree->getElementSet(0, 0, 0), now) << "isStatic " << isStatic;
    }
}

TEST_F(BVHBroadPhaseTest, ASubsetThatMovesIsFollowed) {
    load(sheet(
        4,
        "<SubsetGeometry name='subset' template='Vec3d' mstate='@state' wholeGeometry='@geometry' indices='3 4 9'/>"
        "<BVHBroadPhase name='broadPhase' geometry='@subset'/>"));
    auto* subset = dynamic_cast<SubsetGeometry<sofa::defaulttype::Vec3Types>*>(root->getObject("subset"));
    ASSERT_NE(subset, nullptr);
    geometry = subset;
    tree = dynamic_cast<BVHBroadPhase*>(subset->getBroadPhase());
    ASSERT_NE(tree, nullptr);
    EXPECT_EQ(visited(Vec3(0, 0, -1), Vec3(4, 4, 1)), 3u);

    move([](const Vec3& x) { return x + Vec3(0, 0, 10); });
    subset->prepareDetection();
    EXPECT_EQ(visited(Vec3(0, 0, -1), Vec3(4, 4, 1)), 0u);
    EXPECT_EQ(visited(Vec3(0, 0, 9), Vec3(4, 4, 11)), 3u);

    subset->d_indices.setValue({3, 4, 9, 12, 20});
    subset->init();
    EXPECT_EQ(visited(Vec3(0, 0, 9), Vec3(4, 4, 11)), 5u);
}

TEST_F(BVHBroadPhaseTest, SmallAndDegenerateGeometries) {
    for (unsigned count : {0u, 1u, 2u, 5u, 17u}) {
        for (const std::string& shape : {std::string("Point"), std::string("Triangle")}) {
            load(soup(shape, count, kTree, true));  // all at the same place
            ASSERT_NE(tree, nullptr);
            geometry->prepareDetection();
            const double expected = findAmongAll(Vec3(4, 5, 5));
            EXPECT_EQ(expected, count ? 1.0 : kFar) << shape << " x " << count;
            EXPECT_EQ(find(Vec3(4, 5, 5)), expected) << shape << " x " << count;
            EXPECT_EQ(visited(Vec3(0, 0, 0), Vec3(10, 10, 10)), count) << shape;
            EXPECT_EQ(tree->getNbox(), count ? sofa::type::Vec3i(1, 1, 1) : sofa::type::Vec3i(0, 0, 0));
        }
    }
}

TEST_F(BVHBroadPhaseTest, AnElementWithoutPositionDoesNotHideTheOthers) {
    load(soup("Triangle", 100, kTree));
    int k = 0;
    // every vertex of a triangle out of ten, one vertex of another
    move([&](const Vec3& x) {
        const int triangle = k / 3 % 10, vertex = k++ % 3;
        return triangle == 0 || (triangle == 1 && vertex == 0) ? Vec3(1, 1, 1) * std::nan("") : x;
    });
    for (bool build : {false, true}) {  // boxes updated, then a tree built with these positions
        if (build)
            tree->initBroadPhase();
        else
            geometry->prepareDetection();
        Random u(15);
        for (int q = 0; q < 50; q++) {
            const Vec3 p = u.vec(0, 10);
            const double found = find(p);
            EXPECT_LT(found, 10.0);
            EXPECT_NEAR(found, findAmongAll(p), 1e-9);
        }
        unsigned within = 0;
        tree->visitClosest(
            Vec3(5, 5, 5), [] { return kFar; }, [&](const BaseElement::SPtr&) { within++; });
        EXPECT_EQ(within, 90u);  // an element without any position is nowhere
    }
}

TEST_F(BVHBroadPhaseTest, ItIsAGridOfOneCellForTheCodeThatOnlyKnowsCells) {
    load(sheet(4, kTree));
    BaseGeometry::BroadPhase* cells = geometry->getBroadPhase();
    EXPECT_EQ(cells->getNbox(), sofa::type::Vec3i(1, 1, 1));
    EXPECT_EQ(cells->getBoxCoord(Vec3(3, 2, 7)), sofa::type::Vec3i(0, 0, 0));
    EXPECT_EQ(cells->getElementSet(0, 0, 0).size(), 32u);
    EXPECT_TRUE(cells->getElementSet(1, 0, 0).empty());
}
