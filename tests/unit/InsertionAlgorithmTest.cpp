#include <CollisionAlgorithm/algorithm/InsertionAlgorithm.h>
#include <CollisionAlgorithm/proximity/FixedProximity.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

using sofa::collisionalgorithm::BaseGeometry;
using sofa::collisionalgorithm::BaseProximity;
using sofa::collisionalgorithm::FixedProximity;
using sofa::collisionalgorithm::InsertionAlgorithm;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::type::Vec3;

namespace {

/// Five irregular tetrahedra around the edge (a, b), and a needle from a to b, in two edges.
std::string needleAlongAnEdge(const Vec3& a, const Vec3& b) {
    std::stringstream volume, needle, tip;
    volume << std::setprecision(17) << a << "  " << b;
    const Vec3 axis = (b - a).normalized(), u = cross(axis, Vec3(0.3, 0.5, 0.8)).normalized(), v = cross(axis, u);
    for (int i = 0; i < 5; i++) {
        const double angle = 2 * M_PI * (i + 0.2 * std::sin(3.0 * i)) / 5, radius = 1 + 0.3 * std::sin(7.0 * i);
        volume << "  " << (a + b) * 0.5 + (u * std::cos(angle) + v * std::sin(angle)) * radius + axis * 0.1 * i;
    }
    needle << std::setprecision(17) << a << "  " << (a + b) * 0.5 << "  " << b;
    tip << std::setprecision(17) << b;

    std::stringstream scene;
    scene << "<Node name='root'><Node name='volume'>"
          << "<TetrahedronSetTopologyContainer name='topology' position='" << volume.str()
          << "' tetrahedra='0 1 2 3  0 1 3 4  0 1 4 5  0 1 5 6  0 1 6 2'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='" << volume.str() << "'/>"
          << "<TetrahedronGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
          << "<Node name='needle'><EdgeSetTopologyContainer name='topology' position='" << needle.str()
          << "' edges='0 1  1 2'/><MechanicalObject name='state' template='Vec3d' position='" << needle.str() << "'/>"
          << "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
          << "<Node name='tip'><MechanicalObject name='state' template='Vec3d' position='" << tip.str() << "'/>"
          << "<PointGeometry name='geometry' mstate='@state'/></Node></Node>";
    return scene.str();
}

}  // namespace

class InsertionAlgorithmTest : public sofa::testing::BaseSimulationTest {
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

    BaseGeometry* geometry(const std::string& node) {
        return dynamic_cast<BaseGeometry*>(root->getChild(node)->getObject("geometry"));
    }
};

// The rounding puts a point of an edge of the mesh slightly out of all the tetrahedra around it.
TEST_F(InsertionAlgorithmTest, ANeedleAlongAnEdgeOfTheMeshIsCoupledAllAlong) {
    const int count = 20;
    for (int k = 0; k < 20; k++) {
        const Vec3 a(std::sin(1.7 * k), std::cos(2.9 * k), std::sin(0.3 * k + 1));
        const Vec3 b = a + Vec3(1.3 * std::cos(1.1 * k), 1 + std::sin(0.7 * k), 1.1);
        doTearDown();
        root = SceneLoaderXML::loadFromMemory("testscene", needleAlongAnEdge(a, b).c_str());
        ASSERT_NE(root, nullptr);
        const auto algorithm = sofa::core::objectmodel::New<InsertionAlgorithm>();
        algorithm->l_tipGeom.set(geometry("tip"));
        algorithm->l_shaftGeom.set(geometry("needle"));
        algorithm->l_volGeom.set(geometry("volume"));
        algorithm->d_enablePuncture.setValue(false);
        algorithm->d_enableShaftCollision.setValue(false);
        algorithm->d_tipDistThreshold.setValue((b - a).norm() / (count + 0.5));
        root->addObject(algorithm);
        root->init(sofa::core::execparams::defaultInstance());

        algorithm->m_couplingPts.push_back(BaseProximity::SPtr(new FixedProximity(a)));  // punctured already
        algorithm->doDetection();
        EXPECT_EQ(algorithm->d_insertionOutput.getValue().size(), count + 1u) << "from " << a << " to " << b;
    }
}
