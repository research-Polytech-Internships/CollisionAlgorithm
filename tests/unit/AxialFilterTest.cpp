#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <CollisionAlgorithm/filters/AxialFilter.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <algorithm>
#include <sstream>
#include <vector>

using namespace sofa::collisionalgorithm;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;

namespace {

// A straight tube from x = 0 to x = 10, one Hermite curve, and points beside it: behind its base (x = -3), inside
// (x = 5), just past its tip (x = 10.005) and far past it (x = 13)
std::string makeScene(const std::string& filter, const std::string& tube = "HermiteEdgeGeometry") {
    const bool frames = tube == "HermiteEdgeGeometry";
    std::stringstream scene;
    scene << "<Node name='root'><Node name='tube'>"
          << "<EdgeSetTopologyContainer name='topology' position='0 0 0  10 0 0' edges='0 1'/>"
          << (frames ? "<MechanicalObject name='state' template='Rigid3d' position='0 0 0 0 0 0 1  10 0 0 0 0 0 1'/>"
                     : "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0'/>")
          << "<" << tube << " name='geometry' mstate='@state' topology='@topology'/>"
          << "</Node><Node name='rod'>"
          << "<MechanicalObject name='state' template='Vec3d' position='-3 1 0  5 1 0  10.005 1 0  13 1 0'/>"
          << "<PointGeometry name='geometry' mstate='@state'/></Node>"
          << "<ClosestProximityAlgorithm name='algorithm' from='@rod/geometry' dest='@tube/geometry' distance='100'/>"
          << filter << "</Node>";
    return scene.str();
}

std::string axialFilter(const std::string& keep, const std::string& tolerance = "") {
    std::string filter = "<AxialFilter name='filter' algo='@algorithm'";
    if (!keep.empty()) filter += " keep='" + keep + "'";
    if (!tolerance.empty()) filter += " tolerance='" + tolerance + "'";
    return filter + "/>";
}

}  // namespace

class AxialFilterTest : public BaseSimulationTest {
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

    /// abscissae of the points of the rod that keep a pair, sorted
    std::vector<double> kept(const std::string& scene) {
        std::vector<double> abscissae;
        if (root) sofa::simulation::node::unload(root);
        root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        if (!root) return abscissae;
        root->init(sofa::core::execparams::defaultInstance());
        auto* algorithm = dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("algorithm"));
        if (!algorithm) return abscissae;
        algorithm->doDetection();
        for (const auto& pair : algorithm->d_output.getValue()) abscissae.push_back(pair.first->getPosition()[0]);
        std::sort(abscissae.begin(), abscissae.end());
        return abscissae;
    }
};

TEST_F(AxialFilterTest, WithoutFilterEveryPointHasAPair) {
    EXPECT_EQ(kept(makeScene("")), (std::vector<double>{-3, 5, 10.005, 13}));
}

TEST_F(AxialFilterTest, NotBeyondDropsThePointsPastTheTipByDefault) {
    EXPECT_EQ(kept(makeScene(axialFilter(""))), (std::vector<double>{-3, 5, 10.005}));
    EXPECT_EQ(kept(makeScene(axialFilter("notBeyond"))), (std::vector<double>{-3, 5, 10.005}));
}

TEST_F(AxialFilterTest, InsideKeepsOnlyTheInteriorOfTheCurve) {
    EXPECT_EQ(kept(makeScene(axialFilter("inside"))), (std::vector<double>{5, 10.005}));
}

TEST_F(AxialFilterTest, BehindKeepsOnlyThePointsBehindTheBase) {
    EXPECT_EQ(kept(makeScene(axialFilter("behind"))), (std::vector<double>{-3}));
}

TEST_F(AxialFilterTest, TheToleranceIsTheLargestAxialPartTakenAsZero) {
    EXPECT_EQ(kept(makeScene(axialFilter("inside", "0.001"))), (std::vector<double>{5}));
    EXPECT_EQ(kept(makeScene(axialFilter("notBeyond", "5"))), (std::vector<double>{-3, 5, 10.005, 13}));
}

TEST_F(AxialFilterTest, PairsThatAreNotOnAHermiteCurveAreAccepted) {
    EXPECT_EQ(kept(makeScene(axialFilter("inside"), "EdgeGeometry")), (std::vector<double>{-3, 5, 10.005, 13}));
}

TEST_F(AxialFilterTest, AnUnknownChoiceIsReported) {
    EXPECT_MSG_EMIT(Error);
    kept(makeScene(axialFilter("beyond")));
}
