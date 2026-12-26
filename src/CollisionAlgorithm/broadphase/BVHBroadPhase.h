#pragma once

#include <CollisionAlgorithm/BaseGeometry.h>

#include <functional>
#include <set>
#include <vector>

namespace sofa::collisionalgorithm {

/**
 * Tree of bounding boxes of the elements of a geometry, for a surface that moves.
 *
 * The tree is built once, from the positions of the initialisation; each update only computes the boxes again, which is
 * much faster than filling a grid. The result is always exact. The searches become slower if elements that were close
 * when the tree was built are far from each other later, as in a set of separate pieces that spread.
 */
class SOFA_COLLISIONALGORITHM_API BVHBroadPhase : public BaseGeometry::BroadPhase {
public:
    SOFA_CLASS(BVHBroadPhase, BaseGeometry::BroadPhase);

    typedef std::function<void(const BaseElement::SPtr&)> Visitor;

    Data<bool> d_static;

    BVHBroadPhase()
        : d_static(initData(&d_static, false, "isStatic", "Optimization: object is not moving in the scene")) {
    }

    /// Calls `visit` once on each element whose bounding box touches the box [min, max].
    void visitBox(const type::Vec3& min, const type::Vec3& max, const Visitor& visit) const;

    /// Calls `visit` on the elements whose bounding box is at most at `bound()` of P, going first to the closest part
    /// of the tree. `bound` is read again before each element: a search lowers it when it finds something closer.
    void visitClosest(const type::Vec3& P, const std::function<double()>& bound, const Visitor& visit) const;

    /// Builds the tree. The geometry calls it when its elements change.
    void initBroadPhase() override;

    /// Computes the boxes again.
    void updateBroadPhase() override;

    // For the code that only knows grids, the tree is a grid of one cell that holds every element.
    type::Vec3i getNbox() override;
    type::Vec3i getBoxCoord(const type::Vec3& P) const override;
    const std::set<BaseElement::SPtr>& getElementSet(unsigned i, unsigned j, unsigned k) const override;

private:
    struct Box {
        type::Vec3 min, max;
    };
    /// The first child of a node is the next one in m_nodes; `second` is 0 for a leaf.
    struct Node {
        Box box;
        unsigned begin, end;  // elements
        unsigned second;
    };

    void buildNode(unsigned begin, unsigned end, std::vector<unsigned>& order, const std::vector<type::Vec3>& centers);
    void listVertices();
    void updateBoxes();

    std::vector<BaseElement::SPtr> m_elements;  // in the order of the leaves, like m_boxes
    std::vector<Box> m_boxes;
    // Vertices of the edges, triangles and tetrahedra, each read once by an update: those of the element e are
    // m_vertices[m_vertexIds[i]] for i from m_firstVertex[e] to m_firstVertex[e + 1]. The other elements have none and
    // give their box themselves.
    std::vector<BaseProximity::SPtr> m_vertices;
    std::vector<unsigned> m_vertexIds, m_firstVertex;
    std::vector<Node> m_nodes;
    mutable std::set<BaseElement::SPtr> m_cell;  // filled by the first call to getElementSet
};

}  // namespace sofa::collisionalgorithm
