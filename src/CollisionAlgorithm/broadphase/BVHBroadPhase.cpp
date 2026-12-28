#include <CollisionAlgorithm/broadphase/BVHBroadPhase.h>
#include <CollisionAlgorithm/elements/EdgeElement.h>
#include <CollisionAlgorithm/elements/PointElement.h>
#include <CollisionAlgorithm/elements/TetrahedronElement.h>
#include <CollisionAlgorithm/elements/TriangleElement.h>
#include <sofa/core/ObjectFactory.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <typeinfo>
#include <unordered_map>

namespace sofa::collisionalgorithm {

namespace {

constexpr unsigned kLeafSize = 4;

template <class Box>
void extend(Box& box, const Box& other) {
    for (int a = 0; a < 3; a++) {
        box.min[a] = std::min(box.min[a], other.min[a]);
        box.max[a] = std::max(box.max[a], other.max[a]);
    }
}

template <class Box>
double squaredDistance(const Box& box, const type::Vec3& P) {
    double d2 = 0.0;
    for (int a = 0; a < 3; a++) {
        const double d = std::max({box.min[a] - P[a], P[a] - box.max[a], 0.0});
        d2 += d * d;
    }
    return d2;
}

template <class Box>
bool touches(const Box& box, const type::Vec3& min, const type::Vec3& max) {
    for (int a = 0; a < 3; a++)
        if (!(box.min[a] <= max[a] && box.max[a] >= min[a])) return false;
    return true;
}

}  // namespace

void BVHBroadPhase::initBroadPhase() {
    m_elements.clear();
    m_nodes.clear();
    if (l_geometry == nullptr) return;
    for (auto it = l_geometry->begin(); !it->end(); it++) m_elements.push_back(it->element());
    m_cell = std::set<BaseElement::SPtr>(m_elements.begin(), m_elements.end());
    listVertices();
    updateBoxes();
    if (m_elements.empty()) return;

    std::vector<type::Vec3> centers;
    for (const Box& box : m_boxes) {
        type::Vec3 center = (box.min + box.max) * 0.5;
        for (int a = 0; a < 3; a++)
            if (!std::isfinite(center[a])) center[a] = 0.0;  // cannot be sorted
        centers.push_back(center);
    }
    std::vector<unsigned> order(m_elements.size());
    std::iota(order.begin(), order.end(), 0u);
    buildNode(0, static_cast<unsigned>(order.size()), order, centers);

    std::vector<BaseElement::SPtr> elements;
    for (const unsigned e : order) elements.push_back(m_elements[e]);
    m_elements.swap(elements);
    listVertices();
    updateBoxes();
}

void BVHBroadPhase::listVertices() {
    m_vertices.clear();
    m_vertexIds.clear();
    m_firstVertex.assign(1, 0);
    std::unordered_map<const BaseProximity*, unsigned> ids;
    for (const BaseElement::SPtr& element : m_elements) {
        const BaseElement& e = *element;
        // exactly these types: a curve does not lie in the box of its vertices
        if (typeid(e) == typeid(EdgeElement) || typeid(e) == typeid(TriangleElement) ||
            typeid(e) == typeid(TetrahedronElement)) {
            for (auto it = e.pointElements().cbegin(); it != e.pointElements().cend(); it++) {
                const BaseProximity::SPtr vertex = (*it)->getP0();
                const auto [id, isNew] = ids.emplace(vertex.get(), static_cast<unsigned>(m_vertices.size()));
                if (isNew) m_vertices.push_back(vertex);
                m_vertexIds.push_back(id->second);
            }
        }
        m_firstVertex.push_back(static_cast<unsigned>(m_vertexIds.size()));
    }
}

void BVHBroadPhase::buildNode(unsigned begin, unsigned end, std::vector<unsigned>& order,
                              const std::vector<type::Vec3>& centers) {
    const std::size_t node = m_nodes.size();
    m_nodes.push_back({Box(), begin, end, 0});
    if (end - begin <= kLeafSize) return;

    // in two halves, along the axis on which the centers spread the most: the depth stays the logarithm of the size
    Box spread = {centers[order[begin]], centers[order[begin]]};
    for (unsigned i = begin; i < end; i++) extend(spread, Box{centers[order[i]], centers[order[i]]});
    const type::Vec3 size = spread.max - spread.min;
    const int axis = size[0] >= size[1] && size[0] >= size[2] ? 0 : (size[1] >= size[2] ? 1 : 2);
    const unsigned middle = begin + (end - begin) / 2;
    std::nth_element(order.begin() + begin, order.begin() + middle, order.begin() + end,
                     [&](unsigned a, unsigned b) { return centers[a][axis] < centers[b][axis]; });

    buildNode(begin, middle, order, centers);
    m_nodes[node].second = static_cast<unsigned>(m_nodes.size());
    buildNode(middle, end, order, centers);
}

void BVHBroadPhase::updateBroadPhase() {
    if (!d_static.getValue()) updateBoxes();
}

void BVHBroadPhase::updateBoxes() {
    constexpr double inf = std::numeric_limits<double>::infinity();
    const Box nothing = {type::Vec3(inf, inf, inf), type::Vec3(-inf, -inf, -inf)};
    m_boxes.assign(m_elements.size(), nothing);
    std::vector<type::Vec3> x;
    x.reserve(m_vertices.size());
    for (const BaseProximity::SPtr& vertex : m_vertices) x.push_back(vertex->getPosition());
    for (std::size_t e = 0; e < m_elements.size(); e++) {
        for (unsigned i = m_firstVertex[e]; i < m_firstVertex[e + 1]; i++)
            extend(m_boxes[e], Box{x[m_vertexIds[i]], x[m_vertexIds[i]]});
        if (m_firstVertex[e] < m_firstVertex[e + 1]) continue;
        const type::BoundingBox box = m_elements[e]->getBoundingBox();
        if (box.isValid()) m_boxes[e] = {box.minBBox(), box.maxBBox()};
    }
    // the children of a node come after it
    for (auto node = m_nodes.rbegin(); node != m_nodes.rend(); node++) {
        node->box = nothing;
        if (node->second == 0) {
            for (unsigned e = node->begin; e < node->end; e++) extend(node->box, m_boxes[e]);
        } else {
            extend(node->box, (node.base())->box);
            extend(node->box, m_nodes[node->second].box);
        }
    }
}

void BVHBroadPhase::visitBox(const type::Vec3& min, const type::Vec3& max, const Visitor& visit) const {
    // in the order of m_nodes, jumping over what is under a node that the box does not touch
    std::vector<unsigned> next;
    if (!m_nodes.empty()) next.push_back(0);
    while (!next.empty()) {
        const unsigned index = next.back();
        const Node& node = m_nodes[index];
        next.pop_back();
        if (!touches(node.box, min, max)) continue;
        if (node.second != 0) {
            next.push_back(node.second);
            next.push_back(index + 1);
            continue;
        }
        for (unsigned e = node.begin; e < node.end; e++)
            if (touches(m_boxes[e], min, max)) visit(m_elements[e]);
    }
}

void BVHBroadPhase::visitClosest(const type::Vec3& P, const std::function<double()>& bound,
                                 const Visitor& visit) const {
    // an empty box is at an infinite distance: never within the bound
    const auto within = [&](double d2) {
        return std::sqrt(d2) <= std::min(bound(), std::numeric_limits<double>::max());
    };
    std::vector<std::pair<unsigned, double>> next;
    if (!m_nodes.empty()) next.emplace_back(0, squaredDistance(m_nodes[0].box, P));
    while (!next.empty()) {
        const auto [index, d2] = next.back();
        const Node& node = m_nodes[index];
        next.pop_back();
        if (!within(d2)) continue;
        if (node.second != 0) {
            // not "near" and "far": the headers of Windows define macros of these names
            std::pair<unsigned, double> closest(index + 1, squaredDistance(m_nodes[index + 1].box, P));
            std::pair<unsigned, double> farthest(node.second, squaredDistance(m_nodes[node.second].box, P));
            if (farthest.second < closest.second) std::swap(closest, farthest);
            next.push_back(farthest);
            next.push_back(closest);
            continue;
        }
        for (unsigned e = node.begin; e < node.end; e++)
            if (within(squaredDistance(m_boxes[e], P))) visit(m_elements[e]);
    }
}

type::Vec3i BVHBroadPhase::getNbox() {
    return m_elements.empty() ? type::Vec3i(0, 0, 0) : type::Vec3i(1, 1, 1);
}

type::Vec3i BVHBroadPhase::getBoxCoord(const type::Vec3& /*P*/) const {
    return type::Vec3i(0, 0, 0);
}

const std::set<BaseElement::SPtr>& BVHBroadPhase::getElementSet(unsigned i, unsigned j, unsigned k) const {
    static const std::set<BaseElement::SPtr> empty;
    if (i != 0 || j != 0 || k != 0) return empty;
    return m_cell;
}

void registerBVHBroadPhase(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(sofa::core::ObjectRegistrationData(
                                 "Tree of bounding boxes built once and updated at each step: the broad phase to use "
                                 "for a surface that moves.")
                                 .add<BVHBroadPhase>());
}

}  // namespace sofa::collisionalgorithm
