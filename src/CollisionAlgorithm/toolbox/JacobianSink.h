#pragma once

#include <CollisionAlgorithm/BaseProximity.h>
#include <CollisionAlgorithm/config.h>
#include <sofa/core/behavior/BaseMechanicalState.h>

#include <array>
#include <functional>
#include <map>
#include <vector>

namespace sofa::collisionalgorithm {

/*!
 * Receiver of the Jacobian rows of proximities, used to differentiate distances (toolbox/DistanceDerivatives.h).
 * MechanicalProximity sends its rows here, instead of to the constraint matrix, when a sink is installed.
 */

/// Identifies one point (or frame) of a mechanical state
struct DofKey {
    const sofa::core::behavior::BaseMechanicalState* state = nullptr;
    unsigned index = 0;

    bool operator<(const DofKey& o) const {
        return (state != o.state) ? (std::less<const void*>()(state, o.state)) : (index < o.index);
    }
    bool operator==(const DofKey& o) const {
        return state == o.state && index == o.index;
    }
};

/// Derivative with respect to one point: 3 values (x, y, z), or 6 for a frame (force, then torque)
typedef std::array<double, 6> DofBlock;

/// Collects the rows that proximities would write in the constraint matrix
class SOFA_COLLISIONALGORITHM_API JacobianSink {
public:
    /// The sink of the current thread, nullptr when proximities write in the constraint matrix as usual
    static JacobianSink* current();

    /// Installs a sink for the lifetime of the object.  On Windows, the export of a class does not cover its nested
    /// classes
    class SOFA_COLLISIONALGORITHM_API Scope {
    public:
        explicit Scope(JacobianSink& sink);
        ~Scope();
        Scope(const Scope&) = delete;
        Scope& operator=(const Scope&) = delete;

    private:
        JacobianSink* m_previous;
    };

    /// Adds `n` values to the block (state, index) of a row
    void add(unsigned row, const sofa::core::behavior::BaseMechanicalState* state, unsigned index, const double* values,
             unsigned n) {
        if (row >= rows.size()) rows.resize(row + 1);
        DofBlock& block = rows[row][DofKey{state, index}];
        for (unsigned i = 0; i < n && i < block.size(); i++) block[i] += values[i];
    }

    std::vector<std::map<DofKey, DofBlock> > rows;
};

}  // namespace sofa::collisionalgorithm
