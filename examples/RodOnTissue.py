"""A stiff rod is pressed on a block of soft tissue, then dragged sideways.

The block is a coarse finite element model; its skin is a finer surface, mapped on it, that follows its deformation.
The broad phase of the skin is a BVHBroadPhase, whose boxes follow the skin at every step.  To compare, replace it by
AABBBroadPhase (nbox=[20, 20, 4], method=2), which is filled again at every step.
Units: mm, kg, s (1 kPa = 1 in these units).
runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry RodOnTissue.py
"""
import Sofa

ROD_RADIUS = 1.5
ROD_LENGTH = 100.0
ROD_BEAMS = 20
ROD_YOUNG = 2e7            # 20 GPa
PRESS_DEPTH = 6.0          # of the base of the rod, below the first contact
DRAG = 15.0                # sideways, once pressed
SPEED = 20.0

TISSUE = [80.0, 60.0, 20.0]
TISSUE_NODES = [13, 10, 5]
TISSUE_YOUNG = 20.0        # 20 kPa
SKIN_CELLS = 80            # the skin is made of 2 * CELLS * CELLS triangles


class Motion(Sofa.Core.Controller):
    """Lowers the base of the rod, then drags it sideways."""

    def __init__(self, base, **kwargs):
        super().__init__(**kwargs)
        self.base = base
        self.start = [float(v) for v in base.position.value[0]]

    def onAnimateBeginEvent(self, event):
        travel = SPEED * (self.getContext().time.value + event["dt"])
        with self.base.position.writeable() as x:
            x[0][2] = self.start[2] - min(travel, PRESS_DEPTH + 1.0)
            x[0][1] = self.start[1] + min(max(travel - PRESS_DEPTH - 1.0, 0.0), DRAG)


def createScene(root):
    root.gravity = [0, 0, 0]
    root.dt = 0.01
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.AnimationLoop", "Sofa.Component.Constraint.Lagrangian.Solver",
                                                 "Sofa.Component.Constraint.Lagrangian.Correction",
                                                 "Sofa.Component.Constraint.Projective", "Sofa.Component.Engine.Select",
                                                 "Sofa.Component.IntegrationScheme.Backward", "Sofa.Component.LinearSolver.Direct",
                                                 "Sofa.Component.Mapping.Linear", "Sofa.Component.Mass",
                                                 "Sofa.Component.SolidMechanics.FEM.Elastic", "Sofa.Component.SolidMechanics.Spring",
                                                 "Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic",
                                                 "Sofa.Component.Topology.Container.Grid", "Sofa.Component.Topology.Mapping",
                                                 "Sofa.Component.Visual", "Sofa.GL.Component.Rendering3D",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels showCollisionModels showWireframe")
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("BlockGaussSeidelConstraintSolver", tolerance=1e-6, maxIterations=500)
    root.addObject("CollisionLoop")

    # the rod starts 1 mm above the tissue; its base is outside the block
    nodes = [[-20.0 + i * ROD_LENGTH / ROD_BEAMS, -8.0, TISSUE[2] + ROD_RADIUS + 1.0] for i in range(ROD_BEAMS + 1)]
    edges = [[i, i + 1] for i in range(ROD_BEAMS)]
    base = root.addChild("Base")
    base.addObject("MechanicalObject", name="state", template="Rigid3d", position=nodes[0] + [0, 0, 0, 1])

    rod = root.addChild("Rod")
    rod.addObject("EulerImplicitIntegrationScheme", rayleighStiffness=0.05, rayleighMass=0.0)
    rod.addObject("SparseLDLSolver", name="linearSolver", template="CompressedRowSparseMatrixd")
    rod.addObject("EdgeSetTopologyContainer", name="topology", position=nodes, edges=edges)
    rod.addObject("MechanicalObject", name="state", template="Rigid3d", position=[p + [0, 0, 0, 1] for p in nodes])
    rod.addObject("UniformMass", totalMass=0.005)
    rod.addObject("BeamFEMForceField", radius=ROD_RADIUS, youngModulus=ROD_YOUNG, poissonRatio=0.3)
    rod.addObject("RestShapeSpringsForceField", points=[0], external_points=[0], external_rest_shape="@/Base/state",
                  stiffness=1e6, angularStiffness=1e8)
    rod.addObject("LinearSolverConstraintCorrection", linearSolver="@linearSolver")
    line = rod.addChild("Line")
    line.addObject("EdgeSetTopologyContainer", name="topology", position=nodes, edges=edges)
    line.addObject("MechanicalObject", name="state", template="Vec3d", position=nodes)
    line.addObject("EdgeGeometry", name="geometry", mstate="@state", topology="@topology")
    line.addObject("IdentityMapping")

    corner = [0.0, -TISSUE[1] / 2, 0.0]
    opposite = [TISSUE[0], TISSUE[1] / 2, TISSUE[2]]
    grid = root.addChild("Grid")
    grid.addObject("RegularGridTopology", name="hexahedra", n=TISSUE_NODES, min=corner, max=opposite)
    tissue = root.addChild("Tissue")
    tissue.addObject("EulerImplicitIntegrationScheme", rayleighStiffness=0.05, rayleighMass=0.0)
    tissue.addObject("SparseLDLSolver", name="linearSolver", template="CompressedRowSparseMatrixMat3x3d")
    tissue.addObject("TetrahedronSetTopologyContainer", name="topology", position="@../Grid/hexahedra.position")
    tissue.addObject("TetrahedronSetTopologyModifier")
    tissue.addObject("Hexa2TetraTopologicalMapping", input="@../Grid/hexahedra", output="@topology")
    tissue.addObject("MechanicalObject", name="state", template="Vec3d")
    tissue.addObject("UniformMass", totalMass=0.1)
    tissue.addObject("TetrahedronFEMForceField", method="large", youngModulus=TISSUE_YOUNG, poissonRatio=0.45)
    tissue.addObject("BoxROI", name="bottom", box=[corner[0] - 1, corner[1] - 1, -0.1, opposite[0] + 1, opposite[1] + 1, 0.1])
    tissue.addObject("FixedProjectiveConstraint", indices="@bottom.indices")
    tissue.addObject("LinearSolverConstraintCorrection", linearSolver="@linearSolver")

    skin = tissue.addChild("Skin")
    row = SKIN_CELLS + 1
    vertices = [[TISSUE[0] * i / SKIN_CELLS, corner[1] + TISSUE[1] * j / SKIN_CELLS, TISSUE[2]]
                for j in range(row) for i in range(row)]
    triangles = []
    for j in range(SKIN_CELLS):
        for i in range(SKIN_CELLS):
            a = j * row + i
            triangles += [[a, a + 1, a + row], [a + 1, a + row + 1, a + row]]
    skin.addObject("TriangleSetTopologyContainer", name="topology", position=vertices, triangles=triangles)
    skin.addObject("MechanicalObject", name="state", template="Vec3d", position=vertices)
    skin.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    skin.addObject("PhongTriangleNormalHandler", name="normals", geometry="@geometry")
    skin.addObject("BVHBroadPhase", name="broadPhase", geometry="@geometry")
    skin.addObject("BarycentricMapping")

    root.addObject("ClosestProximityAlgorithm", name="detection", dest="@Tissue/Skin/geometry", distance=ROD_RADIUS + 1.5,
                   **{"from": "@Rod/Line/geometry"})
    root.addObject("SecondDirection", name="direction", handler="@Tissue/Skin/normals")
    root.addObject("ConstraintUnilateral", name="contact", input="@detection.collisionOutput", directions="@direction",
                   mu=0.3, frictionCone=True, contactDistance=ROD_RADIUS)
    root.addObject(Motion(base.state, name="motion"))
    return root
