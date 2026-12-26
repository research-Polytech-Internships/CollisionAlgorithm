"""A flexible rod (a chain of mass points joined by springs) falls onto a membrane that it deforms.

Same contact pipeline as RodOnSurface.py, with a surface that moves: its broad phase is a BVHBroadPhase, a tree of
bounding boxes that follows the surface. A grid (AABBBroadPhase) would be filled again at every step.
Units: mm, kg, s.   runSofa -l CollisionAlgorithm -l ConstraintGeometry RodOnMembrane.py
"""
import Sofa

ROD_RADIUS = 1.0
POINTS = 11
SEGMENT = 10.0
CELLS = 40  # the membrane is made of 2 * CELLS * CELLS triangles
SIDE = 160.0


def createScene(root):
    root.gravity = [0, 0, -9810]
    root.dt = 0.005
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.AnimationLoop", "Sofa.Component.Constraint.Lagrangian.Solver",
                                                 "Sofa.Component.Constraint.Lagrangian.Correction",
                                                 "Sofa.Component.IntegrationScheme.Backward", "Sofa.Component.LinearSolver.Direct",
                                                 "Sofa.Component.Constraint.Projective", "Sofa.Component.Mass", "Sofa.Component.SolidMechanics.Spring",
                                                 "Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic",
                                                 "Sofa.Component.Visual", "Sofa.GL.Component.Rendering3D",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels showCollisionModels showInteractionForceFields")
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("BlockGaussSeidelConstraintSolver", tolerance=1e-8, maxIterations=200)
    root.addObject("CollisionLoop")

    positions = [[20.0 + i * SEGMENT * 0.9, 0.0, 6.0 + 0.5 * i] for i in range(POINTS)]   # tilted: one end touches first
    rod = root.addChild("Rod")
    rod.addObject("EulerImplicitIntegrationScheme", rayleighStiffness=0.1)
    rod.addObject("SparseLDLSolver", name="linearSolver", template="CompressedRowSparseMatrixd")
    rod.addObject("EdgeSetTopologyContainer", name="topology", position=positions,
                  edges=[[i, i + 1] for i in range(POINTS - 1)])
    rod.addObject("MechanicalObject", name="state", template="Vec3d", position=positions)
    rod.addObject("UniformMass", totalMass=0.01)
    rod.addObject("MeshSpringForceField", stiffness=2e4, damping=1)
    rod.addObject("GenericConstraintCorrection", linearSolver="@linearSolver")
    rod.addObject("EdgeGeometry", name="geometry", mstate="@state", topology="@topology")

    surface = root.addChild("Surface")
    row = CELLS + 1
    step = SIDE / CELLS
    nodes = [[-15.0 + i * step, -SIDE / 2 + j * step, 0.0] for j in range(row) for i in range(row)]
    triangles = []
    for j in range(CELLS):
        for i in range(CELLS):
            a = j * row + i
            triangles += [[a, a + 1, a + row], [a + 1, a + row + 1, a + row]]
    border = [j * row + i for j in range(row) for i in range(row) if i in (0, CELLS) or j in (0, CELLS)]
    surface.addObject("EulerImplicitIntegrationScheme", rayleighStiffness=0.05)
    surface.addObject("SparseLDLSolver", name="linearSolver", template="CompressedRowSparseMatrixd")
    surface.addObject("TriangleSetTopologyContainer", name="topology", position=nodes, triangles=triangles)
    surface.addObject("MechanicalObject", name="state", template="Vec3d", position=nodes)
    surface.addObject("UniformMass", totalMass=0.02)
    surface.addObject("MeshSpringForceField", stiffness=50, damping=0.01)
    surface.addObject("FixedProjectiveConstraint", indices=border)
    surface.addObject("LinearSolverConstraintCorrection", linearSolver="@linearSolver")
    surface.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    surface.addObject("PhongTriangleNormalHandler", name="normals", geometry="@geometry")
    surface.addObject("BVHBroadPhase", name="broadphase", geometry="@geometry")

    root.addObject("ClosestProximityAlgorithm", name="detection", dest="@Surface/geometry", distance=ROD_RADIUS + 2.0,
                   **{"from": "@Rod/geometry"})
    root.addObject("SecondDirection", name="direction", handler="@Surface/normals")
    root.addObject("ConstraintUnilateral", name="contact", input="@detection.collisionOutput", directions="@direction",
                   mu=0.3, frictionCone=True, contactDistance=ROD_RADIUS)
    return root
