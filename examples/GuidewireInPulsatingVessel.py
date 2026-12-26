"""A guidewire is pushed into a curved vessel whose wall pulsates.

The wall is a surface whose motion is imposed: all its vertices move at every step.  Its broad phase is a
BVHBroadPhase, whose boxes follow the wall; there is no size of cells to choose.  To compare, replace it by
AABBBroadPhase (nbox=[20, 20, 4], method=2), which is filled again at every step.
Units: mm, kg, s (1 kPa = 1 in these units).
runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry GuidewireInPulsatingVessel.py
"""
import numpy as np
import Sofa

WIRE_RADIUS = 0.4
WIRE_LENGTH = 100.0
WIRE_BEAMS = 40
WIRE_YOUNG = 1e6           # 1 GPa; ten times stiffer, the wire crosses the wall as soon as dt exceeds 0.005
PUSH_LENGTH = 70.0
PUSH_SPEED = 100.0

VESSEL_RADIUS = 4.0
VESSEL_STRAIGHT = 30.0     # straight part along x, then a quarter of a circle towards y
VESSEL_BEND = 40.0         # radius of the centre line in the bend
VESSEL_RINGS, VESSEL_SIDES = 160, 48   # 2 * RINGS * SIDES triangles
PULSE = 0.15               # largest change of the radius of the vessel, relative
PULSE_PERIOD = 0.4
PULSE_WAVELENGTH = 60.0


def vessel_frames():
    """Position along the vessel, centre and normal (in the plane of the bend) of each ring."""
    s = np.linspace(0.0, VESSEL_STRAIGHT + VESSEL_BEND * np.pi / 2, VESSEL_RINGS + 1)
    angle = np.maximum(s - VESSEL_STRAIGHT, 0.0) / VESSEL_BEND
    centre = np.column_stack([np.minimum(s, VESSEL_STRAIGHT) + VESSEL_BEND * np.sin(angle),
                              VESSEL_BEND * (1.0 - np.cos(angle)), np.zeros_like(s)])
    normal = np.column_stack([-np.sin(angle), np.cos(angle), np.zeros_like(s)])
    return s, centre, normal


def vessel_wall(time):
    """Vertices of the wall: a wave of radius travels along the vessel."""
    s, centre, normal = vessel_frames()
    radius = VESSEL_RADIUS * (1.0 + PULSE * np.sin(2 * np.pi * (time / PULSE_PERIOD - s / PULSE_WAVELENGTH)))
    around = np.arange(VESSEL_SIDES) * 2 * np.pi / VESSEL_SIDES
    side = normal[:, None, :] * np.cos(around)[None, :, None] + np.array([0.0, 0.0, 1.0]) * np.sin(around)[None, :, None]
    return (centre[:, None, :] + radius[:, None, None] * side).reshape(-1, 3)


class Motion(Sofa.Core.Controller):
    """Pushes the base of the wire and moves the wall."""

    def __init__(self, base, wall, **kwargs):
        super().__init__(**kwargs)
        self.base, self.wall = base, wall

    def onAnimateBeginEvent(self, event):
        time = self.getContext().time.value + event["dt"]
        with self.base.position.writeable() as x:
            x[0][0] = 5.0 - WIRE_LENGTH + min(PUSH_SPEED * time, PUSH_LENGTH)
        self.wall.position.value = vessel_wall(time)


def createScene(root):
    root.gravity = [0, 0, 0]
    root.dt = 0.005
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.AnimationLoop", "Sofa.Component.Constraint.Lagrangian.Solver",
                                                 "Sofa.Component.Constraint.Lagrangian.Correction",
                                                 "Sofa.Component.IntegrationScheme.Backward", "Sofa.Component.LinearSolver.Direct",
                                                 "Sofa.Component.Mapping.Linear", "Sofa.Component.Mass",
                                                 "Sofa.Component.SolidMechanics.FEM.Elastic", "Sofa.Component.SolidMechanics.Spring",
                                                 "Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic",
                                                 "Sofa.Component.Visual", "Sofa.GL.Component.Rendering3D",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels showCollisionModels showWireframe")
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("BlockGaussSeidelConstraintSolver", tolerance=1e-6, maxIterations=500)

    # the wire starts straight, its tip 5 mm inside the vessel
    nodes = [[5.0 - WIRE_LENGTH + i * WIRE_LENGTH / WIRE_BEAMS, 0.0, 0.0] for i in range(WIRE_BEAMS + 1)]
    edges = [[i, i + 1] for i in range(WIRE_BEAMS)]
    base = root.addChild("Base")
    base.addObject("MechanicalObject", name="state", template="Rigid3d", position=nodes[0] + [0, 0, 0, 1])

    wire = root.addChild("Wire")
    wire.addObject("EulerImplicitIntegrationScheme", rayleighStiffness=0.05, rayleighMass=0.0)
    wire.addObject("SparseLDLSolver", name="linearSolver", template="CompressedRowSparseMatrixd")
    wire.addObject("EdgeSetTopologyContainer", name="topology", position=nodes, edges=edges)
    wire.addObject("MechanicalObject", name="state", template="Rigid3d", position=[p + [0, 0, 0, 1] for p in nodes])
    wire.addObject("UniformMass", totalMass=0.001)
    wire.addObject("BeamFEMForceField", radius=WIRE_RADIUS, youngModulus=WIRE_YOUNG, poissonRatio=0.3)
    wire.addObject("RestShapeSpringsForceField", points=[0], external_points=[0], external_rest_shape="@/Base/state",
                   stiffness=1e6, angularStiffness=1e8)
    wire.addObject("LinearSolverConstraintCorrection", linearSolver="@linearSolver")
    line = wire.addChild("Line")
    line.addObject("EdgeSetTopologyContainer", name="topology", position=nodes, edges=edges)
    line.addObject("MechanicalObject", name="state", template="Vec3d", position=nodes)
    line.addObject("EdgeGeometry", name="geometry", mstate="@state", topology="@topology")
    line.addObject("IdentityMapping")

    vessel = root.addChild("Vessel")
    vertices = vessel_wall(0.0)
    triangles = []
    for ring in range(VESSEL_RINGS):
        for side in range(VESSEL_SIDES):
            a, b = ring * VESSEL_SIDES + side, ring * VESSEL_SIDES + (side + 1) % VESSEL_SIDES
            c, d = a + VESSEL_SIDES, b + VESSEL_SIDES
            triangles += [[a, c, b], [b, c, d]]   # the normals point to the inside of the vessel
    vessel.addObject("TriangleSetTopologyContainer", name="topology", position=vertices, triangles=triangles)
    vessel.addObject("MechanicalObject", name="state", template="Vec3d", position=vertices)
    vessel.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    vessel.addObject("PhongTriangleNormalHandler", name="normals", geometry="@geometry")
    vessel.addObject("BVHBroadPhase", name="broadPhase", geometry="@geometry")

    root.addObject("ClosestProximityAlgorithm", name="detection", dest="@Vessel/geometry", distance=WIRE_RADIUS + 1.5,
                   **{"from": "@Wire/Line/geometry"})
    root.addObject("SecondDirection", name="direction", handler="@Vessel/normals")
    root.addObject("ConstraintUnilateral", name="contact", input="@detection.collisionOutput", directions="@direction",
                   mu=0.05, frictionCone=True, contactDistance=WIRE_RADIUS)
    # CollisionLoop detects the contacts when the step begins: what moves at that moment must come before it
    root.addObject(Motion(base.state, vessel.state, name="motion"))
    root.addObject("CollisionLoop")
    return root
