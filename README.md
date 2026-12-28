# Collision Algorithm for Needle Insertion - SOFA Plugin

[![Support](https://img.shields.io/badge/support-on_GitHub_Discussions-blue.svg)](https://github.com/sofa-framework/sofa/discussions/)
[![Discord](https://img.shields.io/badge/chat-on_Discord-darkred.svg)](https://discord.gg/G63t3a8Ra6)
[![Contact](https://img.shields.io/badge/contact-on_website-orange.svg)](https://infinytech3d.com/)
[![Support us](https://img.shields.io/badge/support_us-on_Github_Sponsor-purple.svg)](https://github.com/sponsors/InfinyTech3D)

## Description
This SOFA plugin (https://github.com/sofa-framework/sofa) provides a customized collision 
pipeline, designed specifically for needle insertion simulations. 

Coupled with SOFA haptic device plugins, the system offers tactile feedback 
for puncture resistance, release and friction during insertion and retraction.

Unity Engine integration is offered via the [`SOFAUnity`](https://github.com/InfinyTech3D/SofaUnity)
plugin by InfinyTech3D for an enhanced simulation experience. Contact us for more information!

## Features

- Proximity detection between the needle and tissue mesh primitives
- Needle insertion is simulated in phases: puncture, insertion, retraction
- Needle-tissue coupling is done using Lagrangian constraints
- Support for haptic feedback such as resistance during puncture and friction during insertion
- Compatible with SOFA-Unity integration for real-time interactive applications

## Installation and Setup

This plugin can be installed by following the official SOFA documentation for building and registering SOFA plugins
https://sofa-framework.github.io/doc/plugins/build-a-plugin-from-sources/


### Build Steps

- Set up the `external_directories` directory
- Clone into `external_directories`:
```
git clone https://github.com/InfinyTech3D/CollisionAlgorithm.git
```
- Register plugin path in the `external_directories` CMakeLists.txt.
```
sofa_add_subdirectory(plugin CollisionAlgorithm CollisionAlgorithm)
```
- Set the `SOFA_EXTERNAL_DIRECTORIES` variable pointing to `external_directories`
- Configure and generate the SOFA solution using CMake
- Compile SOFA solution (the plugin will be compiled as well)

> [!IMPORTANT]
> In order to use it, this plugin must be build alongside the downstream 
[`ConstraintGeometry`](https://github.com/InfinyTech3D/ConstraintGeometry) plugin.

Supported SOFA version: v25.06 and above

## Architecture

- doc:
    - Code documentation
- examples:
    - Various simple demo scenes (Python)
- src/CollisionAlgorithm:
    - SOFA components implementing the insertion algorithm and the supporting collision pipeline
- regression:
    - Reference files for automated non-regression tests based on SOFA's testing framework

## Get Started

- Include the `CollisionAlgorithm` plugin in a scene file.

``` <RequiredPlugin pluginName=`CollisionAlgorithm`/> ```
- Add the `CollisionLoop` component at the root node of your scene.

``` 
<FreeMotionAnimationLoop/>
<ProjectedGaussSeidelConstraintSolver tolerance='<your tolerance>' maxIt='<maximum solver iterations>' />
**<CollisionLoop/>**

<CollisionPipeline/>
<BruteForceBroadPhase/>
<BVHNarrowPhase/>
<CollisionResponse name='response' response='FrictionContactConstraint'/>
<LocalMinDistance name='proximity' alarmDistance='0.2' contactDistance='0.08'/>
``` 
This component manages the needle insertion algorithm. It can work simultaneously with the existing SOFA `CollisionPipeline` 
and can thus be added incrementally in existing SOFA scenes where contacts and collisions are modelled. 

- Create a node to represent the needle and additional nodes for the needle tip and shaft geometries.
This step is more detailed, so refer to the examples in `examples/NeedleInsertion.py` for guidance.

- Add an `InsertionAlgorithm` component inside the needle node as shown below.
```
<Node name='needleInsertion'>
    <InsertionAlgorithm name='algorithm'
        tipGeom='@<path to needle tip geometry component>'
        shaftGeom='@<path to needle shaft geometry component>'
        surfGeom='@<path to tissue surface geometry component>'
        volGeom='@<path to tissue volume geometry component>'
        punctureForceThreshold='<float>'
        tipDistThreshold='<float>'
    />
    <DistanceFilter algo='@algorithm' distance='<float>'/>
    <SecondDirection name='punctureDirection' 
        handler='@<path to the tissue surface triangle handler>'
    />
    <ConstraintUnilateral name='punctureConstraint' 
        input='@algoSkin.collisionOutput' 
        directions='@punctureDirection' 
        mu='<float>'
    />
    <FirstDirection name='bindDirection' handler='@<path to the normal handler of the needle beam'/>
    <ConstraintInsertion name='insertionConstraint' 
        input='@algorithm.insertionOutput' 
        directions='@bindDirection' 
        frictionCoeff='<float>' 
    />
</Node>
```

## Contact of a rod (or any thin object) with a surface

`InsertionAlgorithm` is written for a needle.  To detect the contact of a rod, a wire or a catheter with a triangle surface use
`ClosestProximityAlgorithm`, which has no puncture/insertion phase:

```python
root.addObject("CollisionLoop")
root.addObject("ClosestProximityAlgorithm", name="detection", dest="@Surface/geometry", distance=reach,
               **{"from": "@Rod/geometry"})        # EdgeGeometry of the rod, TriangleGeometry (+ static AABBBroadPhase) of the surface
root.addObject("SecondDirection", name="direction", handler="@Surface/normals")
root.addObject("ConstraintUnilateral", input="@detection.collisionOutput", directions="@direction",
               mu=0.1, frictionCone=True, contactDistance=rod_radius)
```
For each edge it outputs one pair, at the point of the edge closest to the surface (`projective`, default; `samples` gives
equally spaced points per edge instead).  `distance` is the farthest accepted pair and prunes the broad phase.  The geometries need a
`MechanicalObject` in `Vec3d`: put it in a child node of the rod and map it (`IdentityMapping` from rigid frames).  See
`examples/RodOnSurface.py`. For a surface that moves, with a `BVHBroadPhase`: `examples/RodOnMembrane.py` (membrane),
`examples/RodOnTissue.py` (skin mapped on a finite element block) and `examples/GuidewireInPulsatingVessel.py` (wall
whose motion is imposed). A controller that moves a surface at the beginning of a step must be added before the
`CollisionLoop`, which detects the contacts at that same event: otherwise they are those of the previous position.

Choose the broad phase of the surface from its motion:
- **it moves or deforms**: `BVHBroadPhase`, a tree of boxes that is only updated at each step;
- **it is fixed**: either one, with `isStatic=True`. The cells of an `AABBBroadPhase` must be small then: with 20 000 to 80 000
  triangles, `nbox` of 80 per side is about twice as fast as 20, and 160 three times.

## What the plugin contains

Besides the needle algorithm (`InsertionAlgorithm`), the plugin now provides the detection side for rods, wires and tubes.  Options added to existing
components are **off by default**.

| Component | Purpose |
|---|---|
| `ClosestProximityAlgorithm` | closest pairs of a rod (points, edges or Hermite curves) against a surface or a curve; options `matchPairs` (stable pair identity), `mergeDuplicates`, `ccd` (report swept impacts), `ccdContacts` (add contacts found by a swept test), `projectiveIterations`, `allPairs` (every close triangle, for the barrier of ConstraintGeometry), `wholeEdges` (with `allPairs`: also the nodes of the rod and its closest points to the edges of the surface) |
| `BVHBroadPhase` | tree of bounding boxes that follows a surface that moves; the closest point and the swept tests are the same as without a broad phase, filters included |
| `HermiteEdgeGeometry` and `HermiteEdgeProximity` (on `Rigid3d` frames) | cubic curve between two frames, exact Jacobian |
| `toolbox/ProximityKey.h` | identity of a pair from one step to the next (`PairMatcher`) |
| `toolbox/DistanceDerivatives.h` | distance, gradient and Hessian (frozen or with the projection term) of a pair |
| `toolbox/TimeOfImpact.h`, `operations/TimeOfImpact` | continuous collision detection: point-triangle, edge-triangle, edge-edge, polyline; `largestSafeStep`: part of a motion that keeps a fraction of the gap to every triangle that the element is in front of, for the step filter of a solver |
| `SweptSphereAlgorithm`, `RadiusProfile`, `SweptSurfaceProximity`, `toolbox/SweptSphere.h` | volumes swept by a sphere of linear radius: rod against point, triangles, curve; rod in a bore (`contained`) |
| `AxialFilter` (`keep` = notBeyond, inside, behind) | filter on the axial part of the offset of a pair on a Hermite curve: drops the nodes that left the tip of a tube, keeps the guide behind its base |

Known limits: `projective` starts from three points of the edge, so that an edge longer than the waves of the surface can get a pair that is not its closest one, or none; the swept tests move the vertices on straight lines; `findFirstImpact` assumes a fixed surface; the swept-sphere algorithm has no broad phase; `AxialFilter` `behind` is valid for a curve of one edge only.
Unit tests are in `tests/unit` (17 executables); the swept-sphere volumes are tested in `HermiteEdgeTest`, the filter in `AxialFilterTest`.

## Acknowledgments
This project builds upon the original repository from 
[ICube Laboratory, University of Strasbourg](https://icube.unistra.fr/en/) 
and extends it with a needle insertion algorithm and additional functionality.
