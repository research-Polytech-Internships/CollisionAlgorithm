# Algorithm Component Group

This directory contains high-level algorithms that implement the `doDetection()` method. They inherit from `CollisionAlgorithm` and are executed at each simulation step by the `CollisionLoop`. These algorithms orchestrate the various `operations` and `geometries` to produce meaningful collision or proximity data.

## Core Concepts

### `BaseAlgorithm`

`BaseAlgorithm.h` provides a base class for most algorithms in this plugin. It extends the `CollisionAlgorithm` interface by adding a filtering mechanism. Other components inheriting from `BaseFilter` can be linked to a `BaseAlgorithm` to dynamically accept or reject proximity pairs based on custom criteria (e.g., distance).

## Concrete Implementations

-   **`InsertionAlgorithm`**: This is the main algorithm of the plugin, designed to simulate the entire process of a needle insertion. It manages the puncture of a surface, the subsequent insertion into a volume, and collisions with the needle shaft. Its behavior is implemented as a state machine that changes based on whether the puncture has occurred. See the main project `README.md` for a detailed description.

-   **`ClosestProximityAlgorithm`**: contact of a thin object (rod, wire, needle shaft) against a surface: for each element of `from`, the closest proximity on `dest` within `distance`. With `projective`, one pair per edge at its closest approach.

    The detection looks at the positions at the start of the step, so a fast element can cross a thin surface without ever giving a pair. Two options use a continuous collision detection (`toolbox/TimeOfImpact.h`), both off by default. The surface can move and deform during the step (a deformable tissue); do not set `isStatic` on its broad phase in that case:
    -   `ccd` reports, after the fact, the elements whose path over the last step touched the surface (`numSweptImpacts`);
    -   `ccdContacts` prevents the crossing: after the free motion of a `FreeMotionAnimationLoop`, a pair is added for every element without one whose motion comes within `ccdContactDistance` of the surface, itself moving to its free positions (`numCcdContacts`). Set `ccdContactDistance` to the `contactDistance` of the constraint, and `distance` to a finite value larger than it:

        ```xml
        <ClosestProximityAlgorithm name="Detect" from="@Rod/geom" dest="@Wall/geom" distance="6"
                                   ccdContacts="true" ccdContactDistance="5"/>
        <ConstraintUnilateral input="@Detect.collisionOutput" directions="@wallDirection" contactDistance="5"/>
        ```

-   **`Find2DClosestProximityAlgorithm`**: A specialized algorithm that finds the closest proximity between two geometries after projecting them into a 2D space using a given projection matrix. This can be useful for simulating interactions guided by 2D imaging like ultrasound.
