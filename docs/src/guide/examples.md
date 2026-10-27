# Examples

Examples are located in the `examples/` directory of the repository.

## Empty tank (frequency domain)

`examples/EmptyTankExample.jl` — sets up a rectangular fluid domain with a
free surface and runs a single-frequency potential-flow simulation.

## Empty tank with time-domain damping

`examples/EmptyTankTimeDomainDampingExample.jl` — extends the frequency-domain
tank to a time-domain problem using Generalized-α time integration and a
damping-zone radiation condition.

## Floating membrane

`examples/FloatingMembraneExample.jl` — couples a `PotentialFlow` fluid with a
`Membrane` structural entity and a `FreeSurface` free-surface condition.
Demonstrates how coupling terms are detected automatically.
The setup uses the generic `TankDomain` constructor for 2D Cartesian meshes.

## Floating tensioned Euler-Bernoulli beam

`examples/FloatingTensionedBeamExample.jl` — compares `Membrane`,
`EulerBernoulliBeam`, and `TensionedEulerBernoulliBeam` on the same tank
geometry, structure span, and wave conditions, using the structured
`TankDomain`/`build_problem`/`simulate` API. Run
`FloatingTensionedBeamExample.compare_structures()` to solve all three and
print the maximum combined surface/structure probe response for each.

## Euler-Bernoulli beam with joints

`scripts/EulerBernoulliBeam_example.jl` — standalone beam problem using the
DG weak form.  For an example of a **beam with rotational-spring joints**,
see the [Setting up structural joints](@ref) section of the Geometry API
reference, which walks through the end-to-end setup:

1. Declare a `JointDomain` (location + symbol keys) inside 2D `TankDomain`.
2. Call `build_triangulations` and `get_integration_domains` — the joint
   skeleton facet and its measure/normal are built automatically.
3. Pass a `JointRotationalSpring` (matching symbols + `kᵣ`) to
   `EulerBernoulliBeam.joints`.
4. Build and solve with `build_problem` / `simulate` as usual.

## Rigid bodies

See the [Rigid Bodies](@ref "Rigid Bodies") guide for the setup.

- `examples/RigidPontoonExample.jl` — a zero-draft pontoon in heave and
  pitch: `pontoon_raos()` prints its RAOs next to those of a very stiff
  floating beam (the rigid limit); `pontoon_with_resonators()` adds two
  resonators and compares the coupled solve with the impedance formula built
  from the pontoon's added mass, damping and excitation.
- `examples/TwoBodyExample.jl` — two pontoons: `hinged_pontoons()` (joint
  reaction, multiplier vs. penalty joint) and `two_body_wec()` (a PTO damper
  between the pontoons: absorbed power and capture width).
- `examples/RigidBargeExample.jl` — a finite-draft barge cut out of the
  tank: `barge_coefficients()` (added mass and damping against an
  eigenfunction-matching reference, with mesh refinement) and
  `barge_free_decay()` (time-domain heave decay of a box against the
  frequency-domain natural frequency and damping).

## Running the examples

```julia
using HydroElasticFEM
include("examples/EmptyTankExample.jl")
```

Each example is self-contained and can be run from the Julia REPL or via
`julia --project examples/<ExampleFile>.jl`.
