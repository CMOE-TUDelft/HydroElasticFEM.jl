"""
    HydroElasticFEM

Finite element analysis of hydroelastic wave–structure interaction problems
in very large floating structures.

Uses a continuous/discontinuous Galerkin (C/DG) formulation coupling linearised
potential flow fluid models with structural models (membranes, Euler–Bernoulli beams,
Kirchhoff–Love plates, Timoshenko beams, resonators), implemented using
[Gridap.jl](https://github.com/gridap/Gridap.jl) as a base finite element library.

# Quick start

```julia
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Physics as P
import HydroElasticFEM.Simulation as S

# Build 2-D tank domain
domain = G.TankDomain(L=10.0, H=1.0, nx=60, ny=8)

# Define physics entities
fluid   = P.PotentialFlow()
surface = P.FreeSurface()

# Run frequency-domain simulation at ω = 1 rad/s
config  = PH.FreqDomainConfig(ω=1.0)
problem = S.build_problem(domain, P.PhysicsParameters[fluid, surface], config)
result  = S.simulate(problem)

# Unpack solution fields: velocity potential ϕ, free-surface elevation κ
phi_h, kappa_h = result.solution
```

See the `examples/` directory for complete simulation scripts, and the online
documentation for the theory, API reference, and validation benchmarks.

# Reference
Colomés, O., Verdugo, F., & Akkerman, I. (2023). A monolithic finite element
formulation for the hydroelastic analysis of very large floating structures.
*Int. J. Numer. Methods Eng.*, 124(3), 714–751. DOI: 10.1002/nme.7140
"""
module HydroElasticFEM

  const PKG_ROOT = normpath(joinpath(@__DIR__, ".."))  # because @__DIR__ here is src/

  # IO / ParameterHandler (config structs, loaded early)
  include(joinpath(@__DIR__, "IO", "ParameterHandler.jl"))
  using .ParameterHandler

  # Geometry
  include(joinpath(@__DIR__, "Geometry", "Geometry.jl"))
  using .Geometry

  # Shared immutable assembly contexts
  include(joinpath(@__DIR__, "AssemblyContexts.jl"))
  using .AssemblyContexts

  # Physics (new canonical types)
  include(joinpath(@__DIR__, "Physics", "Physics.jl"))
  using .Physics

  # Simulation (simulation orchestrator)
  include(joinpath(@__DIR__, "Simulation", "Simulation.jl"))
  using .Simulation

  # PostProcessing (reflection/transmission/absorption coefficients, etc.)
  include(joinpath(@__DIR__, "PostProcessing", "PostProcessing.jl"))
  using .PostProcessing

  include(joinpath(PKG_ROOT, "src", "Utilities.jl"))

  ## Utilities.jl functions included here
  # print_properties()
  # map_vertical_GP_for_const_dep()

  # ── Geometry public API ────────────────────────────────────────────────────
  # Domain constructors — users build one of these to describe the geometry
  export AbstractDomain, STANDARD_TAGS
  export TankDomain
  export AbstractSurfaceZone, StructureDomain, DampingZone, JointDomain, ResonatorDomain
  export AbstractJointDomain, JointLineDomain, hinge_grid, StructureConnection
  export CartesianDomain
  export GmshDomain
  # Domain query helpers
  export boundary_tags, ambient_dimension
  export get_boundary
  export get_plate_triangulation
  export validate_gmsh_tags
  # Geometry pipeline (build_model → build_triangulations → get_integration_domains)
  export build_model, build_triangulations, get_integration_domains
  export TankTriangulations, IntegrationDomains

  # ── Physics public API ──────────────────────────────────────────────────────
  # Entity types — users construct instances of these
  export PhysicsParameters, print_parameters
  export PotentialFlow, FreeSurface, Membrane, EulerBernoulliBeam
  export TensionedEulerBernoulliBeam
  export KirchhoffLovePlate
  export TimoshenkoBeam
  export ResonatorSingle, ResonatorArray, resonator_array
  export AbstractRigidBody, RigidBody, RigidBodySpring, RigidBodyJoint, RigidElasticConnection
  # Physics helper functions
  export build_kl_tensor, build_KL_tensor
  export equivalent_beam_rigidity
  # Wave absorbers on structures
  export StructuralDampingZone, ramp_profile
  # Extension interface — needed by users implementing new physics models
  export variable_symbol
  export has_mass_form, has_damping_form, has_stiffness_form, has_rhs_form
  # AbstractHydroelasticStructure extension interface — needed by users adding
  # a new single-field hydroelastic structure (see Membrane, EulerBernoulliBeam,
  # TensionedEulerBernoulliBeam for reference implementations)
  export mass_density, damping_parameter, stiffness_operator
  # Assembly context types — needed for custom physics dispatch
  export AbstractAssemblyContext, FrequencyAssemblyContext, TimeAssemblyContext

  # ── ParameterHandler public API ────────────────────────────────────────────
  # Configuration types — users construct these to set up simulations
  export FESpaceConfig, TimeConfig
  export FreqDomainConfig, TimeDomainConfig

  # ── Simulation public API ───────────────────────────────────────────────────
  # Primary simulation entry points — users call build_problem then simulate
  export build_problem
  export SimResult, body_motion, joint_reaction
  export simulate

  # ── PostProcessing public API ───────────────────────────────────────────────
  # Wave decomposition building blocks (physics-agnostic)
  export WaveProbeFit, fit_wave_components
  export suggest_probe_offsets, probe_positions, sample_probe_line
  # Reflection / transmission / absorption coefficients
  export ReflectionTransmissionResult, reflection_transmission_coefficients
  export absorption_coefficient
  # Energy flux and dissipation-based absorption (cross-check route)
  export group_velocity, energy_flux
  export absorption_from_dissipated_power, resonator_dissipated_power

end # module HydroElasticFEM
