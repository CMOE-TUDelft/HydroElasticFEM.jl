# Rigid Bodies

A [`RigidBody`](@ref HydroElasticFEM.Physics.RigidBody) is a floating body
described by a few global degrees of freedom (its rigid-body modes) instead
of a deflection field.  It is coupled to the potential flow on its wetted
surface and can be connected to the ground, to other bodies, and to elastic
beams and plates, or carry resonators.  It works in the frequency and the
time domain, in 2D and 3D.

This page shows how to set up the common cases.  The theory is in
[Theory](@ref), the full API in [Rigid Bodies (Physics)](@ref) and [PostProcessing](@ref),
and three runnable tutorials are in `examples/` (see [Examples](@ref)).

## Conventions

- **Modes.**  2D `(x, z)`: `(:surge, :heave, :pitch)`.  3D `(x, y, z)`:
  `(:surge, :sway, :heave, :roll, :pitch, :yaw)`.  `modes` selects a subset;
  the body unknown has one component per active mode, in that order.
- **Rotations** are small rotations about the reference point `x_ref`
  (default: the centre of gravity), with the displacement
  `u(x) = ξ_t + α × (x − x_ref)`.  In 2D, pitch is the rotation about `y`,
  so a positive pitch moves the points ahead of `x_ref` (larger `x`) **down**:
  `u_z = ξ_heave − α (x − x_ref)`.
- **Time dependence** in the frequency domain is `e^{−iωt}`: the radiation
  force is `F = (ω²A + iωB) ξ` and the body equation
  `[−ω²(M + A) − iω(B + B_ext) + C] ξ = X`.
- **Units.**  Masses, inertias, stiffnesses and damping coefficients are
  dimensional (per unit width in 2D); the weak forms divide them by `ρw` like
  every other entity.
- **Incident waves** must be given as complex Airy amplitudes (see below).

## A zero-draft body

A body of negligible draft lives on a `StructureDomain` of the free surface,
like a beam, but with its own `domain_symbol`:

```julia
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Simulation as S

ρw, H0, ω = 1025.0, 10.0, 1.5
fe = PH.FESpaceConfig(order = 2, vector_type = Vector{ComplexF64})
tank = G.TankDomain(L = 80.0, H = H0, nx = 80, ny = 5, map = x -> VectorValue(x[1], x[2] - H0),
    structure_domains = [G.StructureDomain(L = 4.0, x₀ = [38.0, 0.0], domain_symbol = :Γ_p)])
body = P.RigidBody(mass = ρw * 0.9 * 4.0, inertia = ρw * 0.9 * 4.0^3 / 12, x_G = [40.0, 0.0],
                   modes = (:heave, :pitch), symbol = :ξ, space_domain_symbol = :Γ_p, fe = fe)
```

The default `hydrostatics = :zero_draft` gives the restoring term
`∫ g (ζ·N)(ξ·N)` on the wetted surface, the same as the hydrostatic term of
the elastic structures.  A zero-draft body has no restoring and no fluid
force in surge (2D) or in surge, sway and yaw (3D): leave these modes out of
`modes`, or restrain them through `K_ext` (the constructor checks this).

Add the body to the physics list and solve as usual.  The fluid is set up
as in [Run Your First Hydroelastic Simulation](@ref), with the incident wave
given as a **complex** amplitude (a real `WaveSpec` snapshot used as an
amplitude only feeds half of the wave into the tank):

```julia
k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
ϕI(x) = -im * 9.81 * η0 / ω * cosh(k * (x[2] + H0)) / cosh(k * H0) * exp(im * k * x[1])
inlet = P.PrescribedInletPotentialBC(domain = :dΓin, quantity = :traction,
                                     forcing = x -> -2im * k * ϕI(x))
```

```julia
prob = S.build_problem(tank, P.PhysicsParameters[fluid..., body], PH.FreqDomainConfig(ω = ω))
res  = S.simulate(prob)
ξ    = S.body_motion(res, body)        # (heave = …, pitch = …), complex amplitudes
```

## A finite-draft box

Boxes are cut out of the Cartesian tank with
[`BodyCutout`](@ref HydroElasticFEM.Geometry.BodyCutout); their faces must
lie on mesh lines (checked through the wetted area).  The wetted surface
(bottom and sides) gets the key `domain_symbol`:

```julia
tank = G.TankDomain(L = 80.0, H = 10.0, nx = 160, ny = 20, map = x -> VectorValue(x[1], x[2] - 10.0),
    body_cutouts = [G.BodyCutout(L = 10.0, d = 2.0, x₀ = [35.0, 0.0], domain_symbol = :Γ_b)])
m = 1025.0 * 10.0 * 2.0                       # freely floating: ρV = m
barge = P.RigidBody(mass = m, inertia = m * (10.0^2 + 2.0^2) / 12, x_G = [40.0, -1.0],
                    x_ref = [40.0, 0.0], hydrostatics = :from_mesh, symbol = :ξ,
                    space_domain_symbol = :Γ_b, fe = fe)
```

`hydrostatics = :from_mesh` computes the full hydrostatic matrix (waterplane
area and moments, displaced volume, centre of buoyancy, `−m g z_G`) from
integrals over the wetted surface
([`hydrostatic_matrix`](@ref HydroElasticFEM.Physics.hydrostatic_matrix)),
and warns if the body is not in equilibrium.  In 3D, `BodyCutout` takes a
width `W`; a box may touch the side walls (e.g. span a channel).  Curved
bodies need a Gmsh mesh with a tag per body (not available yet).

## Hydrodynamic coefficients

Added mass, radiation damping and excitation come from separate radiation
and diffraction problems on the same mesh:

```julia
import HydroElasticFEM.PostProcessing as PP
cfg  = PH.FreqDomainConfig(ω = ω)
A, B = PP.radiation_coefficients(tank, fluid_without_incident_wave, barge, cfg)
prob_d = S.build_problem(tank, fluid, cfg)             # body left out: a fixed wall
X    = PP.excitation_force(prob_d, S.simulate(prob_d), barge)
ξ    = PP.rigid_body_response(barge, S.get_integration_domains(prob_d), ω, A, B, X)
```

`rigid_body_response` reproduces the coupled solve to round-off.  For a
power take-off (`B_ext`, or a damping `RigidBodySpring`),
`PP.rigid_body_dissipated_power(ξ, ω, B_pto)` gives the absorbed power and
`PP.absorption_from_dissipated_power` the absorption coefficient.

## Springs, dampers and joints

[`RigidBodySpring`](@ref HydroElasticFEM.Physics.RigidBodySpring) is a
linear spring and damper between a point of one body and a point of another
body or of the ground (`body_b = :ground`, the default): moorings, PTOs,
inter-body springs.

```julia
mooring = P.RigidBodySpring(body_a = b1, p_a = [36.0, 0.0], K = 2.0e3, direction = [1.0, 0.0])
pto     = P.RigidBodySpring(body_a = b1, body_b = b2, p_a = [38.0, 0.0], p_b = [40.0, 0.0],
                            B = 1.0e4, direction = [0.0, 1.0])
```

[`RigidBodyJoint`](@ref HydroElasticFEM.Physics.RigidBodyJoint) constrains
the relative motion at a point: `:hinge` (2D: both translations; 3D: also
the rotations about the axes orthogonal to `axis`), `:ball` (3D) or
`:fixed`.

```julia
hinge = P.RigidBodyJoint(body_a = b1, body_b = b2, point = [38.0, 0.0])      # multiplier
R     = S.joint_reaction(res, hinge)                                       # reaction on b1
hinge_td = P.RigidBodyJoint(body_a = b1, body_b = b2, point = [38.0, 0.0],
                            method = :penalty, penalty = 1.0e8)
```

`method = :multiplier` (the default) is exact and adds the reaction as an
unknown; it is frequency-domain only.  `method = :penalty` adds no unknown
and works in both domains; the constraint error scales like `1/penalty`.

## Rigid–elastic connections

[`RigidElasticConnection`](@ref HydroElasticFEM.Physics.RigidElasticConnection)
attaches an elastic structure with its own field to a body: a beam at a
point in 2D, a `KirchhoffLovePlate` along a straight edge segment in 3D.
The structure and the body must have their own domains, e.g. two adjacent
`StructureDomain`s:

```julia
beam = P.EulerBernoulliBeam(L = 6.0, mᵨ = 0.9, EIᵨ = 50.0, symbol = :η, space_domain_symbol = :Γ_s, fe = fe)
conn = P.RigidElasticConnection(body = body, structure = beam, location = [38.0, 0.0])
# 3D: conn = P.RigidElasticConnection(body = body, structure = plate,
#                                    location = ([38.0, 0.0, 0.0], [38.0, 4.0, 0.0]))
```

`rotation = :rigid` (default) also matches the slope, `:free` makes a hinge,
and a number is a rotational spring.  The coupling is a penalty
(`penalty = 1e4`, scaled with the rigidity and element size of the
structure, as in `PlateConnection`).

## Resonators on a body

A resonator is attached to a body by giving the body's wetted-surface key as
its host, with a `ResonatorDomain` on that surface.  It then acts on the
vertical displacement of the body point under it:

```julia
tank = G.TankDomain(...; resonator_domains = [G.ResonatorDomain(location = [39.0, 0.0],
                                                                trian_symbol = :Γ_p, delta_symbol = :δ1)])
ra = P.ResonatorArray([P.ResonatorSingle(M = 200.0, K = 392.0, C = 40.0, symbol = :q1,
                                         host_domain_symbol = :Γ_p, delta_domain_symbol = :δ1, fe = fe)])
```

The vertical displacement of a rigid body does not depend on height, so a
resonator on a finite-draft box can be placed on its bottom, below the
attachment point.

## Time domain

Rigid bodies, springs, penalty joints, rigid–elastic connections and
resonators work unchanged in the time domain (`TimeDomainConfig`, real
`vector_type`).  Multiplier joints are rejected there: use
`method = :penalty`.  Initial body displacements are set through
`TimeConfig(u0 = …)` like any other field, e.g. a heave free decay:

```julia
X0 = S.get_test_fe_space(prob)(0.0)
v0 = zeros(num_free_dofs(X0)); v0[first_dof_of_ξ] = 0.1
u  = FEFunction(X0, v0); z = zero(X0)
tc = PH.TimeConfig(Δt = T / 40, tf = 4T, u0 = [u[i] for i in 1:3],
                   u0t = [z[i] for i in 1:3], u0tt = [z[i] for i in 1:3])
```

Problems driven by an `IncidentSea` keep the precomputed spectral forcing
(bodies have no right-hand side).

## Validation

Every capability above is checked in the test suite:

| Case | Reference | Agreement |
|---|---|---|
| 2D barge A, B (surge, heave, pitch) | Matched eigenfunctions (Zheng, You & Shen 2004), reimplemented | 0.07–0.6 % on the finest mesh, rate h^{4/3} |
| Zero-draft pontoon | Rigid limit of a floating beam; Haskind; energy balance | round-off; 2.5e-4; 2e-4 |
| Hinged pontoons | Segmented stiff beam with a free hinge | < 2e-3 |
| Two boxes with a gap | Piston-mode resonance (Molin-type estimate) | 7 % (estimate only) |
| Body + beam (rigid, hinge, spring) | Beam with a stiff segment behind a joint | < 1e-4 |
| Body + resonators | Impedance formula from A, B, X | round-off |
| 3D channel-wide box | 2D barge × width | round-off |
| 3D six-mode box | Symmetry, reciprocity, coupled = coefficients | round-off |
| 3D plate edge + body | 2D beam end + body | round-off |
| Time domain | Frequency-domain steady state; free-decay frequency and damping | < 1 %, 2nd order in Δt; ~1 % |

Not yet covered: curved bodies (needs Gmsh body tags; GridapGmsh crashes on
macOS ARM64) and therefore the truncated-cylinder benchmark of Yeung (1981).
