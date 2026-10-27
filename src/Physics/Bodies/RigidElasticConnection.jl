# ==========================================================================
# RigidElasticConnection — rigid body ↔ elastic beam at a point (2D)
# ==========================================================================
#
# A beam with deflection η (on its own structure domain) is attached to a
# rigid body at the point x_c, usually the beam end next to the body.  The
# vertical displacement and the slope of the body at x_c are
#
#     u_z(x_c) = ξ·U(x_c),      ∂ₓu_z = ξ·S,
#
# with U = `vertical_shape(body)` and S the slope shape (2D: ∂ₓu_z = −α, the
# pitch with the sign of D3).  The connection penalizes the mismatch at x_c
# (δ = point evaluation on the beam's triangulation):
#
#     translation  k_t δ[(v − ζ·U)(η − ξ·U)]
#     rotation     k_r δ[(∂ₓv − ζ·S)(∂ₓη − ξ·S)]     (:rigid or a spring kᵣ)
#
# with k_t = β EIᵨ/h³ and, for `rotation = :rigid`, k_r = β EIᵨ/h, as for
# `PlateConnection` (EIᵨ, h of the beam).  Both terms are divided by ρw like
# the beam and body forms (EIᵨ already is).  The entity has no field of its
# own.

"""
    RigidElasticConnection(; body, structure, location, rotation = :rigid,
                           penalty = 1.0e4)

Connection of an elastic beam (an [`EulerBernoulliBeam`](@ref) or a
[`TensionedEulerBernoulliBeam`](@ref) with its own field) to a 2D
[`RigidBody`](@ref) at the point `location` of the beam, usually its end next
to the body.  The deflection of the beam follows the vertical displacement of
the body point, `η(x_c) = e_z·u(x_c)`, and with `rotation = :rigid` also its
slope, `∂ₓη(x_c) = −α`.  The entity has no field of its own and contributes
point penalty terms to the stiffness form only.

# Keywords
- `body::RigidBody` — the rigid body (2D).
- `structure` — the beam; `location` must lie on its triangulation.
- `location` — connection point `[x, z]`.
- `rotation` — `:rigid` (slope continuity), `:free` (hinge) or a rotational
  spring `kᵣ` (moment per radian, divided by ρw, as in
  [`JointRotationalSpring`](@ref)).
- `penalty` — `β` in the penalties `β EIᵨ/h³` (deflection) and `β EIᵨ/h`
  (slope), with `EIᵨ` the beam rigidity at `location` and `h` its smallest
  element.  The mismatch scales like `1/β`.

3D (plate edge) connections are not available yet.

# Example
```julia
beam  = EulerBernoulliBeam(L = 6.0, mᵨ = 0.9, EIᵨ = 1.0e3, symbol = :η, space_domain_symbol = :Γ_s)
float = RigidBody(mass = 3.7e3, inertia = 4.9e3, x_G = [12.0, 0.0], modes = (:heave, :pitch),
                  space_domain_symbol = :Γ_b)
conn  = RigidElasticConnection(body = float, structure = beam, location = [14.0, 0.0])
```
"""
struct RigidElasticConnection{S<:AbstractHydroelasticStructure} <: PhysicsParameters
    body::RigidBody
    structure::S
    location::Vector{Float64}
    rotation::Union{Symbol,Float64}
    penalty::Float64
    fe::Nothing
end

const _RIGID_ELASTIC_BEAMS = Union{EulerBernoulliBeam,TensionedEulerBernoulliBeam}

function RigidElasticConnection(; body::RigidBody, structure::AbstractHydroelasticStructure,
                                location::AbstractVector{<:Real},
                                rotation::Union{Symbol,Real} = :rigid, penalty::Real = 1.0e4)
    name = "RigidElasticConnection"
    body.ambient_dim == 2 ||
        throw(ArgumentError("$name: only 2D (beam end) connections are available, the body is $(body.ambient_dim)D"))
    structure isa _RIGID_ELASTIC_BEAMS ||
        throw(ArgumentError("$name: structure must be an EulerBernoulliBeam or a TensionedEulerBernoulliBeam, got $(typeof(structure))"))
    length(location) == 2 || throw(ArgumentError("$name: location must have length 2"))
    rotation isa Real || rotation in (:rigid, :free) ||
        throw(ArgumentError("$name: rotation must be :rigid, :free or a stiffness, got :$rotation"))
    penalty > 0 || throw(ArgumentError("$name: penalty must be positive, got $penalty"))
    structure.space_domain_symbol == body.space_domain_symbol &&
        throw(ArgumentError("$name: the beam and the body must live on different domains"))
    RigidElasticConnection(body, structure, Vector{Float64}(location),
                           rotation isa Real ? Float64(rotation) : rotation, Float64(penalty), nothing)
end

function print_parameters(c::RigidElasticConnection)
    @printf("\n[MSG] Rigid–elastic connection :%s ↔ :%s at %s\n",
            variable_symbol(c.body), variable_symbol(c.structure), c.location)
    println("[VAL] rotation = ", c.rotation, ", penalty = ", c.penalty)
end

# Field-less coupling entity: no unknowns, stiffness terms only.
variable_symbol(::RigidElasticConnection) = nothing
variable_symbols(::RigidElasticConnection) = ()
field_fe_configs(::RigidElasticConnection) = ()
ambient_dimension(c::RigidElasticConnection) = c.body.ambient_dim
has_mass_form(::RigidElasticConnection) = false
has_damping_form(::RigidElasticConnection) = false
has_stiffness_form(::RigidElasticConnection) = true
has_rhs_form(::RigidElasticConnection) = false

"""
    slope_shape(b::RigidBody) -> Function

`x -> VectorValue` with `ξ ⋅ slope_shape(b)(x) = ∂ₓ(e_z ⋅ u)`, the slope of
the vertical displacement along x (2D: `−α`).
"""
function slope_shape(b::RigidBody)
    b.ambient_dim == 2 || throw(ArgumentError("slope_shape: only 2D bodies"))
    idx = Tuple(_mode_indices(b))
    S = VectorValue(map(i -> (0.0, 0.0, -1.0)[i], idx))
    x -> S
end

# Rigidity of the beam at the connection point.
_rigidity_at(s::_RIGID_ELASTIC_BEAMS, x) = s.EIᵨ isa Function ? s.EIᵨ(x) : s.EIᵨ

"""
    connection_stiffnesses(c::RigidElasticConnection, dom::IntegrationDomains) -> (k_t, k_r)

Penalty (or spring) stiffnesses of the connection, divided by ρw: `k_t = β EIᵨ/h³`
and `k_r = β EIᵨ/h` (`:rigid`), `kᵣ` (spring) or `0` (`:free`).
"""
function connection_stiffnesses(c::RigidElasticConnection, dom::IntegrationDomains)
    _, _, h_key = skeleton_keys(c.structure.space_domain_symbol)
    haskey(dom, h_key) || (h_key = skeleton_keys(:Γη)[3])
    h = dom[h_key]
    EI = _rigidity_at(c.structure, Point(c.location...))
    k_t = c.penalty * EI / h^3
    k_r = c.rotation === :rigid ? c.penalty * EI / h : c.rotation === :free ? 0.0 : c.rotation
    return k_t, k_r
end

function stiffness(c::RigidElasticConnection, dom::IntegrationDomains, x, y)
    b, s = c.body, c.structure
    k_t, k_r = connection_stiffnesses(c, dom)
    Γs = get_triangulation(_space_measure(dom, s).quad)
    δ = DiracDelta(Γs, [Point(c.location...)])
    η, v = x[variable_symbol(s)], y[variable_symbol(s)]
    ξ, ζ = x[variable_symbol(b)], y[variable_symbol(b)]
    U = vertical_shape(b)
    val = δ(k_t * (v - ζ ⋅ U) * (η - ξ ⋅ U))
    iszero(k_r) && return val
    S = slope_shape(b)
    ex = VectorValue(1.0, 0.0)
    val + δ(k_r * (∇(v) ⋅ ex - ζ ⋅ S) * (∇(η) ⋅ ex - ξ ⋅ S))
end
