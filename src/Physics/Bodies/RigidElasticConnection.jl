# ==========================================================================
# RigidElasticConnection — rigid body ↔ elastic beam or plate
# ==========================================================================
#
# An elastic structure with deflection η (on its own structure domain) is
# attached to a rigid body at a point of a beam (2D) or along a straight
# segment of the edge of a plate (3D), usually where the structure meets the
# body.  The vertical displacement and the horizontal slope of the body are
#
#     u_z(x) = ξ·U(x),      ∇u_z = ξ·S,
#
# with U = `vertical_shape(body)` and S = `slope_shape(body)` (2D: ∇u_z =
# (−α, 0); 3D: ∇u_z = (−α_y, α_x, 0), small rotations of D3).  The connection
# penalizes the mismatch on Λ (a point evaluation in 2D, a line integral
# along the edge in 3D):
#
#     translation  k_t ∫_Λ (v − ζ·U)(η − ξ·U)
#     rotation     k_r ∫_Λ (∇v − ζ·S)·(∇η − ξ·S)     (:rigid or a spring kᵣ)
#
# with k_t = β Dᵨ/h³ and, for `rotation = :rigid`, k_r = β Dᵨ/h, as for
# `PlateConnection` (Dᵨ = EIᵨ of a beam or C₁₁₁₁ of a plate, h its smallest
# element).  Along a plate edge the tangential slope is already fixed by the
# deflection, so the rotation term only adds the normal slope.  All terms are
# divided by ρw like the structure and body forms (Dᵨ already is).  The
# entity has no field of its own.

const _RIGID_ELASTIC_STRUCTURES = Union{EulerBernoulliBeam,TensionedEulerBernoulliBeam,KirchhoffLovePlate}

"""
    RigidElasticConnection(; body, structure, location, rotation = :rigid,
                           penalty = 1.0e4)

Connection of an elastic structure with its own field to a
[`RigidBody`](@ref):

- 2D: an [`EulerBernoulliBeam`](@ref), [`TensionedEulerBernoulliBeam`](@ref)
  or 1D [`KirchhoffLovePlate`](@ref) at the point `location = [x, z]` of the
  beam, usually its end next to the body;
- 3D: a [`KirchhoffLovePlate`](@ref) along the straight segment
  `location = ([x, y, z], [x, y, z])` of its boundary (a plate edge, which
  must lie on mesh faces; its length is checked).

The deflection of the structure follows the vertical displacement of the
body, `η = e_z·u`, and with `rotation = :rigid` also its slope
(`∇η = ∇(e_z·u)`; 2D: `∂ₓη = −α`).  The entity has no field of its own and
contributes penalty terms to the stiffness form only.

# Keywords
- `body::RigidBody` — the rigid body.
- `structure` — the beam or plate; `location` must lie on it.
- `location` — connection point (2D) or edge segment (3D).
- `rotation` — `:rigid` (slope continuity), `:free` (hinge) or a rotational
  spring `kᵣ` (moment per radian, per unit edge length in 3D, divided by ρw,
  as in [`JointRotationalSpring`](@ref)).
- `penalty` — `β` in the penalties `β Dᵨ/h³` (deflection) and `β Dᵨ/h`
  (slope), with `Dᵨ` the bending rigidity of the structure (`EIᵨ` at
  `location`, or the plate's `C[1,1,1,1]`) and `h` its smallest element.
  The mismatch scales like `1/β`.

# Example
```julia
beam  = EulerBernoulliBeam(L = 6.0, mᵨ = 0.9, EIᵨ = 1.0e3, symbol = :η, space_domain_symbol = :Γ_s)
float = RigidBody(mass = 3.7e3, inertia = 4.9e3, x_G = [12.0, 0.0], modes = (:heave, :pitch),
                  space_domain_symbol = :Γ_b)
conn  = RigidElasticConnection(body = float, structure = beam, location = [14.0, 0.0])
# 3D: plate edge x = 14 between y = 0 and y = 4
conn3 = RigidElasticConnection(body = float3, structure = plate,
                               location = ([14.0, 0.0, 0.0], [14.0, 4.0, 0.0]))
```
"""
struct RigidElasticConnection{S<:AbstractHydroelasticStructure,LC} <: PhysicsParameters
    body::RigidBody
    structure::S
    location::LC                # Vector (2D point) or Tuple of two Vectors (3D edge)
    rotation::Union{Symbol,Float64}
    penalty::Float64
    fe::Nothing
end

function RigidElasticConnection(; body::RigidBody, structure::AbstractHydroelasticStructure,
                                location, rotation::Union{Symbol,Real} = :rigid, penalty::Real = 1.0e4)
    name = "RigidElasticConnection"
    D = body.ambient_dim
    structure isa _RIGID_ELASTIC_STRUCTURES || throw(ArgumentError(
        "$name: structure must be an EulerBernoulliBeam, a TensionedEulerBernoulliBeam or a KirchhoffLovePlate, got $(typeof(structure))"))
    if D == 2
        structure isa KirchhoffLovePlate && structure.ambient_dim != 2 &&
            throw(ArgumentError("$name: a 2D body needs a 2D structure"))
        (location isa AbstractVector{<:Real} && length(location) == 2) ||
            throw(ArgumentError("$name: in 2D, location must be a point [x, z]"))
        loc = Vector{Float64}(location)
    else
        (structure isa KirchhoffLovePlate && structure.ambient_dim == 3) ||
            throw(ArgumentError("$name: a 3D body needs a 3D KirchhoffLovePlate"))
        (location isa Tuple && length(location) == 2 && all(p -> length(p) == 3, location)) ||
            throw(ArgumentError("$name: in 3D, location must be an edge segment ([x, y, z], [x, y, z])"))
        loc = (Vector{Float64}(location[1]), Vector{Float64}(location[2]))
        loc[1] == loc[2] && throw(ArgumentError("$name: the edge segment has zero length"))
    end
    rotation isa Real || rotation in (:rigid, :free) ||
        throw(ArgumentError("$name: rotation must be :rigid, :free or a stiffness, got :$rotation"))
    penalty > 0 || throw(ArgumentError("$name: penalty must be positive, got $penalty"))
    structure.space_domain_symbol == body.space_domain_symbol &&
        throw(ArgumentError("$name: the structure and the body must live on different domains"))
    RigidElasticConnection(body, structure, loc, rotation isa Real ? Float64(rotation) : rotation,
                           Float64(penalty), nothing)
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

`x -> TensorValue` `S` (active modes × ambient dimension) with `ξ ⋅ S` the
horizontal gradient of the vertical displacement `e_z ⋅ u`: `(−α, 0)` in 2D,
`(−α_y, α_x, 0)` in 3D.
"""
function slope_shape(b::RigidBody)
    D = b.ambient_dim
    full = D == 2 ? [0.0 0.0; 0.0 0.0; -1.0 0.0] :
        [zeros(3, 3); 0.0 1.0 0.0; -1.0 0.0 0.0; 0.0 0.0 0.0]
    S = full[_mode_indices(b), :]
    St = TensorValue{size(S)...}(Tuple(S))
    x -> St
end

# Bending rigidity (divided by ρw) of the structure at the connection.
_connection_rigidity(s::Union{EulerBernoulliBeam,TensionedEulerBernoulliBeam}, x) =
    s.EIᵨ isa Function ? s.EIᵨ(x) : s.EIᵨ
_connection_rigidity(s::KirchhoffLovePlate, x) = s.C[1, 1, 1, 1]

_connection_point(c::RigidElasticConnection) =
    c.location isa Tuple ? Point(((c.location[1] .+ c.location[2]) ./ 2)...) : Point(c.location...)

"""
    connection_stiffnesses(c::RigidElasticConnection, dom::IntegrationDomains) -> (k_t, k_r)

Penalty (or spring) stiffnesses of the connection, divided by ρw (per unit
edge length in 3D): `k_t = β Dᵨ/h³` and `k_r = β Dᵨ/h` (`:rigid`), `kᵣ`
(spring) or `0` (`:free`).
"""
function connection_stiffnesses(c::RigidElasticConnection, dom::IntegrationDomains)
    _, _, h_key = skeleton_keys(c.structure.space_domain_symbol)
    haskey(dom, h_key) || (h_key = skeleton_keys(:Γη)[3])
    h = dom[h_key]
    Dρ = _connection_rigidity(c.structure, _connection_point(c))
    k_t = c.penalty * Dρ / h^3
    k_r = c.rotation === :rigid ? c.penalty * Dρ / h : c.rotation === :free ? 0.0 : c.rotation
    return k_t, k_r
end

# Integration on the connection: point evaluation (2D) or the edge segment of
# the plate boundary (3D).  Returns f -> DomainContribution.
function _connection_measure(c::RigidElasticConnection{S,<:AbstractVector}, dom::IntegrationDomains) where {S}
    Γs = get_triangulation(_space_measure(dom, c.structure).quad)
    δ = DiracDelta(Γs, [Point(c.location...)])
    f -> δ(f)
end

function _connection_measure(c::RigidElasticConnection{S,<:Tuple}, dom::IntegrationDomains) where {S}
    Γs = get_triangulation(_space_measure(dom, c.structure).quad)
    ∂Γ = Boundary(Γs)
    a, b = c.location
    seg = b .- a
    len = sqrt(sum(abs2, seg))
    tol = 1e-8 * max(1.0, len)
    on_segment(x) = (t = sum((x .- a) .* seg) / len^2;
                     -tol <= t * len <= len + tol && sqrt(sum(abs2, x .- a .- t .* seg)) <= tol)
    idx = findall(xs -> all(x -> on_segment(Tuple(x)), xs), collect(get_cell_coordinates(∂Γ)))
    Λ = Triangulation(∂Γ, idx)
    covered = isempty(idx) ? 0.0 : sum(get_cell_measure(Λ))
    isapprox(covered, len; rtol = 1e-8) || error(
        "RigidElasticConnection: the plate boundary covers $covered of the edge segment of length $len; " *
        "the segment must lie on the boundary of the plate and on mesh faces.")
    dΛ = Measure(Λ, 2 * c.structure.fe.order)
    f -> ∫(f)dΛ
end

function stiffness(c::RigidElasticConnection, dom::IntegrationDomains, x, y)
    b, s = c.body, c.structure
    k_t, k_r = connection_stiffnesses(c, dom)
    on_Λ = _connection_measure(c, dom)
    η, v = x[variable_symbol(s)], y[variable_symbol(s)]
    ξ, ζ = x[variable_symbol(b)], y[variable_symbol(b)]
    U = vertical_shape(b)
    val = on_Λ(k_t * (v - ζ ⋅ U) * (η - ξ ⋅ U))
    iszero(k_r) && return val
    S = slope_shape(b)
    val + on_Λ(k_r * (∇(v) - ζ ⋅ S) ⋅ (∇(η) - ξ ⋅ S))
end
