# ==========================================================================
# Rigid-body connections — springs, dampers and joints between bodies
# ==========================================================================
#
# A connection links body a to body b (or to the fixed ground) at a point.
# The generalized displacement of the body point p is
#
#     q(p) = (u(p), α) = T(p) ξ,     u(p) = ξ_t + α × (p − x_r),
#
# with T(p) = [I  −[p − x_r]×; 0  I] restricted to the active modes (2D:
# T = [1 0 r_z; 0 1 −r_x; 0 0 1]).  The relative motion of the connection is
#
#     d = T_a(p_a) ξ_a − T_b(p_b) ξ_b        (T_b = 0 for the ground).
#
# RigidBodySpring: spring/damper matrices K, B acting on d (translational
# block at the points, rotational block on the relative rotation):
#     stiffness  (T_a ζ_a − T_b ζ_b)ᵀ K d / ρw,  damping analogous with B.
#
# RigidBodyJoint: constraints H d = 0 at one point p (rows of H select the
# constrained components: translations; for :hinge in 3D also the rotations
# about axes orthogonal to `axis`; for :fixed all rotations).  With
# C_a = H T_a(p), C_b = H T_b(p):
#     :multiplier  μ·(C_a ξ_a − C_b ξ_b) + (C_a ζ_a − C_b ζ_b)·λ
#                  (λ a ConstantFESpace unknown, the reaction / ρw)
#     :penalty     β (C_a ζ_a − C_b ζ_b)·(C_a ξ_a − C_b ξ_b) / ρw
#
# Both entities have no field of their own (apart from λ) and read the body
# fields directly, like `PlateConnection`.  Constant blocks are assembled as
# ∫ ζ·(A ξ) / |Γ_a| dΓ_a on the wetted surface of body a.

# ── Point operator ──────────────────────────────────────────

"""
    point_motion_matrix(b::RigidBody, p) -> Matrix{Float64}

Matrix `T` (full modes × active modes) with `T ξ = (u(p), α)`: the
displacement of the body point `p` followed by the rotation (`α` = pitch in
2D, `(α_x, α_y, α_z)` in 3D).
"""
function point_motion_matrix(b::RigidBody, p::AbstractVector)
    length(p) == b.ambient_dim ||
        throw(ArgumentError("point_motion_matrix: point has length $(length(p)), body is $(b.ambient_dim)D"))
    r = p .- b.x_ref
    T = b.ambient_dim == 2 ?
        [1.0 0.0 r[2]; 0.0 1.0 -r[1]; 0.0 0.0 1.0] :
        [_identity3() -_cross_matrix(r); zeros(3, 3) _identity3()]
    return T[:, _mode_indices(b)]
end

const _GROUND = :ground

_is_ground(b) = b === _GROUND

_check_ground(b, name) = (b isa RigidBody || _is_ground(b)) ||
    throw(ArgumentError("$name: body_b must be a RigidBody or :ground, got $b"))

# Translational (D×D) or rotational block from a scalar (optionally along a
# direction) or a matrix.
function _connection_block(K, n::Int, direction, name)
    if K isa Real
        isnothing(direction) && return Float64(K) * [i == j ? 1.0 : 0.0 for i in 1:n, j in 1:n]
        length(direction) == n ||
            throw(ArgumentError("$name: direction must have length $n, got $(length(direction))"))
        e = Vector{Float64}(direction) / sqrt(sum(abs2, direction))
        return Float64(K) * (e * e')
    end
    size(K) == (n, n) || throw(ArgumentError("$name: expected a scalar or a $n×$n matrix, got $(size(K))"))
    return Matrix{Float64}(K)
end

_block_diag(A, B) = [A zeros(size(A, 1), size(B, 2)); zeros(size(B, 1), size(A, 2)) B]

_num_rotations(D) = D == 2 ? 1 : 3

# ∫ ζ·(A ξ) / |Γ| dΓ for constant unknowns ζ (size m) and ξ (size n).
function _constant_block(dΓ, area, A::AbstractMatrix, ζ, ξ)
    m, n = size(A)
    At = TensorValue{m,n}(Tuple(Float64.(A)))
    ∫(ζ ⋅ (At ⋅ ξ) / area)dΓ
end

# (T_a ζ_a − T_b ζ_b)ᵀ K (T_a ξ_a − T_b ξ_b) / ρw, integrated on Γ_a.
function _relative_quadratic_form(dom, a::RigidBody, Ta, b, Tb, K, x, y)
    dΓ = _space_measure(dom, a)
    area = sum(∫(1.0)dΓ)
    ξa, ζa = x[variable_symbol(a)], y[variable_symbol(a)]
    val = _constant_block(dΓ, area, Ta' * K * Ta / a.ρw, ζa, ξa)
    _is_ground(b) && return val
    ξb, ζb = x[variable_symbol(b)], y[variable_symbol(b)]
    val = val - _constant_block(dΓ, area, Ta' * K * Tb / a.ρw, ζa, ξb)
    val = val - _constant_block(dΓ, area, Tb' * K * Ta / a.ρw, ζb, ξa)
    val + _constant_block(dΓ, area, Tb' * K * Tb / a.ρw, ζb, ξb)
end

function _check_pair(name, a::RigidBody, b)
    _is_ground(b) && return nothing
    variable_symbol(a) == variable_symbol(b) &&
        throw(ArgumentError("$name: body_a and body_b must be different bodies (same symbol :$(variable_symbol(a)))"))
    a.ambient_dim == b.ambient_dim ||
        throw(ArgumentError("$name: bodies of different dimensions ($(a.ambient_dim)D, $(b.ambient_dim)D)"))
    a.ρw == b.ρw || throw(ArgumentError("$name: bodies with different ρw ($(a.ρw), $(b.ρw))"))
    return nothing
end

# ==========================================================================
# RigidBodySpring
# ==========================================================================

"""
    RigidBodySpring(; body_a, body_b = :ground, p_a, p_b = p_a,
                    K = 0.0, B = 0.0, direction = nothing,
                    K_rot = 0.0, B_rot = 0.0)

Linear spring and damper between the point `p_a` of `body_a` and the point
`p_b` of `body_b` (another [`RigidBody`](@ref) or `:ground`, a fixed point).
Acts on the relative motion `d = T_a(p_a) ξ_a − T_b(p_b) ξ_b` (see
[`point_motion_matrix`](@ref)): moorings, power take-offs, inter-body
springs.  The entity has no field of its own; its forms are divided by `ρw`
like the bodies'.

Dimensional inputs (per unit width in 2D):
- `K`, `B` — translational stiffness (N/m) and damping (N s/m): a scalar
  (isotropic, or along `direction` if given) or a D×D matrix.
- `K_rot`, `B_rot` — rotational stiffness (N m/rad) and damping on the
  relative rotation: a scalar in 2D (pitch), a scalar or 3×3 matrix in 3D.

At least one of them must be non-zero.

# Example
```julia
pto = RigidBodySpring(body_a = float, body_b = spar, p_a = [0.0, 0.0],
                      B = 1.0e5, direction = [0.0, 1.0])     # heave PTO
mooring = RigidBodySpring(body_a = float, p_a = [-5.0, 0.0], K = 2.0e3,
                          direction = [1.0, 0.0])
```
"""
struct RigidBodySpring{BB} <: PhysicsParameters
    body_a::RigidBody
    body_b::BB                  # RigidBody or :ground
    p_a::Vector{Float64}
    p_b::Vector{Float64}
    K::Matrix{Float64}          # full: blockdiag(K, K_rot)
    B::Matrix{Float64}          # full: blockdiag(B, B_rot)
    fe::Nothing
end

function RigidBodySpring(; body_a::RigidBody, body_b = _GROUND,
                         p_a::AbstractVector{<:Real}, p_b::AbstractVector{<:Real} = p_a,
                         K = 0.0, B = 0.0, direction = nothing, K_rot = 0.0, B_rot = 0.0)
    name = "RigidBodySpring"
    _check_ground(body_b, name)
    _check_pair(name, body_a, body_b)
    D = body_a.ambient_dim
    (length(p_a) == D && length(p_b) == D) ||
        throw(ArgumentError("$name: p_a and p_b must have length $D"))
    nr = _num_rotations(D)
    Kf = _block_diag(_connection_block(K, D, direction, name), _connection_block(K_rot, nr, nothing, name))
    Bf = _block_diag(_connection_block(B, D, direction, name), _connection_block(B_rot, nr, nothing, name))
    (iszero(Kf) && iszero(Bf)) && throw(ArgumentError("$name: K, B, K_rot and B_rot are all zero"))
    RigidBodySpring(body_a, body_b, Vector{Float64}(p_a), Vector{Float64}(p_b), Kf, Bf, nothing)
end

_body_label(b) = _is_ground(b) ? "ground" : ":$(variable_symbol(b))"

function print_parameters(s::RigidBodySpring)
    @printf("\n[MSG] Rigid-body spring :%s ↔ %s\n", variable_symbol(s.body_a), _body_label(s.body_b))
    println("[VAL] p_a = ", s.p_a, ", p_b = ", s.p_b)
    println("[VAL] K = ", s.K, ", B = ", s.B)
end

variable_symbol(::RigidBodySpring) = nothing
variable_symbols(::RigidBodySpring) = ()
field_fe_configs(::RigidBodySpring) = ()
ambient_dimension(s::RigidBodySpring) = s.body_a.ambient_dim
has_mass_form(::RigidBodySpring) = false
has_damping_form(s::RigidBodySpring) = !iszero(s.B)
has_stiffness_form(s::RigidBodySpring) = !iszero(s.K)
has_rhs_form(::RigidBodySpring) = false

_spring_operators(s::RigidBodySpring) =
    (point_motion_matrix(s.body_a, s.p_a),
     _is_ground(s.body_b) ? nothing : point_motion_matrix(s.body_b, s.p_b))

function stiffness(s::RigidBodySpring, dom::IntegrationDomains, x, y)
    Ta, Tb = _spring_operators(s)
    _relative_quadratic_form(dom, s.body_a, Ta, s.body_b, Tb, s.K, x, y)
end

function damping(s::RigidBodySpring, dom::IntegrationDomains, x_t, y)
    Ta, Tb = _spring_operators(s)
    _relative_quadratic_form(dom, s.body_a, Ta, s.body_b, Tb, s.B, x_t, y)
end

# ==========================================================================
# RigidBodyJoint
# ==========================================================================

"""
    RigidBodyJoint(; body_a, body_b = :ground, point, kind = :hinge,
                   axis = nothing, method = :multiplier, penalty = nothing,
                   symbol = :λ)

Joint between `body_a` and `body_b` (another [`RigidBody`](@ref) or
`:ground`) at `point`: the constraints `H (T_a ξ_a − T_b ξ_b) = 0` on the
relative motion of the joint point (see [`point_motion_matrix`](@ref)).

- `kind = :hinge` — 2D: both translations (rotation free); 3D: translations
  and the rotations about the two axes orthogonal to `axis`.
- `kind = :ball` (3D only) — translations.
- `kind = :fixed` — translations and all rotations.

Constraint rows that no active mode of either body can violate (e.g. surge
when neither body has a surge DOF) are dropped; see [`constraint_matrix`](@ref).

- `method = :multiplier` (frequency domain only) — exact; adds the unknown
  `symbol` (one component per constraint), from which
  `joint_reaction(result, joint)` gives the reaction force.
- `method = :penalty` — `penalty` (dimensional, N/m per unit width in 2D,
  applied to every constraint row) times the squared constraint violation;
  the violation scales like `1/penalty`.  No extra unknown; usable in the
  time domain.

# Example
```julia
hinge = RigidBodyJoint(body_a = b1, body_b = b2, point = [20.0, 0.0])
flap  = RigidBodyJoint(body_a = owsc, point = [10.0, -8.0])   # hinged to the seabed
```
"""
struct RigidBodyJoint{BB} <: PhysicsParameters
    body_a::RigidBody
    body_b::BB                  # RigidBody or :ground
    point::Vector{Float64}
    kind::Symbol
    H::Matrix{Float64}          # active constraint rows × full modes
    method::Symbol
    penalty::Float64
    symbol::Symbol
    fe::Nothing
end

function _joint_selector(kind::Symbol, D::Int, axis)
    nf = D == 2 ? 3 : 6
    Id = [i == j ? 1.0 : 0.0 for i in 1:nf, j in 1:nf]
    kind === :fixed && return Id
    if D == 2
        kind === :hinge && return Id[1:2, :]
        throw(ArgumentError("RigidBodyJoint: kind must be :hinge or :fixed in 2D, got :$kind"))
    end
    kind === :ball && return Id[1:3, :]
    kind === :hinge || throw(ArgumentError("RigidBodyJoint: kind must be :hinge, :ball or :fixed, got :$kind"))
    (isnothing(axis) || length(axis) != 3 || iszero(axis)) &&
        throw(ArgumentError("RigidBodyJoint: a 3D :hinge needs a non-zero `axis` of length 3"))
    e = Vector{Float64}(axis) / sqrt(sum(abs2, axis))
    t = abs(e[1]) < 0.9 ? [1.0, 0.0, 0.0] : [0.0, 1.0, 0.0]
    e1 = t - (t' * e) * e
    e1 /= sqrt(sum(abs2, e1))
    e2 = _cross_matrix(e) * e1
    return [Id[1:3, :]; zeros(2, 3) [e1'; e2']]
end

function RigidBodyJoint(; body_a::RigidBody, body_b = _GROUND, point::AbstractVector{<:Real},
                        kind::Symbol = :hinge, axis = nothing, method::Symbol = :multiplier,
                        penalty::Union{Nothing,Real} = nothing, symbol::Symbol = :λ)
    name = "RigidBodyJoint"
    _check_ground(body_b, name)
    _check_pair(name, body_a, body_b)
    D = body_a.ambient_dim
    length(point) == D || throw(ArgumentError("$name: point must have length $D"))
    method in (:multiplier, :penalty) ||
        throw(ArgumentError("$name: method must be :multiplier or :penalty, got :$method"))
    method === :penalty && (isnothing(penalty) || penalty <= 0) &&
        throw(ArgumentError("$name: method = :penalty needs a positive `penalty`"))
    H = _joint_selector(kind, D, axis)
    # Drop rows that no active mode can violate (they would make λ singular).
    C = H * point_motion_matrix(body_a, point)
    _is_ground(body_b) || (C = [C H * point_motion_matrix(body_b, point)])
    keep = [any(abs.(C[i, :]) .> 1e-12 * max(1.0, maximum(abs, C))) for i in axes(C, 1)]
    any(keep) || throw(ArgumentError("$name: the active modes of the bodies cannot violate any constraint"))
    RigidBodyJoint(body_a, body_b, Vector{Float64}(point), kind, H[keep, :], method,
                   isnothing(penalty) ? 0.0 : Float64(penalty), symbol, nothing)
end

"""
    constraint_matrix(j::RigidBodyJoint) -> Matrix{Float64}

Rows `H` of the active constraints on the relative joint motion
`(u, α)` (full modes): `H (T_a ξ_a − T_b ξ_b) = 0`.  `joint_reaction`
returns the reaction in these components.
"""
constraint_matrix(j::RigidBodyJoint) = j.H

"""
    num_constraints(j::RigidBodyJoint) -> Int

Number of active constraints (the size of the multiplier unknown).
"""
num_constraints(j::RigidBodyJoint) = size(j.H, 1)

function print_parameters(j::RigidBodyJoint)
    @printf("\n[MSG] Rigid-body joint (%s, %s) :%s ↔ %s\n", j.kind, j.method,
            variable_symbol(j.body_a), _body_label(j.body_b))
    println("[VAL] point = ", j.point, ", constraints = ", num_constraints(j))
end

# Only the multiplier unknown, which `build_entity_spaces` builds itself;
# `variable_symbol` stays `nothing` (no field on a triangulation).
variable_symbol(::RigidBodyJoint) = nothing
variable_symbols(j::RigidBodyJoint) = j.method === :multiplier ? (j.symbol,) : ()
field_fe_configs(::RigidBodyJoint) = ()
ambient_dimension(j::RigidBodyJoint) = j.body_a.ambient_dim
has_mass_form(::RigidBodyJoint) = false
has_damping_form(::RigidBodyJoint) = false
has_stiffness_form(::RigidBodyJoint) = true
has_rhs_form(::RigidBodyJoint) = false

_joint_operators(j::RigidBodyJoint) =
    (j.H * point_motion_matrix(j.body_a, j.point),
     _is_ground(j.body_b) ? nothing : j.H * point_motion_matrix(j.body_b, j.point))

function stiffness(j::RigidBodyJoint, dom::IntegrationDomains, x, y)
    Ca, Cb = _joint_operators(j)
    a, b = j.body_a, j.body_b
    if j.method === :penalty
        nc = num_constraints(j)
        βI = j.penalty * [i == k ? 1.0 : 0.0 for i in 1:nc, k in 1:nc]
        return _relative_quadratic_form(dom, a, Ca, b, Cb, βI, x, y)
    end
    dΓ = _space_measure(dom, a)
    area = sum(∫(1.0)dΓ)
    λ, μ = x[j.symbol], y[j.symbol]
    ξa, ζa = x[variable_symbol(a)], y[variable_symbol(a)]
    val = _constant_block(dΓ, area, Ca, μ, ξa) + _constant_block(dΓ, area, Matrix(Ca'), ζa, λ)
    _is_ground(b) && return val
    ξb, ζb = x[variable_symbol(b)], y[variable_symbol(b)]
    val - _constant_block(dΓ, area, Cb, μ, ξb) - _constant_block(dΓ, area, Matrix(Cb'), ζb, λ)
end
