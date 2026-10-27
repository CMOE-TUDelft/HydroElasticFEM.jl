"""
     module Physics

Unified type hierarchy for all physical entities in HydroElasticFEM.

Each physics entity is a subtype of `PhysicsParameters` and may define any 
subset of `mass`, `damping`, `stiffness`, and `rhs` methods that access FE 
fields by symbol (e.g. `x[:ϕ]`, `x[:η_m]`) via a `FieldMap` wrapper provided 
by `FEOperators`.

Generic composed forms (`weakform`, `residual`, `jacobian`, ...)
are defined at module level and dispatch to the linear forms.

The following functions have to be implemented for every concrete subtype of `PhysicsParameters`:
- `print_parameters(params::PhysicsParameters)`
- `variable_symbol(s::PhysicsParameters) -> Symbol`

For multi-field entities, the following should be overridden:
- `variable_symbols(s::PhysicsParameters) -> Tuple{Vararg{Symbol}}`
- `field_fe_configs(s::PhysicsParameters) -> Tuple{Vararg{FESpaceConfig}}`
"""
module Physics

using Parameters
using Printf
using Gridap
using WaveSpec
using ..Geometry
using ..ParameterHandler
import ..AssemblyContexts as AC

# -----────────────────────────────────────────────────────────
# Helper functions
# ─────────────────────────────────────────────────────────

include("Helpers.jl")

# ─────────────────────────────────────────────────────────────
# Abstract base
# ─────────────────────────────────────────────────────────────

"""
    abstract type PhysicsParameters

Abstract base type for all physics parameter structures.
"""
abstract type PhysicsParameters end

"""
    abstract type Structure <:PhysicsParameters

Abstract base type for structure physics entities (beams, plates, membranes).
"""
abstract type Structure <:PhysicsParameters end

"""
    print_parameters(params::PhysicsParameters)

Print the parameters of a concrete `PhysicsParameters` subtype.
Must be implemented for every concrete subtype.
"""
function print_parameters(params::PhysicsParameters)
    error("print_parameters not implemented for $(typeof(params))")
end

"""
    variable_symbol(s::PhysicsParameters) -> Symbol

Return the field symbol for the primary variable of entity `s`.
Must be implemented for every concrete subtype.
"""
function variable_symbol(s::PhysicsParameters)
    error("variable_symbol not implemented for $(typeof(s))")
end

"""
    variable_symbols(s::PhysicsParameters) -> Tuple{Vararg{Symbol}}

Return all field symbols for entity `s`.
Default: wraps `variable_symbol(s)` in a single-element tuple.
Override for multi-field entities.
"""
variable_symbols(s::PhysicsParameters) = (variable_symbol(s),)

"""
    field_fe_configs(s::PhysicsParameters) -> Tuple{Vararg{FESpaceConfig}}

Return the `FESpaceConfig` for each field of entity `s`.
Default: single-element tuple from `s.fe`.
Override for multi-field entities that do not store a single `.fe` field.
"""
field_fe_configs(s::PhysicsParameters) = (s.fe,)

# ─────────────────────────────────────────────────────────────
# Abstract weak form interface
# ─────────────────────────────────────────────────────────────

"""
    mass(s, dom, x_tt, y)
    mass(s, ctx::AbstractAssemblyContext, x_tt, y)

Assemble the mass bilinear form for physics entity `s`.

Must be implemented by every concrete subtype for which `has_mass_form(s)` returns
`true`.  The assembled form contributes to the coefficient of the second time
derivative in the equation of motion: `M * ẍ`.

# Arguments
- `s::PhysicsParameters`: physics entity providing the material parameters
- `dom::IntegrationDomains` (or `ctx::AbstractAssemblyContext`): integration measures
- `x_tt`: second time-derivative of the trial-field `FieldMap`
- `y`: test-field `FieldMap`

# Returns
- `Gridap.FESpaces.DomainContribution`: assembled bilinear form contribution
"""
function mass(s::PhysicsParameters, dom, x_tt, y)
    error("mass not implemented for $(typeof(s))")
end

"""
    damping(s, dom, x_t, y)
    damping(s, ctx::AbstractAssemblyContext, x_t, y)

Assemble the damping bilinear form for physics entity `s` (or entity pair `a`, `b`).

Must be implemented by every concrete subtype for which `has_damping_form(s)` returns
`true`.  The assembled form contributes to the coefficient of the first time
derivative in the equation of motion: `C * ẋ`.

# Arguments
- `s::PhysicsParameters`: physics entity providing the material parameters
- `dom::IntegrationDomains` (or `ctx::AbstractAssemblyContext`): integration measures
- `x_t`: first time-derivative of the trial-field `FieldMap`
- `y`: test-field `FieldMap`

# Returns
- `Gridap.FESpaces.DomainContribution`: assembled bilinear form contribution
"""
function damping(s::PhysicsParameters, dom, x_t, y)
    error("damping not implemented for $(typeof(s))")
end

"""
    stiffness(s, dom, x, y)
    stiffness(s, ctx::AbstractAssemblyContext, x, y)

Assemble the stiffness bilinear form for physics entity `s` (or entity pair `a`, `b`).

Must be implemented by every concrete subtype for which `has_stiffness_form(s)` returns
`true`.  The assembled form contributes to the static restoring term: `K * x`.

# Arguments
- `s::PhysicsParameters`: physics entity providing the material parameters
- `dom::IntegrationDomains` (or `ctx::AbstractAssemblyContext`): integration measures
- `x`: trial-field `FieldMap`
- `y`: test-field `FieldMap`

# Returns
- `Gridap.FESpaces.DomainContribution`: assembled bilinear form contribution
"""
function stiffness(s::PhysicsParameters, dom, x, y)
    error("stiffness not implemented for $(typeof(s))")
end

"""
    rhs(s, dom, f, y)
    rhs(s, ctx::AbstractAssemblyContext, f, y)

Assemble the right-hand side (linear) form for physics entity `s` (or entity pair `a`, `b`).

Must be implemented by every concrete subtype for which `has_rhs_form(s)` returns
`true`.  The assembled form contributes to the load vector: `F`.

# Arguments
- `s::PhysicsParameters`: physics entity providing the material parameters
- `dom::IntegrationDomains` (or `ctx::AbstractAssemblyContext`): integration measures
- `f`: forcing-field `FieldMap`
- `y`: test-field `FieldMap`

# Returns
- `Gridap.FESpaces.DomainContribution`: assembled linear form contribution
"""
function rhs(s::PhysicsParameters, dom, f, y)
    error("rhs not implemented for $(typeof(s))")
end

mass(s::PhysicsParameters, ctx::AC.AbstractAssemblyContext, x_tt, y) =
    mass(s, AC.domains(ctx), x_tt, y)
damping(s::PhysicsParameters, ctx::AC.AbstractAssemblyContext, x_t, y) =
    damping(s, AC.domains(ctx), x_t, y)
stiffness(s::PhysicsParameters, ctx::AC.AbstractAssemblyContext, x, y) =
    stiffness(s, AC.domains(ctx), x, y)
rhs(s::PhysicsParameters, ctx::AC.AbstractAssemblyContext, f, y) =
    rhs(s, AC.domains(ctx), f, y)

mass(a::PhysicsParameters, b::PhysicsParameters, ctx::AC.AbstractAssemblyContext, x_tt, y) =
    mass(a, b, AC.domains(ctx), x_tt, y)
damping(a::PhysicsParameters, b::PhysicsParameters, ctx::AC.AbstractAssemblyContext, x_t, y) =
    damping(a, b, AC.domains(ctx), x_t, y)
stiffness(a::PhysicsParameters, b::PhysicsParameters, ctx::AC.AbstractAssemblyContext, x, y) =
    stiffness(a, b, AC.domains(ctx), x, y)
rhs(a::PhysicsParameters, b::PhysicsParameters, ctx::AC.AbstractAssemblyContext, f, y) =
    rhs(a, b, AC.domains(ctx), f, y)

# Optional form-presence traits.
# Single-entity forms default to present for backward compatibility.
"""
    has_mass_form(s::PhysicsParameters)
    has_mass_form(a, b)

Return whether mass-form contributions are active for the given entity or
entity pair. Single-entity forms default to `true`; coupling forms default
to `false` unless specialized.
"""
has_mass_form(::PhysicsParameters) = true
"""
    has_damping_form(s::PhysicsParameters)
    has_damping_form(a, b)

Return whether damping-form contributions are active for the given entity or
entity pair. Single-entity forms default to `true`; coupling forms default
to `false` unless specialized.
"""
has_damping_form(::PhysicsParameters) = true
"""
    has_stiffness_form(s::PhysicsParameters)
    has_stiffness_form(a, b)

Return whether stiffness-form contributions are active for the given entity or
entity pair. Single-entity forms default to `true`; coupling forms default
to `false` unless specialized.
"""
has_stiffness_form(::PhysicsParameters) = true
"""
    has_rhs_form(s::PhysicsParameters)
    has_rhs_form(a, b)

Return whether right-hand-side contributions are active for the given entity or
entity pair. Single-entity forms default to `true`; coupling forms default
to `false` unless specialized.
"""
has_rhs_form(::PhysicsParameters) = true

# Two-entity coupling forms default to absent unless enabled.
has_mass_form(a::PhysicsParameters, b::PhysicsParameters) = false
has_damping_form(a::PhysicsParameters, b::PhysicsParameters) = false
has_stiffness_form(a::PhysicsParameters, b::PhysicsParameters) = false
has_rhs_form(a::PhysicsParameters, b::PhysicsParameters) = false

"""
    active_forms(ctx::AC.AbstractAssemblyContext, s::PhysicsParameters)
    active_forms(ctx::AC.AbstractAssemblyContext, a::PhysicsParameters, b::PhysicsParameters)

Return a named tuple with active form flags for `mass`, `damping`,
`stiffness`, and `rhs` in the provided assembly context.
"""
active_forms(::AC.AbstractAssemblyContext, s::PhysicsParameters) = (
    mass=has_mass_form(s),
    damping=has_damping_form(s),
    stiffness=has_stiffness_form(s),
    rhs=has_rhs_form(s),
)

active_forms(::AC.AbstractAssemblyContext, a::PhysicsParameters, b::PhysicsParameters) = (
    mass=has_mass_form(a, b),
    damping=has_damping_form(a, b),
    stiffness=has_stiffness_form(a, b),
    rhs=has_rhs_form(a, b),
)

# Accumulate form contributions, skipping `nothing` values (inactive forms).
function _sum_present(terms...)
    val = nothing
    for t in terms
        if !isnothing(t)
            val = isnothing(val) ? t : (val + t)
        end
    end
    return val
end

# Guard that raises an error when no form contributed anything (likely a missing implementation).
_require_nonempty(val, kind, obj) =
    isnothing(val) ? error("$kind has no active contributions for $(typeof(obj))") : val


# ─────────────────────────────────────────────────────────────
# Structural entities
# ─────────────────────────────────────────────────────────────

# Shared hydroelastic-structure abstraction (mass/hydrostatic-stiffness/rhs,
# and stiffness-proportional Rayleigh damping, held in common). Must be
# included before any Structure that subtypes it.
include("Structures/StructuralDampingZone.jl")
include("Structures/AbstractHydroelasticStructure.jl")

# Entity files (struct definition + single-variable weak forms)
include("Fluid/PotentialFlow.jl")
include("Fluid/IncidentSea.jl")
include("Fluid/FreeSurface.jl")
include("Structures/Membrane.jl")
include("Structures/EulerBernoulliBeam.jl")
include("Structures/KirchhoffLovePlate.jl")
include("Structures/PlateConnection.jl")
include("Structures/Resonator.jl")
include("Structures/TimoshenkoBeam.jl")

# TensionedEulerBernoulliBeam combines Membrane's tension operator with
# EulerBernoulliBeam's bending operator (via the shared
# `_eb_bending_stiffness_operator` / `_joint_stiffness_form` helpers defined
# in EulerBernoulliBeam.jl), so it must be included after both.
include("Structures/TensionedEulerBernoulliBeam.jl")

# Rigid bodies (global-DOF entities, not `Structure`s)
include("Bodies/RigidBody.jl")
include("Bodies/RigidBodyConnections.jl")
include("Bodies/RigidElasticConnection.jl")

# Coupling weak forms (cross-terms between pairs of entities)
include("CouplingTerms.jl")

# ─────────────────────────────────────────────────────────────
# Frequency-domain weakform: derived from linear forms
# ─────────────────────────────────────────────────────────────

"""
    weakform(s, dom, ω, x, y)

Frequency-domain bilinear form composed from the linear `mass`,
`damping`, and `stiffness` weak forms via the substitution
`∂ₜₜ → -ω²`, `∂ₜ → -iω`:

    weakform = -ω² mass + (-iω) damping + stiffness
"""
weakform(s, ctx::AC.FrequencyAssemblyContext, x, y) =
    _require_nonempty(
        _sum_present(
            active_forms(ctx, s).mass ? (-AC.frequency(ctx)^2) * mass(s, ctx, x, y) : nothing,
            active_forms(ctx, s).damping ? (-im * AC.frequency(ctx)) * damping(s, ctx, x, y) : nothing,
            active_forms(ctx, s).stiffness ? complex(1.0) * stiffness(s, ctx, x, y) : nothing,
        ),
        "weakform", s
    )

# Two-entity coupling variant
weakform(a, b, ctx::AC.FrequencyAssemblyContext, x, y) =
    _require_nonempty(
        _sum_present(
            active_forms(ctx, a, b).mass ? (-AC.frequency(ctx)^2) * mass(a, b, ctx, x, y) : nothing,
            active_forms(ctx, a, b).damping ? (-im * AC.frequency(ctx)) * damping(a, b, ctx, x, y) : nothing,
            active_forms(ctx, a, b).stiffness ? complex(1.0) * stiffness(a, b, ctx, x, y) : nothing,
        ),
        "weakform", (a, b)
    )

# Backward-compat bridge: build a FrequencyAssemblyContext from bare dom + ω,
# deriving αh from the FreeSurface stabilisation parameter when applicable.
function _compat_frequency_context(obj, dom::IntegrationDomains, ω)
    αₕ = nothing
    if obj isa FreeSurface
        αₕ = -im * ω / obj.g * (1.0 - obj.βₕ) / obj.βₕ
    elseif obj isa Tuple && length(obj) == 2 && obj[2] isa FreeSurface
        fs = obj[2]
        αₕ = -im * ω / fs.g * (1.0 - fs.βₕ) / fs.βₕ
    end
    return AC.FrequencyAssemblyContext(dom, ω, αₕ)
end

weakform(s, dom::IntegrationDomains, ω, x, y) = weakform(s, _compat_frequency_context(s, dom, ω), x, y)
weakform(a, b, dom::IntegrationDomains, ω, x, y) = weakform(a, b, _compat_frequency_context((a, b), dom, ω), x, y)

# ─────────────────────────────────────────────────────────────
# Nonlinear weak forms: residual, jacobian, jacobian_t, jacobian_tt
# ─────────────────────────────────────────────────────────────

"""
    residual(s, dom, x, x_t, x_tt, f, y)

Nonlinear residual: `mass(x_tt, y) + damping(x_t, y) + stiffness(x, y) - rhs(f, y)`.
"""
residual(s, ctx::AC.AbstractAssemblyContext, x, x_t, x_tt, f, y) =
    _require_nonempty(
        _sum_present(
            active_forms(ctx, s).mass ? mass(s, ctx, x_tt, y) : nothing,
            active_forms(ctx, s).damping ? damping(s, ctx, x_t, y) : nothing,
            active_forms(ctx, s).stiffness ? stiffness(s, ctx, x, y) : nothing,
            active_forms(ctx, s).rhs ? (-rhs(s, ctx, f, y)) : nothing,
        ),
        "residual", s
    )

# Two-entity coupling variant
residual(a, b, ctx::AC.AbstractAssemblyContext, x, x_t, x_tt, f, y) =
    _require_nonempty(
        _sum_present(
            active_forms(ctx, a, b).mass ? mass(a, b, ctx, x_tt, y) : nothing,
            active_forms(ctx, a, b).damping ? damping(a, b, ctx, x_t, y) : nothing,
            active_forms(ctx, a, b).stiffness ? stiffness(a, b, ctx, x, y) : nothing,
            active_forms(ctx, a, b).rhs ? (-rhs(a, b, ctx, f, y)) : nothing,
        ),
        "residual", (a, b)
    )

residual(s, dom::IntegrationDomains, x, x_t, x_tt, f, y) =
    residual(s, AC.TimeAssemblyContext(dom, 0.0, nothing), x, x_t, x_tt, f, y)
residual(a, b, dom::IntegrationDomains, x, x_t, x_tt, f, y) =
    residual(a, b, AC.TimeAssemblyContext(dom, 0.0, nothing), x, x_t, x_tt, f, y)

"""
    jacobian(s, dom, dx, x_t, x_tt, y)

Jacobian w.r.t. displacement: `∂R/∂x · dx = stiffness(dx, y)`.
"""
jacobian(s, ctx::AC.AbstractAssemblyContext, dx, x_t, x_tt, y) =
    _require_nonempty(
        active_forms(ctx, s).stiffness ? stiffness(s, ctx, dx, y) : nothing,
        "jacobian", s
    )

# Two-entity coupling variant
jacobian(a, b, ctx::AC.AbstractAssemblyContext, dx, x_t, x_tt, y) =
    _require_nonempty(
        active_forms(ctx, a, b).stiffness ? stiffness(a, b, ctx, dx, y) : nothing,
        "jacobian", (a, b)
    )

jacobian(s, dom::IntegrationDomains, dx, x_t, x_tt, y) =
    jacobian(s, AC.TimeAssemblyContext(dom, 0.0, nothing), dx, x_t, x_tt, y)
jacobian(a, b, dom::IntegrationDomains, dx, x_t, x_tt, y) =
    jacobian(a, b, AC.TimeAssemblyContext(dom, 0.0, nothing), dx, x_t, x_tt, y)

"""
    jacobian_t(s, dom, x, dx_t, x_tt, y)

Jacobian w.r.t. velocity: `∂R/∂x_t · dx_t = damping(dx_t, y)`.
"""
jacobian_t(s, ctx::AC.AbstractAssemblyContext, x, dx_t, x_tt, y) =
    _require_nonempty(
        active_forms(ctx, s).damping ? damping(s, ctx, dx_t, y) : nothing,
        "jacobian_t", s
    )

# Two-entity coupling variant
jacobian_t(a, b, ctx::AC.AbstractAssemblyContext, x, dx_t, x_tt, y) =
    _require_nonempty(
        active_forms(ctx, a, b).damping ? damping(a, b, ctx, dx_t, y) : nothing,
        "jacobian_t", (a, b)
    )

jacobian_t(s, dom::IntegrationDomains, x, dx_t, x_tt, y) =
    jacobian_t(s, AC.TimeAssemblyContext(dom, 0.0, nothing), x, dx_t, x_tt, y)
jacobian_t(a, b, dom::IntegrationDomains, x, dx_t, x_tt, y) =
    jacobian_t(a, b, AC.TimeAssemblyContext(dom, 0.0, nothing), x, dx_t, x_tt, y)

"""
    jacobian_tt(s, dom, x, x_t, dx_tt, y)

Jacobian w.r.t. acceleration: `∂R/∂x_tt · dx_tt = mass(dx_tt, y)`.
"""
jacobian_tt(s, ctx::AC.AbstractAssemblyContext, x, x_t, dx_tt, y) =
    _require_nonempty(
        active_forms(ctx, s).mass ? mass(s, ctx, dx_tt, y) : nothing,
        "jacobian_tt", s
    )

# Two-entity coupling variant
jacobian_tt(a, b, ctx::AC.AbstractAssemblyContext, x, x_t, dx_tt, y) =
    _require_nonempty(
        active_forms(ctx, a, b).mass ? mass(a, b, ctx, dx_tt, y) : nothing,
        "jacobian_tt", (a, b)
    )

jacobian_tt(s, dom::IntegrationDomains, x, x_t, dx_tt, y) =
    jacobian_tt(s, AC.TimeAssemblyContext(dom, 0.0, nothing), x, x_t, dx_tt, y)
jacobian_tt(a, b, dom::IntegrationDomains, x, x_t, dx_tt, y) =
    jacobian_tt(a, b, AC.TimeAssemblyContext(dom, 0.0, nothing), x, x_t, dx_tt, y)

# ─────────────────────────────────────────────────────────────
# Exports
# ─────────────────────────────────────────────────────────────

export PhysicsParameters, print_parameters, variable_symbol
export variable_symbols, field_fe_configs
export mass, damping, stiffness, rhs
export has_mass_form, has_damping_form, has_stiffness_form, has_rhs_form
export active_forms
export weakform, residual, jacobian, jacobian_t, jacobian_tt
# Shared AbstractHydroelasticStructure interface (Membrane, EulerBernoulliBeam,
# and TensionedEulerBernoulliBeam all implement mass_density/damping_parameter/
# stiffness_operator instead of mass/damping/stiffness/rhs directly).
export mass_density, damping_parameter, gravitational_acceleration
export stiffness_operator, extra_stiffness_form
export StructuralDampingZone, ramp_profile, damping_zones
export PotentialFlow, FreeSurface, Membrane
export JointRotationalSpring, EulerBernoulliBeam, Resonator
export attached_resonators
export TensionedEulerBernoulliBeam
export KirchhoffLovePlate
export PlateConnection
export TimoshenkoBeam
export AbstractRigidBody, RigidBody, rigid_body_modes, num_modes
export rigid_body_mass_matrix, rigid_body_displacement
export generalized_normal, vertical_shape
export restoring_matrix, hydrostatic_matrix, PrescribedRigidMotion
export RigidBodySpring, RigidBodyJoint, point_motion_matrix
export constraint_matrix, num_constraints
export RigidElasticConnection, slope_shape, connection_stiffnesses
export build_kl_tensor, build_KL_tensor, check_major_symmetry
export equivalent_beam_rigidity
export AbstractPotentialFlowBC, RadiationBC, PrescribedInletPotentialBC, DampingZoneBC
export IncidentSea, incident_elevation, incident_potential
export incident_vertical_velocity, incident_velocity

end # module Physics
