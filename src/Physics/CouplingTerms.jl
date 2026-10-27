# ─────────────────────────────────────────────────────────────
# Coupling weak forms between pairs of physics entities
#
# Each coupling function takes (entityA, entityB, dom, x/x_t/x_tt, y)
# and returns cross-terms that involve fields from BOTH entities.
# ─────────────────────────────────────────────────────────────

# =========================================================================
# Fluid ↔ Structure coupling (kinematic / dynamic BC on Γ_s)
#
# Time-domain coupling lives only in damping:
#     ∫( y[:η] * x_t[:ϕ] − y[:ϕ] * x_t[:η] ) dΓ_s
# Kinematic interface coupling reference:
#   [C23] Section 3.1, Eq. (21) and Section 3.2, Eq. (26).
# Dynamic/restoring contributions are represented in structure self-forms
# (e.g. hydrostatic restoring terms in `stiffness(::Structure, ...)`).
# =========================================================================

# Fluid-structure coupling only contributes through damping terms.
has_damping_form(::PotentialFlow, ::Structure) = true

"""
    damping(pf::PotentialFlow, s::Structure, dom::IntegrationDomains, x_t, y)

Fluid-structure kinematic coupling damping form on the wet surface `\u0393_s`.

Ensures continuity of normal velocity at the fluid-structure interface:

    \u222b_\u0393s (v \u2202t\u03d5 - w \u2202t\u03b7) d\u0393

# Arguments
- `pf::PotentialFlow`: fluid entity
- `s::Structure`: structural entity
- `dom::IntegrationDomains`: requires `:d\u0393\u03b7`
- `x_t`: first time-derivative trial `FieldMap`
- `y`: test `FieldMap`

# Reference
[C23] Colom\u00e9s et al. (2023), Section 3.1, Eq. (21).
"""
function damping(pf::PotentialFlow, s::Structure, dom::IntegrationDomains, x_t, y)
    ϕ_sym = variable_symbol(pf)
    η_sym = variable_symbol(s)
    ϕₜ = x_t[ϕ_sym]
    ηₜ = x_t[η_sym]
    w  = y[ϕ_sym]
    v  = y[η_sym]
    dΩ = _space_measure(dom, s)
    # FSI kinematic condition in weak form:
    # ∫_Γs (v·∂tϕ - w·∂tη) dΓ.
    # Reference: [C23] Section 3.1, Eq. (21).
    ∫(v * ϕₜ - w * ηₜ)dΩ
end

# =========================================================================
# Fluid ↔ RigidBody coupling (kinematic / dynamic BC on the wetted surface)
#
# Same structure as the fluid ↔ structure coupling, with the deflection η
# replaced by the normal displacement ξ·N of the rigid body (N is the
# generalized normal, see `RigidBody.jl`):
#     ∫_Γb ( (ζ·N) ∂tϕ − w (∂tξ·N) ) dΓ
# The first term is the pressure force on each mode (p/ρ = −∂tϕ), the second
# the Neumann condition ∂ₙϕ = ∂tξ·N.
# =========================================================================

has_damping_form(::PotentialFlow, ::AbstractRigidBody) = true

"""
    damping(pf::PotentialFlow, b::AbstractRigidBody, dom::IntegrationDomains, x_t, y)

Fluid–rigid-body coupling on the wetted surface `Γ_b`:

    ∫_Γb ( (ζ·N) ∂tϕ − w (∂tξ·N) ) dΓ

with `N` the generalized normal of the active modes.
"""
function damping(pf::PotentialFlow, b::AbstractRigidBody, dom::IntegrationDomains, x_t, y)
    ϕ_sym = variable_symbol(pf)
    ξ_sym = variable_symbol(b)
    ϕₜ = x_t[ϕ_sym]
    ξₜ = x_t[ξ_sym]
    w  = y[ϕ_sym]
    ζ  = y[ξ_sym]
    N  = _generalized_normal_field(b, dom)
    ∫((ζ ⋅ N) * ϕₜ - w * (ξₜ ⋅ N))_space_measure(dom, b)
end

has_rhs_form(::PotentialFlow, ::PrescribedRigidMotion) = true

"""
    rhs(pf::PotentialFlow, pm::PrescribedRigidMotion, ctx::FrequencyAssemblyContext, f, y)

Neumann data of a forced rigid-body motion `ξ̂` on the wetted surface:
`−iω ∫_Γb w (ξ̂·N) dΓ` (the coupling term `−∫ w (∂tξ·N)` with `ξ` known).
"""
function rhs(pf::PotentialFlow, pm::PrescribedRigidMotion, ctx::AC.FrequencyAssemblyContext, f, y)
    dom = AC.domains(ctx)
    ω = AC.frequency(ctx)
    w = y[variable_symbol(pf)]
    N = _generalized_normal_field(pm.body, dom)
    ξ̂ = VectorValue(Tuple(pm.amplitudes))
    ∫(-im * ω * w * (N ⋅ ξ̂))_space_measure(dom, pm.body)
end

rhs(::PotentialFlow, ::PrescribedRigidMotion, ::AC.TimeAssemblyContext, f, y) =
    error("PrescribedRigidMotion is a frequency-domain entity")

# =========================================================================
# Fluid ↔ FreeSurface coupling (linearised free-surface BC on Γ_fs)
#
# Frequency domain:
#   ∫( βₕ*(u + αₕ*w)*(g*κ − iω*ϕ) + iω*w*κ ) dΓ_fs
#   with αₕ = −iω/g * (1−βₕ)/βₕ
# Reference: [C23] Section 2.2, Eq. (7)-(10).
#
# Decomposed into mass/damping/stiffness so that the composed
# weakform = −ω²·mass + (−iω)·damping + stiffness reproduces the above.
# =========================================================================

# Free-surface coupling has mass and damping terms. The stabilization term leads to additional
# stiffness and the presence of damping zones to additional stiffness and RHS terms.
has_mass_form(::PotentialFlow, ::FreeSurface) = true
has_damping_form(::PotentialFlow, ::FreeSurface) = true
has_stiffness_form(::PotentialFlow, ::FreeSurface) = true
has_rhs_form(::PotentialFlow, ::FreeSurface) = true

"""
    active_forms(ctx, pf::PotentialFlow, fs::FreeSurface)

Return the active form flags for the PotentialFlow/FreeSurface coupling.

In the frequency domain, mass and damping are always active; stiffness and RHS
are active only when damping-zone BCs are present.  In the time domain, when
stabilization is enabled the mass term is folded into stiffness.
"""
function active_forms(::AC.FrequencyAssemblyContext, pf::PotentialFlow, fs::FreeSurface)
    has_zone_rhs = _damping_zone_enabled(pf)
    return (mass=true, damping=true, stiffness=has_zone_rhs, rhs=has_zone_rhs)
end

function active_forms(ctx::AC.TimeAssemblyContext, pf::PotentialFlow, fs::FreeSurface)
    has_zone_rhs = _damping_zone_enabled(pf)
    has_αₕ = AC.has_stabilization(ctx)
    return (
        mass=!has_αₕ,
        damping=true,
        stiffness=has_αₕ || has_zone_rhs,
        rhs=has_zone_rhs,
    )
end

"""
    mass(pf::PotentialFlow, fs::FreeSurface, ctx, x_tt, y)

PotentialFlow/FreeSurface coupling mass form.

Contributes the inertia coupling between the velocity potential `\u03d5` and the
free-surface elevation `\u03ba`.

# Reference
[C23] Colom\u00e9s et al. (2023), Section 2.2.
"""
function mass(pf::PotentialFlow, fs::FreeSurface, ctx::AC.FrequencyAssemblyContext, x_tt, y)
    ϕ_sym = variable_symbol(pf)
    ϕₜₜ = x_tt[ϕ_sym]
    w    = y[ϕ_sym]
    βₕ   = fs.βₕ
    g    = fs.g
    dΩ   = _space_measure(AC.domains(ctx), fs)
    ∫((1 - βₕ) / g * w * ϕₜₜ)dΩ
end

function mass(pf::PotentialFlow, fs::FreeSurface, ctx::AC.TimeAssemblyContext, x_tt, y)
    AC.has_stabilization(ctx) && error("PF/FreeSurface mass form is inactive for stabilized time-domain contexts.")
    ϕ_sym = variable_symbol(pf)
    ϕₜₜ = x_tt[ϕ_sym]
    w    = y[ϕ_sym]
    βₕ   = fs.βₕ
    g    = fs.g
    dΩ   = _space_measure(AC.domains(ctx), fs)
    ∫((1 - βₕ) / g * w * ϕₜₜ)dΩ
end

"""
    damping(pf::PotentialFlow, fs::FreeSurface, ctx, x_t, y)

PotentialFlow/FreeSurface coupling damping form.

Captures the dynamic free-surface condition coupling term between `\u03d5` and `\u03ba`.

# Reference
[C23] Colom\u00e9s et al. (2023), Section 2.2.
"""
function damping(pf::PotentialFlow, fs::FreeSurface, ctx::AC.FrequencyAssemblyContext, x_t, y)
    ϕ_sym = variable_symbol(pf)
    κ_sym = variable_symbol(fs)
    ϕₜ = x_t[ϕ_sym]
    κₜ = x_t[κ_sym]
    w  = y[ϕ_sym]
    u  = y[κ_sym]
    βₕ = fs.βₕ
    dΩ = _space_measure(AC.domains(ctx), fs)
    ∫(βₕ * u * ϕₜ - βₕ * w * κₜ)dΩ
end

function damping(pf::PotentialFlow, fs::FreeSurface, ctx::AC.TimeAssemblyContext, x_t, y)
    dom = AC.domains(ctx)
    ϕ_sym = variable_symbol(pf)
    κ_sym = variable_symbol(fs)
    ϕₜ = x_t[ϕ_sym]
    κₜ = x_t[κ_sym]
    w  = y[ϕ_sym]
    u  = y[κ_sym]
    βₕ = fs.βₕ
    dΩ = _space_measure(dom, fs)
    if AC.has_stabilization(ctx)
        αₕ = stabilization_parameter(fs, ctx)
        return ∫(βₕ * (u + αₕ * w) * ϕₜ - w * κₜ)dΩ
    end
    ∫(βₕ * u * ϕₜ - βₕ * w * κₜ)dΩ
end

"""
    stiffness(pf::PotentialFlow, fs::FreeSurface, ctx, x, y)

PotentialFlow/FreeSurface coupling stiffness form (damping-zone sponge contribution).

# Reference
[C23] Colom\u00e9s et al. (2023), Section 4.1.
"""
function stiffness(pf::PotentialFlow, fs::FreeSurface, ctx::AC.FrequencyAssemblyContext, x, y)
    ϕ_sym = variable_symbol(pf)
    κ_sym = variable_symbol(fs)
    ϕ = x[ϕ_sym]
    κ = x[κ_sym]
    w = y[ϕ_sym]
    u = y[κ_sym]
    βₕ = fs.βₕ

    val = nothing
    dom = AC.domains(ctx)

    for bc in _active_damping_zone_bcs(pf)
        dΓ = dom[bc.domain]
        nΓ = _boundary_normal(dom, bc.domain)
        μ₁ = _as_space_function(bc.μ₁)
        μ₂ = _as_space_function(bc.μ₂)
        ∇ₙϕ = ∇(ϕ) ⋅ nΓ
        # Sponge-layer damping-zone contributions.
        # Reference: [C23] Section 4.1, Eq. (33)-(36).
        zone_val = ∫(βₕ * (μ₁ * ∇ₙϕ * u) - (μ₂ * κ * w))dΓ
        val = _add_contribution(val, zone_val)
    end

    return val
end

function stiffness(pf::PotentialFlow, fs::FreeSurface, ctx::AC.TimeAssemblyContext, x, y)
    dom = AC.domains(ctx)
    ϕ_sym = variable_symbol(pf)
    κ_sym = variable_symbol(fs)
    ϕ = x[ϕ_sym]
    κ = x[κ_sym]
    w = y[ϕ_sym]
    u = y[κ_sym]
    βₕ = fs.βₕ

    val = nothing
    if AC.has_stabilization(ctx)
        αₕ = stabilization_parameter(fs, ctx)
        dΩ = _space_measure(dom, fs)
        val = ∫(βₕ * fs.g * αₕ * w * κ)dΩ
    end

    for bc in _active_damping_zone_bcs(pf)
        dΓ = dom[bc.domain]
        nΓ = _boundary_normal(dom, bc.domain)
        μ₁ = _as_space_function(bc.μ₁)
        μ₂ = _as_space_function(bc.μ₂)
        ∇ₙϕ = ∇(ϕ) ⋅ nΓ
        # Sponge-layer damping-zone contributions.
        # Reference: [C23] Section 4.1, Eq. (33)-(36).
        zone_val = ∫(βₕ * (μ₁ * ∇ₙϕ * u) - (μ₂ * κ * w))dΓ
        val = _add_contribution(val, zone_val)
    end

    return val
end

"""
    rhs(pf::PotentialFlow, fs::FreeSurface, ctx, f, y)

PotentialFlow/FreeSurface coupling right-hand side (damping-zone forcing).

# Reference
[C23] Colom\u00e9s et al. (2023), Section 4.1.
"""
function rhs(pf::PotentialFlow, fs::FreeSurface, ctx::AC.AbstractAssemblyContext, f, y)
    κ_sym = variable_symbol(fs)
    u = y[κ_sym]
    βₕ = fs.βₕ

    val = nothing
    dom = AC.domains(ctx)
    for bc in _active_damping_zone_bcs(pf)
        dΓ = dom[bc.domain]
        ∇ₙϕd = _normal_damped(bc, ctx)
        zone_val = ∫( βₕ * (∇ₙϕd * u))dΓ
        val = _add_contribution(val, zone_val)
    end

    return val
end


# =========================================================================
# Resonator ↔ Structure coupling
#
# Cross-terms between q_i DOFs and the structural displacement η.
# Uses variable_symbol(s) to identify which structure field to couple to.
# =========================================================================

# Resonator-structure coupling has damping and stiffness terms only.
# A resonator is attached to the structure whose space domain is its host
# (`host_domain_symbol == space_domain_symbol`), so each resonator couples to
# exactly one structure, also when several structures have separate fields.
# The coupling forms are active only if at least one resonator is attached.

"""
    attached_resonators(ra::ResonatorArray, s::Structure) -> Vector{ResonatorSingle}

Resonators of `ra` hosted on the space domain of `s`
(`r.host_domain_symbol == s.space_domain_symbol`).
"""
attached_resonators(ra::ResonatorArray, s::Structure) =
    filter(r -> r.host_domain_symbol === s.space_domain_symbol, ra.resonators)

has_damping_form(ra::ResonatorArray, s::Structure) = !isempty(attached_resonators(ra, s))
has_stiffness_form(ra::ResonatorArray, s::Structure) = !isempty(attached_resonators(ra, s))

"""
    damping(ra::ResonatorArray, s::Structure, dom::IntegrationDomains, x_t, y)

Resonator-structure coupling damping form.

Contributes cross-damping terms between each resonator DOF `q_i` and the
structural displacement `η` at resonator attachment points.  Only the
resonators hosted on `s` (see [`attached_resonators`](@ref)) contribute.
"""
function damping(ra::ResonatorArray, s::Structure,
                 dom::IntegrationDomains, x_t, y)
    resn  = attached_resonators(ra, s)
    η_sym = variable_symbol(s)
    ηₜ    = x_t[η_sym]
    v     = y[η_sym]
    î1    = VectorValue(1.0)
    val = nothing
    for (i, ri) in enumerate(resn)
        δi = dom[ri.delta_domain_symbol]
        qₜi = x_t[variable_symbol(ri)]
        ξi  = y[variable_symbol(ri)]
        # force on structure from resonator velocity
        val = _add_contribution(val, (-ri.C / ri.ρw) * δi(v * ((qₜi ⋅ î1) - ηₜ)))
        # force on resonator from structure velocity
        val = _add_contribution(val, -ri.C * δi((ξi ⋅ î1) * ηₜ))
    end
    return val
end

"""
    stiffness(ra::ResonatorArray, s::Structure, dom::IntegrationDomains, x, y)

Resonator-structure coupling stiffness form.

Contributes cross-stiffness terms between each resonator DOF `q_i` and the
structural displacement `η` at resonator attachment points.  Only the
resonators hosted on `s` (see [`attached_resonators`](@ref)) contribute.
"""
function stiffness(ra::ResonatorArray, s::Structure,
                   dom::IntegrationDomains, x, y)
    resn  = attached_resonators(ra, s)
    η_sym = variable_symbol(s)
    η     = x[η_sym]
    v     = y[η_sym]
    î1    = VectorValue(1.0)
    val = nothing
    for (i, ri) in enumerate(resn)
        δi = dom[ri.delta_domain_symbol]
        qi = x[variable_symbol(ri)]
        ξi = y[variable_symbol(ri)]
        # force on structure from resonator displacement
        val = _add_contribution(val, (-ri.K / ri.ρw) * δi(v * ((qi ⋅ î1) - η)))
        # force on resonator from structure displacement
        val = _add_contribution(val, -ri.K * δi((ξi ⋅ î1) * η))
    end
    return val
end

# =========================================================================
# Resonator ↔ RigidBody coupling
#
# Same terms as the resonator ↔ structure coupling, with the host deflection
# η replaced by the vertical displacement of the body point under the
# resonator, u_z(x_p) = ξ·U(x_p) (U = `vertical_shape`, independent of the
# height of x_p).  The resonator point x_p is the `DiracDelta` of a
# `ResonatorDomain` on the body's wetted surface (its `trian_symbol` is the
# body's `space_domain_symbol`); for a finite-draft body any wetted point
# below the attachment point gives the same u_z.
# =========================================================================

"""
    attached_resonators(ra::ResonatorArray, b::AbstractRigidBody) -> Vector{ResonatorSingle}

Resonators of `ra` hosted on the wetted surface of the rigid body `b`
(`r.host_domain_symbol == b.space_domain_symbol`).
"""
attached_resonators(ra::ResonatorArray, b::AbstractRigidBody) =
    filter(r -> r.host_domain_symbol === b.space_domain_symbol, ra.resonators)

has_damping_form(ra::ResonatorArray, b::AbstractRigidBody) = any(r -> r.C != 0, attached_resonators(ra, b))
has_stiffness_form(ra::ResonatorArray, b::AbstractRigidBody) = any(r -> r.K != 0, attached_resonators(ra, b))

# Coupling terms of spring (or dashpot) coefficient k(r) between each attached
# resonator q_i and the body:  body equation  −k/ρw (ζ·U)(q_i − ξ·U),
# resonator equation  −k p_i (ξ·U).
function _resonator_body_form(ra::ResonatorArray, b::AbstractRigidBody, dom::IntegrationDomains,
                              coef, x, y)
    ξ_sym = variable_symbol(b)
    ξ, ζ = x[ξ_sym], y[ξ_sym]
    U = vertical_shape(b)
    î1 = VectorValue(1.0)
    val = nothing
    for ri in attached_resonators(ra, b)
        k = coef(ri)
        iszero(k) && continue
        δi = dom[ri.delta_domain_symbol]
        qi, pi = x[variable_symbol(ri)], y[variable_symbol(ri)]
        val = _add_contribution(val, (-k / ri.ρw) * δi((ζ ⋅ U) * ((qi ⋅ î1) - (ξ ⋅ U))))
        val = _add_contribution(val, -k * δi((pi ⋅ î1) * (ξ ⋅ U)))
    end
    return val
end

"""
    damping(ra::ResonatorArray, b::AbstractRigidBody, dom::IntegrationDomains, x_t, y)

Dashpot coupling between the resonators hosted on the rigid body `b` (see
[`attached_resonators`](@ref)) and the vertical velocity of the body point
under each resonator, `ξ̇·U(x_p)` (`U` = [`vertical_shape`](@ref)).
"""
damping(ra::ResonatorArray, b::AbstractRigidBody, dom::IntegrationDomains, x_t, y) =
    _resonator_body_form(ra, b, dom, r -> r.C, x_t, y)

"""
    stiffness(ra::ResonatorArray, b::AbstractRigidBody, dom::IntegrationDomains, x, y)

Spring coupling between the resonators hosted on the rigid body `b` and the
vertical displacement of the body point under each resonator, `ξ·U(x_p)`:
the body feels `K (q − ξ·U) U` (divided by `ρw` like the body forms), the
resonator `K (ξ·U)`.
"""
stiffness(ra::ResonatorArray, b::AbstractRigidBody, dom::IntegrationDomains, x, y) =
    _resonator_body_form(ra, b, dom, r -> r.K, x, y)
