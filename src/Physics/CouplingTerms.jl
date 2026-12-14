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
# ResonatorField ↔ Structure coupling
#
# Cross and η-η parts of ∫ n p/ρw (q − η)(ξ − v) dΓ, p = K (stiffness) or
# C (damping); the q-q part is the single-entity ResonatorField form.
# The field couples to the structure on its own space domain.
# =========================================================================

"""
    hosts(rf::ResonatorField, s::Structure) -> Bool

Whether `s` carries the resonator field `rf` (same `space_domain_symbol`).
"""
hosts(rf::ResonatorField, s::Structure) =
  hasproperty(s, :space_domain_symbol) &&
  s.space_domain_symbol === rf.space_domain_symbol

has_stiffness_form(rf::ResonatorField, s::Structure) = hosts(rf, s)
has_damping_form(rf::ResonatorField, s::Structure) =
  hosts(rf, s) && !_rf_iszero(rf.C)

function _rf_coupling_form(
  rf::ResonatorField, s::Structure, name::Symbol, dom::IntegrationDomains, x, y
)
  q_sym, η_sym = variable_symbol(rf), variable_symbol(s)
  q, η = x[q_sym], x[η_sym]
  ξ, v = y[q_sym], y[η_sym]
  c = _rf_coefficient(rf, name, get_triangulation(ξ))
  ∫(c * (η * v - q * v - η * ξ))_space_measure(dom, rf)
end

"""
    stiffness(rf::ResonatorField, s::Structure, dom, x, y)

Spring coupling `∫ n K/ρw (η v − q v − η ξ) dΓ` between the resonator field
and its host structure (see [`ResonatorField`](@ref)).
"""
stiffness(rf::ResonatorField, s::Structure, dom::IntegrationDomains, x, y) =
  _rf_coupling_form(rf, s, :K, dom, x, y)

"""
    damping(rf::ResonatorField, s::Structure, dom, x_t, y)

Dashpot coupling `∫ n C/ρw (η̇ v − q̇ v − η̇ ξ) dΓ` between the resonator
field and its host structure (see [`ResonatorField`](@ref)).
"""
damping(rf::ResonatorField, s::Structure, dom::IntegrationDomains, x_t, y) =
  _rf_coupling_form(rf, s, :C, dom, x_t, y)
