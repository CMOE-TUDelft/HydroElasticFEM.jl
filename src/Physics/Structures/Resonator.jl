function _validate_resonator_parameter(name::Symbol, value)
    value isa Real && isfinite(value) || throw(ArgumentError(
        "resonator $name must be a finite real value (got $value)"))
    return value
end

function _validate_resonator_density(ρw)
    _validate_resonator_parameter(:ρw, ρw)
    ρw > 0 || throw(ArgumentError(
        "resonator ρw must be positive (got $ρw)"))
    return ρw
end

# Real undamped frequency √(K/M), or `nothing` when it is not a real number:
# M = 0 (no inertia) or K/M < 0 (signs differ, so the root is imaginary).
# M and K are validated here because this runs as the keyword default of
# `ωn1`, before the inner constructor's own checks.
function _resonator_frequency(M, K)
    _validate_resonator_parameter(:M, M)
    _validate_resonator_parameter(:K, K)
    iszero(M) && return nothing
    r = K / M
    r < 0 && return nothing
    return sqrt(Float64(r))
end

"""
    ResonatorSingle <: PhysicsParameters

Parameters for a single lumped-parameter mass-spring-damper resonator,
used to model locally resonant meta-structures.

The resonator couples to the surrounding fluid via a delta-function
(`δ_p`) point interaction supplied by `IntegrationDomains`.

# Fields
- `M::Float64`   — Resonator mass [kg]
- `K::Float64`   — Spring stiffness [N/m]
- `C::Float64`   — Viscous damping coefficient [N·s/m]; default 0.0
- `ρw::Float64`  — Fluid density [kg/m³]; default 1025.0
- `symbol::Symbol` — Field unknown symbol; default `:q`
- `host_domain_symbol::Symbol` — Triangulation key for the host domain; default `:Γη`
- `delta_domain_symbol::Symbol` — DiractDelta key; default `:δ_p`
- `fe::FESpaceConfig` — FE space parameters
- `ωn1::Union{Float64,Nothing}` — Undamped natural frequency [rad/s],
  derived as `√(K/M)`; `nothing` when `M = 0` or `K/M < 0`, where no real
  frequency exists. May be supplied explicitly as a finite, nonnegative
  real value, except when `M = 0` or `K/M < 0` (then it must be `nothing`).

`M`, `K`, and `C` may be signed or zero, but must be finite real numbers.
Negative `C` models active, energy-injecting damping, and the usual real
frequency and damping-ratio interpretation assumes `M > 0` and `K ≥ 0`.
`ρw` must be finite and positive. Invalid values raise an `ArgumentError`
that names the parameter and the offending value.

See also: [`resonator_array`](@ref)
"""
@with_kw struct ResonatorSingle <: PhysicsParameters
    M::Float64
    K::Float64
    C::Float64     = 0.0
    ρw::Float64    = 1025.0
    ωn1::Union{Float64,Nothing} = _resonator_frequency(M, K)
    symbol::Symbol = :q
    host_domain_symbol::Symbol = :Γη
    delta_domain_symbol::Symbol = :δ_p
    fe::FESpaceConfig = FESpaceConfig()
    function ResonatorSingle(M, K, C, ρw, ωn1, symbol, host_domain_symbol,
                             delta_domain_symbol, fe)
        for (name, value) in ((:M, M), (:K, K), (:C, C))
            _validate_resonator_parameter(name, value)
        end
        M, K, C = Float64.((M, K, C))
        for (name, value) in ((:M, M), (:K, K), (:C, C))
            _validate_resonator_parameter(name, value)
        end
        _validate_resonator_density(ρw)
        ρw = Float64(ρw)
        _validate_resonator_density(ρw)
        if !isnothing(ωn1)
            iszero(M) && throw(ArgumentError(
                "resonator ωn1 must be nothing when M is zero (got $ωn1)"))
            K / M < 0 && throw(ArgumentError(
                "resonator ωn1 must be nothing when K/M < 0 " *
                "(got $ωn1 for K/M = $(K / M))"))
            _validate_resonator_parameter(:ωn1, ωn1)
            ωn1 = Float64(ωn1)
            _validate_resonator_parameter(:ωn1, ωn1)
            ωn1 >= 0 || throw(ArgumentError(
                "resonator ωn1 must be nonnegative (got $ωn1)"))
        end
        new(M, K, C, ρw, ωn1, symbol, host_domain_symbol,
            delta_domain_symbol, fe)
    end
end

variable_symbol(s::ResonatorSingle) = s.symbol

"""
    ResonatorArray <: PhysicsParameters

Collects a set of [`ResonatorSingle`](@ref) entities into a single physics
entity, so a resonator array can be passed to the assembler like any other
`PhysicsParameters` subtype (in place of a bare `Vector{ResonatorSingle}`).

Each resonator contributes an independent constant-space DOF `q_i` (indexed
by position in `resonators`). The entries are `ResonatorSingle` objects, so
each already satisfies the `ResonatorSingle` parameter contract; an empty
array is allowed and contributes no forms. Supports `length`, `isempty`,
indexing, and iteration, delegating to the wrapped `resonators` vector.

# Fields
- `resonators::Vector{ResonatorSingle}` — the individual resonators, in DOF order
- `forced::Bool` — whether external point forces on the resonator DOFs are
  assembled (`has_rhs_form` returns `forced`); default `false`. See
  `rhs(::ResonatorArray, …)` for the force convention.

# Constructors
    ResonatorArray(resonators; forced=false)
    ResonatorArray(resonators, forced)

See also: [`resonator_array`](@ref)
"""
struct ResonatorArray <: PhysicsParameters
    resonators::Vector{ResonatorSingle}
    forced::Bool
end

ResonatorArray(resonators; forced::Bool = false) = ResonatorArray(resonators, forced)

Base.length(ra::ResonatorArray) = length(ra.resonators)
Base.isempty(ra::ResonatorArray) = isempty(ra.resonators)
Base.getindex(ra::ResonatorArray, i) = ra.resonators[i]
Base.iterate(ra::ResonatorArray, state...) = iterate(ra.resonators, state...)

function print_parameters(resn::ResonatorSingle)
    @printf("\n[MSG] Resonator Properties:\n")
    @printf("[VAL] M = %.4f kg\n", resn.M)
    @printf("[VAL] K = %.4f N/m\n", resn.K)
    @printf("[VAL] C = %.4f Ns/m\n", resn.C)
    if isnothing(resn.ωn1)
        println("[VAL] ωn1 = <no real frequency> rad/s")
    else
        @printf("[VAL] ωn1 = %.4f rad/s\n", resn.ωn1)
    end
    @printf("[VAL] delta_domain_symbol = %s\n", resn.delta_domain_symbol)
    println()
end

"""
    print_parameters(ra::ResonatorArray)

Print parameters for every resonator in the array by delegating to the
single-resonator `print_parameters` method.
"""
function print_parameters(ra::ResonatorArray)
    print_parameters.(ra.resonators)
end

function _check_resonator_lengths(N, args...)
    for (name, values) in args
        length(values) == N || throw(ArgumentError(
            "$name must have length N = $N (got length $(length(values)))"))
    end
end

"""
    resonator_array(N, M, K, C; ρw=1025.0, fe=FESpaceConfig(), forced=false) -> ResonatorArray

Create `N` identical resonator DOFs.

Point locations are geometry data and are supplied separately through
`ResonatorDomain`, which populates the `:δ_p` entries in
`IntegrationDomains`. We assume that all the resonators are attached to the
same host domain (e.g., the fluid-structure interface `Γη`), so the
`host_domain_symbol` is shared across all resonators. If multiple host
domains are needed, the user should create multiple `ResonatorArray`
objects, one for each host domain.

The parameter contract is that of [`ResonatorSingle`](@ref): `M`, `K`, `C`
may be signed or zero but must be finite, `ρw` must be finite and positive.
Invalid values, a nonpositive `N`, and symbol vectors whose length is not
`N` raise an `ArgumentError` naming the argument.

# Arguments
- `N::Int`  — Number of resonators (must be positive)
- `M::Real` — Mass [kg]
- `K::Real` — Spring stiffness [N/m]
- `C::Real` — Viscous damping [N·s/m]
- `host_domain_symbol::Symbol` — Triangulation key for the host domain; default `:Γη`
- `delta_domain_symbols::Vector{Symbol}` — Symbols for the DiracDelta
  point interactions; default `[:δ_p\$i for i in 1:N]`
- `variable_symbols::Vector{Symbol}` — Symbols for the resonator DOF
  unknowns; default `[:q\$i for i in 1:N]`
- `ρw::Real` — Fluid density [kg/m³]; default 1025.0
- `fe::FESpaceConfig` — FE space parameters; default `FESpaceConfig()`
- `forced::Bool` — assemble external point forces on the resonator DOFs
  (see `rhs(::ResonatorArray, …)`); default `false`
"""
function resonator_array(N::Int, M::Real, K::Real, C::Real;
    host_domain_symbol::Symbol = :Γη,
    delta_domain_symbols::Vector{Symbol} = [Symbol("δ_p$i") for i in 1:N],
    variable_symbols::Vector{Symbol} = [Symbol("q$i") for i in 1:N],
    ρw::Real=1025.0,
    fe::FESpaceConfig=FESpaceConfig(),
    forced::Bool=false)
    N > 0 || throw(ArgumentError("N must be positive (got $N)"))
    _check_resonator_lengths(N, (:delta_domain_symbols, delta_domain_symbols),
                             (:variable_symbols, variable_symbols))
    ResonatorArray([ResonatorSingle(
            M=M, 
            K=K, 
            C=C, 
            ρw=ρw, 
            host_domain_symbol=host_domain_symbol, 
            delta_domain_symbol=delta_domain_symbols[i], 
            symbol=variable_symbols[i],
            fe=fe
        ) for (i, _) in enumerate(1:N)];
        forced=forced
    )
end

"""
    resonator_array(N, M::Vector, K::Vector, C::Vector; ρw=1025.0, fe=FESpaceConfig(), forced=false) -> ResonatorArray

Create `N` resonators with individually specified parameters.

Each entry follows the [`ResonatorSingle`](@ref) contract; an invalid entry
raises an `ArgumentError` that names it, e.g. `K[2]`, and its value.

# Arguments
- `N::Int`            — Number of resonators (must be positive)
- `M::Vector{<:Real}` — Masses [kg], length `N`
- `K::Vector{<:Real}` — Spring stiffnesses [N/m], length `N`
- `C::Vector{<:Real}` — Viscous damping coefficients [N·s/m], length `N`
- `host_domain_symbol::Symbol` — Triangulation key for the host domain; default `:Γη`
- `delta_domain_symbols::Vector{Symbol}` — Symbols for the DiracDelta
  point interactions; default `[:δ_p\$i for i in 1:N]`
- `variable_symbols::Vector{Symbol}` — Symbols for the resonator DOF
  unknowns; default `[:q\$i for i in 1:N]`
- `ρw::Real`          — Fluid density [kg/m³]; default 1025.0
- `fe::FESpaceConfig` — FE space parameters; default `FESpaceConfig()`
- `forced::Bool` — assemble external point forces on the resonator DOFs
  (see `rhs(::ResonatorArray, …)`); default `false`
"""
function resonator_array(N::Int, M::Vector{<:Real}, K::Vector{<:Real},
    C::Vector{<:Real};
    host_domain_symbol::Symbol = :Γη,
    delta_domain_symbols::Vector{Symbol} = [Symbol("δ_p$i") for i in 1:N],
    variable_symbols::Vector{Symbol} = [Symbol("q$i") for i in 1:N],
    ρw::Real=1025.0, 
    fe::FESpaceConfig=FESpaceConfig(),
    forced::Bool=false)
    N > 0 || throw(ArgumentError("N must be positive (got $N)"))
    _check_resonator_lengths(N, (:M, M), (:K, K), (:C, C),
                             (:delta_domain_symbols, delta_domain_symbols),
                             (:variable_symbols, variable_symbols))
    for (name, values) in ((:M, M), (:K, K), (:C, C)), (i, v) in
        enumerate(values)
        _validate_resonator_parameter(Symbol(name, "[", i, "]"), v)
    end
    ResonatorArray([ResonatorSingle(
    M=m, 
    K=k, 
    C=c, 
    ρw=ρw, 
    host_domain_symbol=host_domain_symbol, 
    delta_domain_symbol=delta_domain_symbols[i], 
    symbol=variable_symbols[i], 
    fe=fe
        ) for (i, (m, k, c)) in enumerate(zip(M, K, C))];
        forced=forced
    )
end

# ── Single-variable weak forms: mass, damping, stiffness, rhs ──
#    Only q_i terms — no coupling to structure η

"""
    mass(ra::ResonatorArray, dom::IntegrationDomains, x_tt, y)

Resonator array inertia (mass) bilinear form.

Assembles the sum of point-mass contributions over all resonators at their
attachment locations using the delta-function distributions `δ_p`:

```math
\\sum_i M_i \\, \\delta_i(\\partial_{tt} q_i \\cdot \\xi_i)
```

# Arguments
- `ra::ResonatorArray`: array of resonator entities
- `dom::IntegrationDomains`: integration measures (requires `:δ_p`, `:dΩ`)
- `x_tt`: second time-derivative trial `FieldMap`
- `y`: test `FieldMap`

# Returns
- `Gridap.FESpaces.DomainContribution`
"""
function mass(ra::ResonatorArray, dom::IntegrationDomains, x_tt, y)
    resn = ra.resonators
    val = nothing
    for (i, ri) in enumerate(resn)
        δi = dom[ri.delta_domain_symbol]
        qₜₜi = x_tt[variable_symbol(ri)]
        ξi   = y[variable_symbol(ri)]
        val = _add_contribution(val, ri.M * δi(qₜₜi ⋅ ξi))
    end
    return val
end

"""
    damping(ra::ResonatorArray, dom::IntegrationDomains, x_t, y)

Resonator array self-damping bilinear form.

Assembles the sum of viscous damping contributions over all resonators:

```math
\\sum_i C_i \\, \\delta_i(\\partial_t q_i \\cdot \\xi_i)
```

# Arguments
- `ra::ResonatorArray`: array of resonator entities
- `dom::IntegrationDomains`: integration measures (requires `:δ_p`, `:dΩ`)
- `x_t`: first time-derivative trial `FieldMap`
- `y`: test `FieldMap`

# Returns
- `Gridap.FESpaces.DomainContribution`
"""
function damping(ra::ResonatorArray, dom::IntegrationDomains, x_t, y)
    resn = ra.resonators
    val = nothing
    for (i, ri) in enumerate(resn)
        δi = dom[ri.delta_domain_symbol]
        qₜi = x_t[variable_symbol(ri)]
        ξi  = y[variable_symbol(ri)]
        val = _add_contribution(val, ri.C * δi(qₜi ⋅ ξi))
    end
    return val
end

"""
    stiffness(ra::ResonatorArray, dom::IntegrationDomains, x, y)

Resonator array self-stiffness bilinear form.

Assembles the sum of spring contributions over all resonators:

```math
\\sum_i K_i \\, \\delta_i(q_i \\cdot \\xi_i)
```

# Arguments
- `ra::ResonatorArray`: array of resonator entities
- `dom::IntegrationDomains`: integration measures (requires `:δ_p`, `:dΩ`)
- `x`: trial `FieldMap`
- `y`: test `FieldMap`

# Returns
- `Gridap.FESpaces.DomainContribution`
"""
function stiffness(ra::ResonatorArray, dom::IntegrationDomains, x, y)
    resn = ra.resonators
    val = nothing
    for (i, ri) in enumerate(resn)
        δi = dom[ri.delta_domain_symbol]
        qi = x[variable_symbol(ri)]
        ξi = y[variable_symbol(ri)]
        val = _add_contribution(val, ri.K * δi(qi ⋅ ξi))
    end
    return val
end

"""
    rhs(ra::ResonatorArray, dom::IntegrationDomains, f, y)

Resonator array right-hand side (external forcing) linear form: a prescribed
point force on each resonator DOF,

```math
\\sum_i \\delta_i(F_i \\, \\xi_i \\cdot \\hat{e}_1)
```

where `F_i = f[variable_symbol(ra[i])]` is read from the forcing `FieldMap`
(i.e. the entry of the resonator field in the vector returned by the
`rhs_fn` passed to `build_problem` / `build_fe_operator`).

This form is only assembled when the array is constructed with
`forced = true` (`has_rhs_form(ra) == ra.forced`); with the default
`forced = false` any forcing given for the resonator fields is ignored.

# Force convention
Resonator rows are assembled **dimensionally** (not divided by the fluid
density): the resonator equation reads
`M_i q̈_i + C_i (q̇_i - η̇) + K_i (q_i - η) = F_i`, so `F_i` is a force in
newtons (frequency domain: complex amplitude). This differs from the
structure rows, whose loads are per unit fluid density `ρw`. A static check:
a single resonator on a clamped (zero) host gives `K_i q_i = F_i`.

`F_i` may be a `Number` (scalar force, the usual case), or a
`VectorValue{1}` / `CellField` compatible with the resonator field, in which
case `δ_i(F_i ⋅ ξ_i)` is assembled. A numeric zero contributes nothing.

# Arguments
- `ra::ResonatorArray`: array of resonator entities
- `dom::IntegrationDomains`: integration measures (requires the resonators' `δ` keys)
- `f`: forcing `FieldMap`
- `y`: test `FieldMap`

# Returns
- `Gridap.FESpaces.DomainContribution`, or `nothing` if all forces are zero
"""
function rhs(ra::ResonatorArray, dom::IntegrationDomains, f, y)
    resn = ra.resonators
    val = nothing
    for (i, ri) in enumerate(resn)
        δi = dom[ri.delta_domain_symbol]
        fi = f[variable_symbol(ri)]
        ξi = y[variable_symbol(ri)]
        val = _add_contribution(val, _resonator_force_contribution(fi, ξi, δi))
    end
    return val
end

_resonator_force_contribution(fi::Number, ξi, δi) =
    iszero(fi) ? nothing : δi(fi * (ξi ⋅ VectorValue(1.0)))
_resonator_force_contribution(fi, ξi, δi) = δi(fi ⋅ ξi)

# Form-presence traits for ResonatorArray
# (dedicated methods since defaults for PhysicsParameters assume a single field)
has_mass_form(ra::ResonatorArray) = !isempty(ra.resonators)
has_damping_form(ra::ResonatorArray) = !isempty(ra.resonators)
has_stiffness_form(ra::ResonatorArray) = !isempty(ra.resonators)
has_rhs_form(ra::ResonatorArray) = ra.forced && !isempty(ra.resonators)
