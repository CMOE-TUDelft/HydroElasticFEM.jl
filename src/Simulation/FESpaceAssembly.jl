"""
    module FESpaceAssembly

Automated FE space construction for HydroElasticFEM.

Provides `build_fe_spaces` which takes entity-triangulation pairs and
produces multi-field test/trial spaces plus the field-index mapping,
eliminating manual `TestFESpace`/`TrialFESpace`/`MultiFieldFESpace`
boilerplate.
"""
module FESpaceAssembly

using Gridap
using Gridap.FESpaces: ConstantFESpace, SingleFieldFESpace
using Gridap.ODEs: TransientTrialFESpace, TransientMultiFieldFESpace

import ...Physics as P
import ...Geometry as G
import ...ParameterHandler as PH

# ─────────────────────────────────────────────────────────────
# Private helpers: build from a FESpaceConfig directly
# ─────────────────────────────────────────────────────────────

function _build_fe_test_space(fe::PH.FESpaceConfig, trian, ::PH.FreqDomainConfig)
    reffe = ReferenceFE(fe.reffe_type, fe.space_type, fe.order)
    @assert fe.vector_type == Vector{ComplexF64} "Frequency-domain simulations require complex-valued FE spaces."
    if fe.dirichlet_tags !== nothing
        TestFESpace(trian, reffe;
            conformity     = fe.conformity,
            vector_type    = fe.vector_type,
            dirichlet_tags = fe.dirichlet_tags)
    else
        TestFESpace(trian, reffe;
            conformity  = fe.conformity,
            vector_type = fe.vector_type)
    end
end

function _build_fe_test_space(fe::PH.FESpaceConfig, trian, ::PH.TimeDomainConfig)
    reffe = ReferenceFE(fe.reffe_type, fe.space_type, fe.order)
    if fe.dirichlet_tags !== nothing
        TestFESpace(trian, reffe;
            conformity     = fe.conformity,
            vector_type    = fe.vector_type,
            dirichlet_tags = fe.dirichlet_tags)
    else
        TestFESpace(trian, reffe;
            conformity  = fe.conformity,
            vector_type = fe.vector_type)
    end
end

function _build_fe_trial_space(fe::PH.FESpaceConfig, V_test, ::PH.FreqDomainConfig)
    fe.dirichlet_value !== nothing ? TrialFESpace(V_test, fe.dirichlet_value) :
                                     TrialFESpace(V_test)
end

function _build_fe_trial_space(fe::PH.FESpaceConfig, V_test, ::PH.TimeDomainConfig)
    fe.dirichlet_value !== nothing ? TransientTrialFESpace(V_test, fe.dirichlet_value) :
                                     TransientTrialFESpace(V_test)
end

# ─────────────────────────────────────────────────────────────
# Per-entity FE space construction (dispatched on entity type)
# ─────────────────────────────────────────────────────────────

"""
    build_test_fe_space(entity::PhysicsParameters, trian, config::SimulationConfig)

Build a Gridap `TestFESpace` for a **single-field** entity on triangulation
`trian`, using the numerical parameters from `entity.fe`.

For multi-field entities (e.g. `TimoshenkoBeam`) use the higher-level
`build_fe_spaces`, which iterates over `variable_symbols`/`field_fe_configs`.
"""
function build_test_fe_space(entity::P.PhysicsParameters, trian, config::PH.FreqDomainConfig)
    _build_fe_test_space(entity.fe, trian, config)
end

function build_test_fe_space(entity::P.PhysicsParameters, trian, config::PH.TimeDomainConfig)
    _build_fe_test_space(entity.fe, trian, config)
end

"""
    build_test_fe_space(ra::P.ResonatorArray, trian, config::PH.SimulationConfig)

Build one `ConstantFESpace` per resonator on triangulation `trian`.
Returns a `Vector` of test spaces.
"""
function build_test_fe_space(ra::P.ResonatorArray, trian, ::PH.FreqDomainConfig)
    resn = ra.resonators
    @assert all(r -> r.fe.vector_type == Vector{ComplexF64}, resn) "Frequency-domain simulations require complex-valued FE spaces."
    [ConstantFESpace(trian;
        vector_type = iresn.fe.vector_type,
        field_type  = iresn.fe.space_type)
     for iresn in resn]
end

function build_test_fe_space(ra::P.ResonatorArray, trian, ::PH.TimeDomainConfig)
    [ConstantFESpace(trian;
        vector_type = iresn.fe.vector_type,
        field_type  = iresn.fe.space_type) 
     for iresn in ra.resonators]
end

"""
    build_trial_fe_space(entity::P.PhysicsParameters, V_test, config::PH.SimulationConfig)

Build a `TrialFESpace` (or `TransientTrialFESpace` when `config` is
`TimeDomainConfig`) from the test space `V_test`, applying Dirichlet values
from `entity.fe` if present.

For multi-field entities use `build_fe_spaces`.
"""
function build_trial_fe_space(entity::P.PhysicsParameters, V_test, config::PH.FreqDomainConfig)
    _build_fe_trial_space(entity.fe, V_test, config)
end

function build_trial_fe_space(entity::P.PhysicsParameters, V_test, config::PH.TimeDomainConfig)
    _build_fe_trial_space(entity.fe, V_test, config)
end

"""
    build_trial_fe_space(ra::P.ResonatorArray, Vs::Vector, config::PH.SimulationConfig)

Build trial spaces for each resonator's test space.
"""
build_trial_fe_space(ra::P.ResonatorArray, Vs::Vector, ::PH.FreqDomainConfig) = [TrialFESpace(V) for V in Vs]
build_trial_fe_space(ra::P.ResonatorArray, Vs::Vector, ::PH.TimeDomainConfig) = [TransientTrialFESpace(V) for V in Vs]

# ─────────────────────────────────────────────────────────────
# Per-entity space hook used by `build_fe_spaces`
# ─────────────────────────────────────────────────────────────

"""
    build_entity_spaces(entity, ientity, trians, config) -> Vector{Tuple{Symbol,V,U}}

The `(symbol, test space, trial space)` triples contributed by `entity`
(at position `ientity` of the entity list), in field order.  Field entities
build one space per `variable_symbols`/`field_fe_configs` pair on
`trians[entity.space_domain_symbol]`; entities with global unknowns
(`ResonatorArray`, `AbstractRigidBody`) build `ConstantFESpace`s on `:Ω`.
Field-less coupling entities (e.g. `PlateConnection`) contribute nothing.
"""
function build_entity_spaces(entity::P.PhysicsParameters, ientity, trians, config)
    # Coupling entities without fields of their own (e.g. PlateConnection)
    isempty(P.variable_symbols(entity)) && return Tuple{Symbol,Any,Any}[]
    trian = trians[entity.space_domain_symbol]
    out = Tuple{Symbol,Any,Any}[]
    for (sym, fe_cfg) in zip(P.variable_symbols(entity), P.field_fe_configs(entity))
        V = _build_fe_test_space(fe_cfg, trian, config)
        push!(out, (sym, V, _build_fe_trial_space(fe_cfg, V, config)))
    end
    return out
end

function build_entity_spaces(entity::P.ResonatorArray, ientity, trians, config)
    resn = entity.resonators
    isempty(resn) && throw(ArgumentError("Resonator array at position $ientity of the `entities` collection must be non-empty."))
    # Resonators of one array may be hosted on different structures
    # (each couples to the structure on its host domain).
    domain_symbol = resn[1].host_domain_symbol
    for host in unique(getfield.(resn, :host_domain_symbol))
        haskey(trians, host) ||
            throw(ArgumentError("Resonator host domain :$host not found in triangulations."))
    end
    # A resonator DOF is a single global unknown: its ConstantFESpace
    # lives on the volume Ω.  A ConstantFESpace on a surface view such
    # as :Γη cannot be restricted to the Dirac-delta triangulation
    # (Gridap type-instability), while the point terms δᵢ built on the
    # host surface assemble fine against a space on Ω.
    trian = haskey(trians, :Ω) ? trians[:Ω] : trians[domain_symbol]
    Vs = build_test_fe_space(entity, trian, config)
    Us = build_trial_fe_space(entity, Vs, config)
    return [(P.variable_symbol(resn[i]), Vi, Ui) for (i, (Vi, Ui)) in enumerate(zip(Vs, Us))]
end

"""
    build_entity_spaces(b::P.AbstractRigidBody, ientity, trians, config)

One `ConstantFESpace` with a `VectorValue{n}` value (n = number of active
modes) on `:Ω`, integrated on the body's wetted surface.
"""
function build_entity_spaces(b::P.AbstractRigidBody, ientity, trians, config)
    haskey(trians, b.space_domain_symbol) ||
        throw(ArgumentError("Rigid body wetted surface :$(b.space_domain_symbol) not found in triangulations."))
    config isa PH.FreqDomainConfig && (@assert b.fe.vector_type == Vector{ComplexF64} "Frequency-domain simulations require complex-valued FE spaces.")
    V = ConstantFESpace(trians[:Ω];
        vector_type = b.fe.vector_type,
        field_type  = VectorValue{P.num_modes(b), Float64})
    U = config isa PH.TimeDomainConfig ? TransientTrialFESpace(V) : TrialFESpace(V)
    return [(P.variable_symbol(b), V, U)]
end

"""
    build_entity_spaces(j::P.RigidBodyJoint, ientity, trians, config)

The multiplier of a `method = :multiplier` joint: one `ConstantFESpace` with
a `VectorValue{nc}` value (nc = number of constraints) on `:Ω`.  Nothing
for penalty joints.  Multiplier joints are frequency-domain only (with
Generalized-α they would make an index-3 DAE).
"""
function build_entity_spaces(j::P.RigidBodyJoint, ientity, trians, config)
    j.method === :multiplier || return Tuple{Symbol,Any,Any}[]
    config isa PH.TimeDomainConfig && throw(ArgumentError(
        "RigidBodyJoint :$(j.symbol): method = :multiplier is frequency-domain only; use method = :penalty in the time domain."))
    vt = j.body_a.fe.vector_type
    @assert vt == Vector{ComplexF64} "Frequency-domain simulations require complex-valued FE spaces."
    V = ConstantFESpace(trians[:Ω]; vector_type = vt, field_type = VectorValue{P.num_constraints(j), Float64})
    return [(j.symbol, V, TrialFESpace(V))]
end

# ─────────────────────────────────────────────────────────────
# Main manager function
# ─────────────────────────────────────────────────────────────

# This function supports both single-field and multi-field entities.
# For single-field: variable_symbols returns a 1-tuple, field_fe_configs returns a 1-tuple.
# For multi-field (e.g. TimoshenkoBeam): variable_symbols returns an N-tuple of Symbols.
# Each Symbol maps to one FE space in the assembled multi-field space.
# The field_fe_configs function returns the FESpaceConfig for each field.
#
# Trial spaces may be TrialFESpace (frequency-domain) or TransientTrialFESpace
# (time-domain). Both are SingleFieldFESpace subtypes, so both vectors are typed
# as SingleFieldFESpace[] which is what MultiFieldFESpace requires.

"""
    build_fe_spaces(entities, trians::G.TankTriangulations, config::PH.SimulationConfig) -> (X, Y, fmap)

Build multi-field test and trial FE spaces from a list of entities and a TankTriangulations dictionary.
Each entity uses the triangulation from trians[entity.domain_symbol].

# Arguments
- `entities`: iterable containing `P.PhysicsParameters` and/or `P.ResonatorArray`
- `trians`: `G.TankTriangulations` (dictionary-like)
- `config`: `PH.SimulationConfig` (frequency or time-domain)

# Returns
- `X::MultiFieldFESpace` — trial space
- `Y::MultiFieldFESpace` — test space
- `fmap::Dict{Symbol,Int}` — field-symbol to positional-index map

# Example
```julia
X, Y, fmap = build_fe_spaces([fluid, fsurf, mem], trians)
# fmap == Dict(:ϕ => 1, :κ => 2, :η_m => 3)
```
"""
function build_fe_spaces(entities, 
                         trians::G.TankTriangulations, 
                         config::PH.SimulationConfig)
    test_spaces  = SingleFieldFESpace[]
    trial_spaces = SingleFieldFESpace[]
    fmap = Dict{Symbol, Int}()
    idx  = 0

    for (ientity, entity) in enumerate(entities)
        entity isa P.PhysicsParameters ||
            throw(ArgumentError("Unsupported entity type in `build_fe_spaces`: $(typeof(entity))"))
        for (sym, V, U) in build_entity_spaces(entity, ientity, trians, config)
            idx += 1
            push!(test_spaces, V)
            push!(trial_spaces, U)
            fmap[sym] = idx
        end
    end

    Y = MultiFieldFESpace(test_spaces)
    X = MultiFieldFESpace(trial_spaces)
    return X, Y, fmap
end

# ─────────────────────────────────────────────────────────────
# Exports
# ─────────────────────────────────────────────────────────────

export build_fe_spaces, build_test_fe_space, build_trial_fe_space, build_entity_spaces

end # module FESpaceAssembly
