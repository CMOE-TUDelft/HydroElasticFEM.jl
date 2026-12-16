using Gridap
using LinearAlgebra
using SparseArrays
using Printf

import HydroElasticFEM.Geometry as D
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Physics as P
import HydroElasticFEM.Simulation as SM

# Dispersion of free waves under a floating membrane in a 2D periodic cell.
#
# Model (time factor exp(-iωt), surface at z = h, flat bottom at z = 0):
#   Δϕ = 0 in Ω,  ∂zϕ = 0 at z = 0,
#   ∂ₜη = ∂zϕ,  mᵨ ∂ₜₜη - Tᵨ ∂ₓₓη + g η + ∂ₜϕ = 0 at z = h.
# With ϕ = A cosh(kz) exp(ikx) and η = B exp(ikx):
#   ω² (1 + mᵨ k tanh kh) = (g k + Tᵨ k³) tanh kh.
# The derivation and the package weak form it is checked against are in
# verification_catalogue.md ("Membrane–fluid dispersion relation").

"""
    membrane_dispersion_exact(k, h; g=9.81, mᵨ, Tᵨ) -> ω

Closed-form angular frequency [rad/s] of a linear wave of wavenumber `k`
[1/m] in water of depth `h` [m] under a membrane with mass `mᵨ` [m] and
tension `Tᵨ` [m³/s²], both divided by the water density. `mᵨ = Tᵨ = 0`
gives the free-surface relation `ω² = g k tanh(kh)`.
"""
function membrane_dispersion_exact(k, h; g=9.81, mᵨ, Tᵨ)
  t = tanh(k * h)
  sqrt((g * k + Tᵨ * k^3) * t / (1 + mᵨ * k * t))
end

# Real coefficient matrices of the production frequency-domain operator
# A(ω) = K - iωC - ω²M, recovered from A(1) and A(2). A(3) is assembled as
# a check that A is exactly quadratic in ω with real coefficients.
function _operator_coefficients(tank, entities)
  build(ω) = SM.build_problem(tank, entities, PH.FreqDomainConfig(ω=ω))
  problem = build(1.0)
  A1 = get_matrix(SM.get_fe_operator(problem))
  A2 = get_matrix(SM.get_fe_operator(build(2.0)))
  A3 = get_matrix(SM.get_fe_operator(build(3.0)))
  M = (real(A1) - real(A2)) / 3
  K = real(A1) + M
  C = -imag(A1)
  quadratic_defect = norm(A3 - (K - 3im * C - 9 * M)) / norm(A3)
  (; problem, K, C, M, quadratic_defect)
end

_field_range(X, fmap, sym) = begin
  i = fmap[sym]
  offset = sum(num_free_dofs(X[j]) for j in 1:i-1; init=0)
  offset+1:offset+num_free_dofs(X[i])
end

_nodal(f, U) = real(get_free_dof_values(interpolate(f, U)))

_relative_asymmetry(A) = norm(A - A') / max(norm(A), floatmin())

# Pick the eigenpair whose eigenvector is closest, in the `B` inner product,
# to span{cos(kx), sin(kx)}; return its ω and the captured energy fraction.
function _select_mode(ωs, vecs, B, c, s)
  frac(y) = ((y' * B * c)^2 / (c' * B * c) +
             (y' * B * s)^2 / (s' * B * s)) / (y' * B * y)
  fractions = [frac(vecs[:, j]) for j in axes(vecs, 2)]
  j = argmax(fractions)
  (ω=ωs[j], fraction=fractions[j], index=j)
end

"""
    membrane_condensed_operator(; wavelength=1.0, kh, mᵨ, Tᵨ, g=9.81, nx,
                                 ny, order, extra_entities=()) -> NamedTuple

Production frequency-domain operator of `PotentialFlow` + `Membrane`
(followed by `extra_entities`, e.g. a `ResonatorField` on `:Γη`) on a cell
that is one wavelength long, periodic in x, of depth `h = kh/k`, with the
membrane covering the whole top boundary. The potential is eliminated by
exact (direct-solver) condensation, and the incompressibility constraint
`∫η = 0` by an orthonormal null-space basis `Z`, leaving

    (Kr − iω Cr − ω² Mr) x = 0

on the structural unknowns `x` (membrane first, then the extra entities in
order). `basis[sym] = (c, s)` are the nodal interpolants of `cos kx` and
`sin kx` in field `sym`, embedded in the structural vector and projected
by `Z'`; `host` is the membrane field symbol.
"""
function membrane_condensed_operator(; wavelength=1.0, kh, mᵨ, Tᵨ, g=9.81,
                                       nx, ny, order, extra_entities=())
  k = 2π / wavelength
  h = kh / k
  structure = D.StructureDomain(L=wavelength, x₀=[0.0, h])
  tank = D.TankDomain(L=wavelength, H=h, nx=nx, ny=ny,
                      is_periodic=(true, false),
                      structure_domains=[structure])
  fe = PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64})
  fluid = P.PotentialFlow(g=g, fe=fe, space_domain_symbol=:Ω)
  membrane = P.Membrane(L=wavelength, mᵨ=mᵨ, Tᵨ=Tᵨ, g=g, fe=fe,
                        space_domain_symbol=:Γη)
  structural = (membrane, extra_entities...)
  ops = _operator_coefficients(tank,
                               P.PhysicsParameters[fluid, structural...])
  X = SM.get_trial_fe_space(ops.problem)
  fmap = SM.get_field_map(ops.problem)
  iϕ = _field_range(X, fmap, P.variable_symbol(fluid))
  iη = _field_range(X, fmap, P.variable_symbol(membrane))
  ranges = [_field_range(X, fmap, P.variable_symbol(e)) for e in structural]
  is = reduce(vcat, collect.(ranges))
  iextra = setdiff(is, iη)
  K, C, M = ops.K, ops.C, ops.M

  # Block structure required by the derivation (exactly zero blocks). The
  # extra entities do not couple to the potential.
  zero_blocks = maximum(norm, (M[iϕ, :], M[:, iϕ], C[iϕ, iϕ],
                               K[iϕ, is], K[is, iϕ],
                               C[iϕ, iextra], C[iextra, iϕ]))
  antisymmetry = norm(C[iϕ, iη] + C[iη, iϕ]') / norm(C[iϕ, iη])

  # Rows ϕ: Kϕϕ ϕ - iω Cϕs x = 0;
  # rows s: -iω Csϕ ϕ + (Kss - iω Css - ω²Mss) x = 0.
  # Eliminating ϕ = iω Kϕϕ⁺ Cϕs x:
  #   (Kss - iω Css - ω² (Mss - Csϕ Kϕϕ⁺ Cϕs)) x = 0,
  # with ∫η = 0 (the constant-test row of the ϕ block). Kϕϕ⁺ is applied
  # through the augmented (zero-mean) Neumann system.
  nϕ = length(iϕ)
  e = ones(nϕ)
  Kϕ = K[iϕ, iϕ]
  augmented = lu([Kϕ sparse(e); sparse(e') 0.0])
  Cϕs = Matrix(C[iϕ, is])
  rhs = [Cϕs; zeros(1, length(is))]
  Y = (augmented \ rhs)[1:nϕ, :]
  Meff = Matrix(M[is, is]) - Matrix(C[is, iϕ]) * Y
  Keff = Matrix(K[is, is])
  Ceff = Matrix(C[is, is])
  Z = nullspace(reshape(vec(sum(Cϕs, dims=1)), 1, :))

  basis = Dict{Symbol,Tuple{Vector{Float64},Vector{Float64}}}()
  for (entity, r) in zip(structural, ranges)
    sym = P.variable_symbol(entity)
    U = X[fmap[sym]]
    local_range = findall(in(r), is)
    embed(f) = (v = zeros(length(is)); v[local_range] = _nodal(f, U); v)
    basis[sym] = (Z' * embed(x -> cos(k * x[1])),
                  Z' * embed(x -> sin(k * x[1])))
  end
  (; Kr=Z' * Keff * Z, Mr=Z' * Meff * Z, Cr=Z' * Ceff * Z, basis,
     host=P.variable_symbol(membrane), k, h,
     quadratic_defect=ops.quadratic_defect, zero_blocks, antisymmetry,
     structural_damping=norm(Ceff), ndofs=size(K, 1))
end

"""
    membrane_dispersion_frequency(; wavelength=1.0, kh, mᵨ, Tᵨ, g=9.81,
                                   nx, ny, order) -> NamedTuple

Discrete frequency of the `k = 2π/wavelength` mode of the production
`PotentialFlow` + `Membrane` frequency-domain operator on the periodic cell
of [`membrane_condensed_operator`](@ref). The reduced problem
`Kr x = ω² Mr x` is a symmetric generalized eigenproblem solved densely.
"""
function membrane_dispersion_frequency(; wavelength=1.0, kh, mᵨ, Tᵨ,
                                         g=9.81, nx, ny, order)
  op = membrane_condensed_operator(; wavelength, kh, mᵨ, Tᵨ, g, nx, ny,
                                     order)
  Kr, Mr = op.Kr, op.Mr
  asymmetry = max(_relative_asymmetry(Kr), _relative_asymmetry(Mr))
  F = eigen(Symmetric((Kr + Kr') / 2), Symmetric((Mr + Mr') / 2))
  minimum(F.values) > 0 || error("non-positive reduced eigenvalue")

  c, s = op.basis[op.host]
  mode = _select_mode(sqrt.(F.values), F.vectors, Symmetric(Mr), c, s)
  ω_exact = membrane_dispersion_exact(op.k, op.h; g, mᵨ, Tᵨ)
  (; ω=mode.ω, ω_exact, relative_error=(mode.ω - ω_exact) / ω_exact,
     mode_fraction=mode.fraction, quadratic_defect=op.quadratic_defect,
     zero_blocks=max(op.zero_blocks, op.structural_damping),
     antisymmetry=op.antisymmetry, asymmetry, ndofs=op.ndofs)
end

"""
    free_surface_dispersion_frequency(; wavelength=1.0, kh, βₕ, g=9.81,
                                       nx, ny, order) -> NamedTuple

As `membrane_dispersion_frequency` for the production
`PotentialFlow` + `FreeSurface` operator (no structure), with the
free-surface stabilisation parameter `βₕ`. The elevation `κ` is condensed
(its block `βₕ g Mκκ` is invertible), then the interior potential.
"""
function free_surface_dispersion_frequency(; wavelength=1.0, kh, βₕ,
                                             g=9.81, nx, ny, order)
  k = 2π / wavelength
  h = kh / k
  tank = D.TankDomain(L=wavelength, H=h, nx=nx, ny=ny,
                      is_periodic=(true, false))
  fe = PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64})
  fluid = P.PotentialFlow(g=g, fe=fe, space_domain_symbol=:Ω)
  surface = P.FreeSurface(g=g, βₕ=βₕ, fe=fe, space_domain_symbol=:Γκ)
  ops = _operator_coefficients(tank, P.PhysicsParameters[fluid, surface])
  X = SM.get_trial_fe_space(ops.problem)
  fmap = SM.get_field_map(ops.problem)
  iϕ = _field_range(X, fmap, P.variable_symbol(fluid))
  iκ = _field_range(X, fmap, P.variable_symbol(surface))
  K, C, M = ops.K, ops.C, ops.M
  zero_blocks = maximum(norm, (M[iκ, :], M[:, iκ], C[iϕ, iϕ], C[iκ, iκ],
                               K[iϕ, iκ], K[iκ, iϕ]))
  antisymmetry = norm(C[iϕ, iκ] + C[iκ, iϕ]') / norm(C[iϕ, iκ])

  # Rows κ: -iω Cκϕ ϕ + Kκκ κ = 0;  rows ϕ: (Kϕϕ - ω²Mϕϕ) ϕ - iω Cϕκ κ = 0.
  # Eliminating κ: Kϕϕ ϕ = ω² (Mϕϕ - Cϕκ Kκκ⁻¹ Cκϕ) ϕ.
  Cϕκ = Matrix(C[iϕ, iκ])
  Meff = Matrix(M[iϕ, iϕ]) - Cϕκ * (lu(K[iκ, iκ]) \ Matrix(C[iκ, iϕ]))
  # Surface potential DOFs: rows of the coupling block that are not zero.
  # Shape functions of nodes off the face evaluate to roundoff (≈1e-17) on
  # it, so a relative threshold far above roundoff and far below O(1)
  # separates the two sets.
  row_norms = [norm(view(Cϕκ, i, :)) for i in axes(Cϕκ, 1)]
  surf = findall(>(1e-10 * maximum(row_norms)), row_norms)
  intr = setdiff(axes(Cϕκ, 1), surf)
  Kϕ = K[iϕ, iϕ]
  S = Matrix(Kϕ[surf, surf]) -
      Matrix(Kϕ[surf, intr]) * (lu(Kϕ[intr, intr]) \ Matrix(Kϕ[intr, surf]))
  Ms = Meff[surf, surf]
  asymmetry = max(_relative_asymmetry(S), _relative_asymmetry(Ms))
  F = eigen(Symmetric((S + S') / 2), Symmetric((Ms + Ms') / 2))
  ωs = sqrt.(max.(F.values, 0.0))

  Uϕ = X[fmap[P.variable_symbol(fluid)]]
  c = _nodal(x -> cos(k * x[1]), Uϕ)[surf]
  s = _nodal(x -> sin(k * x[1]), Uϕ)[surf]
  mode = _select_mode(ωs, F.vectors, Symmetric(Ms), c, s)
  ω_exact = membrane_dispersion_exact(k, h; g, mᵨ=0.0, Tᵨ=0.0)
  (; ω=mode.ω, ω_exact, relative_error=(mode.ω - ω_exact) / ω_exact,
     mode_fraction=mode.fraction, quadratic_defect=ops.quadratic_defect,
     zero_blocks, antisymmetry, asymmetry, ndofs=size(K, 1))
end

_rates(errors, levels) =
  [log(abs(errors[i] / errors[i+1])) / log(levels[i+1] / levels[i])
   for i in eachindex(errors)[1:end-1]]

"""
    membrane_dispersion_convergence(; kh, mᵨ, Tᵨ, levels, order,
                                     aspect, model=:membrane, βₕ=0.5)

Frequency error of the `k = 2π` mode on nested meshes `nx ∈ levels`,
`ny = max(1, nx ÷ aspect)`, and observed rates in the mesh size.
"""
function membrane_dispersion_convergence(; kh, mᵨ=0.0, Tᵨ=0.0,
                                           levels=(8, 16, 32), order=1,
                                           aspect=2, model=:membrane,
                                           βₕ=0.5)
  runs = map(levels) do nx
    ny = max(1, nx ÷ aspect)
    if model === :membrane
      membrane_dispersion_frequency(; kh, mᵨ, Tᵨ, nx, ny, order)
    else
      free_surface_dispersion_frequency(; kh, βₕ, nx, ny, order)
    end
  end
  errors = [r.relative_error for r in runs]
  (; levels=collect(levels), runs, errors, rates=_rates(errors, levels),
     order, kh, mᵨ, Tᵨ, model)
end

# Cases of the full sweep: (label, keyword arguments).
const DISPERSION_CASES = (
  ("deep membrane", (kh=3.0, mᵨ=0.05, Tᵨ=0.25, aspect=2)),
  ("shallow membrane", (kh=0.3, mᵨ=0.05, Tᵨ=0.25, aspect=8)),
  ("deep, mᵨ=Tᵨ=0", (kh=3.0, mᵨ=0.0, Tᵨ=0.0, aspect=2)),
  ("shallow, mᵨ=Tᵨ=0", (kh=0.3, mᵨ=0.0, Tᵨ=0.0, aspect=8)),
  ("deep, FreeSurface βₕ=0.5",
   (kh=3.0, aspect=2, model=:free_surface, βₕ=0.5)),
  ("deep, FreeSurface βₕ=1",
   (kh=3.0, aspect=2, model=:free_surface, βₕ=1.0)),
  ("shallow, FreeSurface βₕ=0.5",
   (kh=0.3, aspect=8, model=:free_surface, βₕ=0.5)),
)

function _print_table(label, result)
  @printf("\n%s, order %d (kh = %.2f, mᵨ = %.3g m, Tᵨ = %.3g m³/s²)\n",
          label, result.order, result.kh, result.mᵨ, result.Tᵨ)
  println("  nx   ndofs   ω_h [rad/s]         ω_exact             ",
          "rel. error     rate    mode frac.")
  for (i, r) in enumerate(result.runs)
    rate = i == 1 ? "   -  " : @sprintf("%6.3f", result.rates[i-1])
    @printf("%4d  %6d  %.14f  %.14f  %+.4e  %s  %.12f\n",
            result.levels[i], r.ndofs, r.ω, r.ω_exact, r.relative_error,
            rate, r.mode_fraction)
  end
end

if abspath(PROGRAM_FILE) == @__FILE__
  for order in (1, 2)
    levels = order == 1 ? (8, 16, 32, 64, 128) : (8, 16, 32, 64)
    for (label, kwargs) in DISPERSION_CASES
      result = membrane_dispersion_convergence(; kwargs..., levels, order)
      _print_table(label, result)
    end
  end
end
