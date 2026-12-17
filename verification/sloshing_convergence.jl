# Sloshing eigenfrequencies of a closed rectangular tank, computed from the
# production PotentialFlow + FreeSurface frequency-domain operator that
# `build_problem` assembles, against the closed form
#   ω² = g k tanh(k h),  k = π √((m/L)² + (n/W)²)
# (2D: n = 0). Derivation, βₕ argument, error budget and tables:
# verification_catalogue.md, "Sloshing in a closed rectangular tank".
#
# Run the full sweep with
#   julia --project=. -O1 verification/sloshing_convergence.jl

module SloshingVerification

using Gridap
using LinearAlgebra
using SparseArrays
using Printf

import HydroElasticFEM.Geometry as D
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Physics as P
import HydroElasticFEM.Simulation as SM

export sloshing_exact, sloshing_modes, sloshing_convergence

"""
    sloshing_exact(L, h; W=nothing, nmodes, g=9.81) -> Vector

The `nmodes` lowest non-zero sloshing modes of a closed rectangular tank of
length `L` [m], width `W` [m] (`nothing` in 2D) and still-water depth `h`
[m] with flat bottom and vertical walls, as named tuples
`(ω, k, m, n)`: angular frequency [rad/s], wavenumber [1/m] and mode
numbers along x and y. Free-surface trace `cos(mπx/L) cos(nπy/W)`.
"""
function sloshing_exact(L, h; W=nothing, nmodes, g=9.81)
  nmax = nmodes + 1
  pairs = W === nothing ? [(m, 0) for m in 1:nmax] :
          [(m, n) for m in 0:nmax for n in 0:nmax if m + n > 0]
  modes = map(pairs) do (m, n)
    k = W === nothing ? m * π / L : π * hypot(m / L, n / W)
    (; ω=sqrt(g * k * tanh(k * h)), k, m, n)
  end
  sort!(modes; by=x -> x.k)
  k_all = [x.k for x in modes]
  minimum(diff(k_all[1:nmodes+1])) > 1e-8 * k_all[nmodes+1] ||
    error("degenerate modes among the first $nmodes; change L or W")
  modes[1:nmodes]
end

# Real coefficients of the production operator A(ω) = K - iωC - ω²M,
# recovered from A(1) and A(2); A(3) checks that A is exactly quadratic in
# ω with real coefficients.
function _coefficients(tank, entities)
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

function _dof_range(X, fmap, sym)
  i = fmap[sym]
  offset = sum(num_free_dofs(X[j]) for j in 1:i-1; init=0)
  offset+1:offset+num_free_dofs(X[i])
end

_asymmetry(A) = norm(A - A') / max(norm(A), floatmin())

"""
    sloshing_modes(; L=1.0, W=nothing, h=0.5, nx, ny, nz=nothing, order,
                   βₕ=0.5, nmodes, g=9.81) -> NamedTuple

Discrete sloshing frequencies of the production `PotentialFlow` +
`FreeSurface` operator on a closed `TankDomain` (2D when `W` is `nothing`,
mesh `nx × ny`; 3D otherwise, mesh `nx × ny × nz`). All walls and the
bottom carry the natural condition `∂ₙϕ = 0`.

From A(ω) = K - iωC - ω²M the elevation `κ` is condensed (its block
`βₕ g Mκκ` is invertible), then the potential off the free surface, giving
the symmetric pencil `S ϕ = ω² Meff ϕ` on the surface potential DOFs. Mode
`i` of the result is the `(i+1)`-th eigenpair; the first is the constant
potential (ω = 0).
"""
function sloshing_modes(; L=1.0, W=nothing, h=0.5, nx, ny, nz=nothing,
                          order, βₕ=0.5, nmodes, g=9.81)
  dim = W === nothing ? 2 : 3
  tank = dim == 2 ? D.TankDomain(L=L, H=h, nx=nx, ny=ny) :
                    D.TankDomain(L=L, W=W, H=h, nx=nx, ny=ny, nz=nz)
  fe = PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64})
  fluid = P.PotentialFlow(g=g, fe=fe, dim=dim, space_domain_symbol=:Ω)
  surface = P.FreeSurface(g=g, βₕ=βₕ, fe=fe, dim=dim,
                          space_domain_symbol=:Γκ)
  ops = _coefficients(tank, P.PhysicsParameters[fluid, surface])
  X = SM.get_trial_fe_space(ops.problem)
  fmap = SM.get_field_map(ops.problem)
  iϕ = _dof_range(X, fmap, P.variable_symbol(fluid))
  iκ = _dof_range(X, fmap, P.variable_symbol(surface))
  K, C, M = ops.K, ops.C, ops.M

  # Blocks that the weak form leaves empty (no damping zone, no radiation).
  zero_blocks = maximum(norm, (M[iκ, :], M[:, iκ], C[iϕ, iϕ], C[iκ, iκ],
                               K[iϕ, iκ], K[iκ, iϕ]))
  # ∫ βₕ (u ϕₜ - w κₜ): Cκϕ = -Cϕκᵀ.
  antisymmetry = norm(C[iϕ, iκ] + C[iκ, iϕ]') / norm(C[iϕ, iκ])

  # Rows κ: -iω Cκϕ ϕ + Kκκ κ = 0;  rows ϕ: (Kϕϕ - ω²Mϕϕ) ϕ - iω Cϕκ κ = 0.
  # Eliminating κ: Kϕϕ ϕ = ω² (Mϕϕ - Cϕκ Kκκ⁻¹ Cκϕ) ϕ.
  Cϕκ = Matrix(C[iϕ, iκ])
  # Separate surface traces from off-surface roundoff before condensation.
  row_norms = [norm(view(Cϕκ, i, :)) for i in axes(Cϕκ, 1)]
  surf = findall(>(1e-10 * maximum(row_norms)), row_norms)
  intr = setdiff(axes(Cϕκ, 1), surf)
  κ_factor = lu(K[iκ, iκ])
  Ms = Matrix(M[iϕ[surf], iϕ[surf]]) -
       Cϕκ[surf, :] * (κ_factor \ Matrix(C[iκ, iϕ[surf]]))
  # Preserve the full-mass leakage diagnostic without a dense volume matrix.
  mass_norm2 = 0.0
  off_surface_norm2 = 0.0
  for first in 1:64:length(iϕ)
    cols = first:min(first + 63, length(iϕ))
    block = Matrix(M[iϕ, iϕ[cols]]) -
            Cϕκ * (κ_factor \ Matrix(C[iκ, iϕ[cols]]))
    mass_norm2 += sum(abs2, block)
    off_surface_norm2 += sum(abs2, view(block, intr, :))
  end
  off_surface_mass = sqrt(off_surface_norm2 / mass_norm2)
  Kϕ = K[iϕ, iϕ]
  S = Matrix(Kϕ[surf, surf]) -
      Matrix(Kϕ[surf, intr]) * (lu(Kϕ[intr, intr]) \ Matrix(Kϕ[intr, surf]))
  asymmetry = max(_asymmetry(S), _asymmetry(Ms))
  F = eigen(Symmetric((S + S') / 2), Symmetric((Ms + Ms') / 2))
  λ = F.values

  # Free-surface trace of each analytic mode, interpolated at the nodes.
  exact = sloshing_exact(L, h; W, nmodes, g)
  Uϕ = X[fmap[P.variable_symbol(fluid)]]
  trace(m, n) = real(get_free_dof_values(interpolate(
    x -> cos(m * π * x[1] / L) * (dim == 2 ? 1.0 : cos(n * π * x[2] / W)),
    Uϕ)))[surf]
  B = Symmetric(Ms)
  # Fraction of the B-norm of eigenvector i+1 along the trace of mode i.
  fraction(y, c) = (y' * B * c)^2 / ((c' * B * c) * (y' * B * y))
  fractions = [fraction(F.vectors[:, i+1], trace(x.m, x.n))
               for (i, x) in enumerate(exact)]
  ω = sqrt.(max.(λ[2:nmodes+1], 0.0))
  ω_exact = [x.ω for x in exact]
  (; ω, ω_exact, relative_error=(ω .- ω_exact) ./ ω_exact,
     mode_numbers=[(x.m, x.n) for x in exact], fractions,
     null_eigenvalue=λ[1] / λ[2], λ₁=λ[2],
     quadratic_defect=ops.quadratic_defect, zero_blocks, antisymmetry,
     asymmetry, off_surface_mass, n_surface=length(surf),
     n_κ=length(iκ), ndofs=size(K, 1), Meff_surface=Ms)
end

_rates(errors, levels) =
  [log(abs(errors[i] / errors[i+1])) / log(levels[i+1] / levels[i])
   for i in eachindex(errors)[1:end-1]]

"""
    sloshing_convergence(; L=1.0, W=nothing, h=0.5, levels, order, nmodes,
                         βₕ=0.5) -> NamedTuple

Sloshing modes on nested uniform meshes `nx ∈ levels` with square
(2D) or cubic (3D) cells, `ny = nx h/L` in 2D and `ny = nx W/L`,
`nz = nx h/L` in 3D. `errors[i, j]` is the relative error of mode `j` on
level `i`; `rates[i, j]` the observed order between levels `i` and `i+1`.
"""
function sloshing_convergence(; L=1.0, W=nothing, h=0.5, levels, order,
                                nmodes, βₕ=0.5)
  cells(len, nx) = (n = nx * len / L; isinteger(n) && n ≥ 1 ? Int(n) :
                    error("nx = $nx does not give whole cells over $len m"))
  runs = map(levels) do nx
    if W === nothing
      sloshing_modes(; L, h, nx, ny=cells(h, nx), order, βₕ, nmodes)
    else
      sloshing_modes(; L, W, h, nx, ny=cells(W, nx), nz=cells(h, nx),
                       order, βₕ, nmodes)
    end
  end
  errors = reduce(vcat, (r.relative_error' for r in runs))
  rates = reduce(hcat, (_rates(errors[:, j], levels) for j in 1:nmodes))
  (; levels=collect(levels), runs, errors, rates, order, L, W, h,
     mode_numbers=runs[1].mode_numbers)
end

function print_table(label, result)
  dims = result.W === nothing ? @sprintf("L = %g m", result.L) :
         @sprintf("L = %g m, W = %g m", result.L, result.W)
  @printf("\n%s, P%d (%s, h = %g m)\n", label, result.order, dims, result.h)
  @printf("  %4s %6s", "nx", "ndofs")
  for (m, n) in result.mode_numbers
    @printf("  %-19s", result.W === nothing ? "mode $m" : "mode ($m,$n)")
  end
  println()
  for (i, r) in enumerate(result.runs)
    @printf("  %4d %6d", result.levels[i], r.ndofs)
    for j in axes(result.errors, 2)
      rate = i == 1 ? "  -  " : @sprintf("%5.3f", result.rates[i-1, j])
      @printf("  %+.4e (%s)", result.errors[i, j], rate)
    end
    println()
  end
  @printf("  ω_exact [rad/s]:")
  foreach(ω -> @printf(" %.12f", ω), result.runs[1].ω_exact)
  println()
  @printf("  min mode fraction %.12f; max |λ₀/λ₁| %.1e; ",
          minimum(minimum(r.fractions) for r in result.runs),
          maximum(abs(r.null_eigenvalue) for r in result.runs))
  @printf("max quadratic defect %.1e\n",
          maximum(r.quadratic_defect for r in result.runs))
end

# Full sweep: (label, keyword arguments).
const SWEEP = (
  ("2D", (W=nothing, order=1, levels=(8, 16, 32, 64, 128), nmodes=4)),
  ("2D", (W=nothing, order=2, levels=(4, 8, 16, 32, 64), nmodes=4)),
  ("3D", (W=0.75, order=1, levels=(4, 8, 16, 32), nmodes=5)),
  ("3D", (W=0.75, order=2, levels=(4, 8, 16), nmodes=5)),
)

function main()
  for (label, kwargs) in SWEEP
    print_table(label, sloshing_convergence(; kwargs...))
  end
  # βₕ: the condensed surface mass is g⁻¹ M_Γ for every βₕ.
  println("\nβₕ independence of the condensed surface mass, 2D P1 nx = 16:")
  ref = sloshing_modes(; nx=16, ny=8, order=1, βₕ=1.0, nmodes=4)
  for βₕ in (0.1, 0.5, 0.9)
    r = sloshing_modes(; nx=16, ny=8, order=1, βₕ, nmodes=4)
    dM = norm(r.Meff_surface - ref.Meff_surface) / norm(ref.Meff_surface)
    dω = maximum(abs.(r.ω ./ ref.ω .- 1))
    @printf("  βₕ = %.1f: rel. change of Meff %.1e, of ω %.1e\n", βₕ, dM, dω)
  end
end

end # module SloshingVerification

if abspath(PROGRAM_FILE) == @__FILE__
  SloshingVerification.main()
end
