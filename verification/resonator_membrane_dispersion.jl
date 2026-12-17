isdefined(@__MODULE__, :membrane_condensed_operator) ||
  include(joinpath(@__DIR__, "membrane_dispersion_convergence.jl"))

# Dispersion of free waves under a floating membrane carrying a uniform
# field of mass-spring(-damper) resonators, in a 2D periodic cell.
#
# Model (time factor exp(-iωt), surface at z = h, flat bottom at z = 0;
# every surface equation divided by the water density ρw):
#   Δϕ = 0 in Ω,  ∂zϕ = 0 at z = 0,  ∂ₜη = ∂zϕ at z = h,
#   mᵨ ∂ₜₜη − Tᵨ ∂ₓₓη + g η + ∂ₜϕ + (nK/ρw)(η − q) + (nC/ρw)(∂ₜη − ∂ₜq) = 0,
#   (nM/ρw) ∂ₜₜq + (nK/ρw)(q − η) + (nC/ρw)(∂ₜq − ∂ₜη) = 0,
# with M, K, C per resonator and n resonators per unit length.
# The resonator row gives q = (K − iωC)/(K − iωC − ω²M) η; inserting it in
# the membrane row and separating variables as for the bare membrane gives,
# with λ = ω², t = tanh kh, μ = nM/ρw and (undamped) λr = K/M,
#   F(λ) = λ (1 + mᵨ k t + μ k t λr/(λr − λ)) − (g k + Tᵨ k³) t = 0.
# The derivation is in verification_catalogue.md ("Resonator-loaded
# membrane dispersion relation").

"""
    resonator_dispersion_function(λ, k, h; g=9.81, mᵨ, Tᵨ, μ, λr)

`F(λ)` above: the undamped dispersion function of the resonator-loaded
floating membrane at `λ = ω²` [rad²/s²], with `μ = nM/ρw` [m] and
`λr = K/M` [rad²/s²]. `F` is strictly increasing on `(0, λr)` and on
`(λr, ∞)`, with `F(0) < 0`, `F → +∞` as `λ → λr⁻` and `F → −∞` as
`λ → λr⁺`.
"""
function resonator_dispersion_function(λ, k, h; g=9.81, mᵨ, Tᵨ, μ, λr)
  t = tanh(k * h)
  λ * (1 + mᵨ * k * t + μ * k * t * λr / (λr - λ)) - (g * k + Tᵨ * k^3) * t
end

"""
    resonator_dispersion_exact(k, h; g=9.81, mᵨ, Tᵨ, μ, λr, branch) -> ω

Angular frequency [rad/s] of the `branch = :lower` (`ω < √λr`) or
`branch = :upper` (`ω > √λr`) root of [`resonator_dispersion_function`](@ref),
by bisection in `λ` on the brackets `(0, λr)` and `(λr, S)`. `S` is the
sum of the two roots of the quadratic obtained by clearing the
denominator,
`(1 + a) λ² − ((1 + a + b) λr + Ω²) λ + Ω² λr = 0`
(`a = mᵨ k t`, `b = μ k t`, `Ω² = (g k + Tᵨ k³) t`); both roots are
positive, so the upper root is below `S`. The endpoints are never
evaluated. Bisection stops when the bracket is within `4 eps` of `λ`.
"""
function resonator_dispersion_exact(k, h; g=9.81, mᵨ, Tᵨ, μ, λr, branch)
  t = tanh(k * h)
  a, b, Ω² = mᵨ * k * t, μ * k * t, (g * k + Tᵨ * k^3) * t
  lo, hi = branch === :lower ? (0.0, λr) :
           branch === :upper ? (λr, ((1 + a + b) * λr + Ω²) / (1 + a)) :
           throw(ArgumentError("branch must be :lower or :upper"))
  F(λ) = resonator_dispersion_function(λ, k, h; g, mᵨ, Tᵨ, μ, λr)
  for _ in 1:2000
    mid = (lo + hi) / 2
    (mid == lo || mid == hi || hi - lo <= 4eps(mid)) && break
    F(mid) < 0 ? (lo = mid) : (hi = mid)
  end
  sqrt((lo + hi) / 2)
end

"""
    resonator_dispersion_quadratic(k, h; g=9.81, mᵨ, Tᵨ, μ, λr)
        -> (ω_lower, ω_upper)

Both branches from the closed-form roots of the cleared quadratic of
[`resonator_dispersion_exact`](@ref), in the cancellation-free form
(larger root by the stable formula, smaller root from the product
`Ω² λr/(1 + a)`). An independent algebraic route to the same roots.
"""
function resonator_dispersion_quadratic(k, h; g=9.81, mᵨ, Tᵨ, μ, λr)
  t = tanh(k * h)
  a, b, Ω² = mᵨ * k * t, μ * k * t, (g * k + Tᵨ * k^3) * t
  A, B, C = 1 + a, (1 + a + b) * λr + Ω², Ω² * λr
  λ₊ = (B + sqrt(B^2 - 4A * C)) / (2A)
  (sqrt(C / (A * λ₊)), sqrt(λ₊))
end

"""
    resonator_decay_rate(k, h; g=9.81, mᵨ, Tᵨ, μ, λr, ζ, ω₀) -> γ

First-order (small dashpot) decay rate `γ = −Im ω` [1/s] of the branch of
undamped frequency `ω₀` when the resonators have damping ratio
`ζ = C/(2√(KM))`. With `Kc = K − iωC` the dispersion function is
`ω²(1 + a + b Kc/(Kc − ω²M)) − Ω²`; implicit differentiation at `C = 0`
gives `δω = −i C b ω⁴ M / (2[(1 + a)(K − ω²M)² + b K²])`, i.e., per unit
`M`,

    γ = ζ √λr b ω₀⁴ / ((1 + a)(λr − ω₀²)² + b λr²).

Conjugation maps roots at `C` to roots at `−C` and the root is simple,
so `ω(−C) = conj ω(C)`: `Im ω` is odd in `C` and the relative remainder
is `O(ζ²)`.
"""
function resonator_decay_rate(k, h; g=9.81, mᵨ, Tᵨ, μ, λr, ζ, ω₀)
  t = tanh(k * h)
  a, b = mᵨ * k * t, μ * k * t
  ζ * sqrt(λr) * b * ω₀^4 / ((1 + a) * (λr - ω₀^2)^2 + b * λr^2)
end

# B-orthogonal projection fraction of y onto span(V).
function _subspace_fraction(y, B, V)
  BV = B * V
  w = BV' * y
  real(w' * ((V' * BV) \ w)) / real(y' * B * y)
end

"""
    resonator_membrane_dispersion(; wavelength=1.0, kh, mᵨ, Tᵨ, g=9.81,
                                   M, K, n=1.0, ρw=1025.0, nx, ny, order)

Lower- and upper-branch discrete frequencies of the `k = 2π/wavelength`
mode of the production `PotentialFlow` + `Membrane` + `ResonatorField`
(undamped) frequency-domain operator on the periodic cell of
`membrane_condensed_operator`, with the field after the membrane on `:Γη`.
The two modes are the eigenvectors of the symmetric reduced pencil with
the largest `Mr`-weighted projection onto span{cos kx, sin kx} in `η` and
in `q`; the pair degeneracy (cos and sin) is resolved by taking the
smallest and largest eigenvalue among the four best-captured modes.
"""
function resonator_membrane_dispersion(; wavelength=1.0, kh, mᵨ, Tᵨ,
                                         g=9.81, M, K, n=1.0, ρw=1025.0,
                                         nx, ny, order)
  fe = PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64})
  field = P.ResonatorField(M=M, K=K, C=0.0, n=n, ρw=ρw, fe=fe,
                           space_domain_symbol=:Γη)
  op = membrane_condensed_operator(; wavelength, kh, mᵨ, Tᵨ, g, nx, ny,
                                     order, extra_entities=(field,))
  Kr, Mr = op.Kr, op.Mr
  asymmetry = max(_relative_asymmetry(Kr), _relative_asymmetry(Mr))
  F = eigen(Symmetric((Kr + Kr') / 2), Symmetric((Mr + Mr') / 2))
  minimum(F.values) > 0 || error("non-positive reduced eigenvalue")
  V = hcat(op.basis[op.host]..., op.basis[P.variable_symbol(field)]...)
  B = Symmetric(Mr)
  fractions = [_subspace_fraction(F.vectors[:, j], B, V)
               for j in axes(F.vectors, 2)]
  best = partialsortperm(fractions, 1:4, rev=true)
  ωs = sqrt.(F.values)
  lower, upper = best[argmin(ωs[best])], best[argmax(ωs[best])]
  μ, λr = n * M / ρw, K / M
  ω_exact = map((:lower, :upper)) do branch
    resonator_dispersion_exact(op.k, op.h; g, mᵨ, Tᵨ, μ, λr, branch)
  end
  ω_h = (ωs[lower], ωs[upper])
  (; ω=ω_h, ω_exact, relative_error=(ω_h .- ω_exact) ./ ω_exact,
     mode_fraction=(fractions[lower], fractions[upper]),
     fifth_fraction=partialsort(fractions, 5, rev=true),
     quadratic_defect=op.quadratic_defect,
     zero_blocks=max(op.zero_blocks, op.structural_damping),
     antisymmetry=op.antisymmetry, asymmetry, k=op.k, h=op.h, μ, λr,
     ndofs=op.ndofs)
end

"""
    resonator_membrane_damped(; wavelength=1.0, kh, mᵨ, Tᵨ, g=9.81, M, K,
                               ζ, n=1.0, ρw=1025.0, nx, ny, order)

Complex frequencies of the production operator with a damped field
(`C = 2ζ√(KM)`): the quadratic eigenproblem
`(Kr − iω Cr − ω² Mr) x = 0`, linearised with `s = −iω` as
`[0 I; −Kr −Cr] y = s [I 0; 0 Mr] y` and solved densely. Returns every
`ω = i s`, and the lower and upper `k`-mode branches identified as in
[`resonator_membrane_dispersion`](@ref) through the displacement part of
the eigenvectors.
"""
function resonator_membrane_damped(; wavelength=1.0, kh, mᵨ, Tᵨ, g=9.81, M,
                                     K, ζ, n=1.0, ρw=1025.0, nx, ny, order)
  fe = PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64})
  C = 2ζ * sqrt(K * M)
  field = P.ResonatorField(M=M, K=K, C=C, n=n, ρw=ρw, fe=fe,
                           space_domain_symbol=:Γη)
  op = membrane_condensed_operator(; wavelength, kh, mᵨ, Tᵨ, g, nx, ny,
                                     order, extra_entities=(field,))
  Kr, Mr, Cr = op.Kr, op.Mr, op.Cr
  m = size(Kr, 1)
  Id, O = Matrix(1.0I, m, m), zeros(m, m)
  E = eigen([O Id; -Kr -Cr], [Id O; O Mr])
  ωs = im .* E.values
  V = hcat(op.basis[op.host]..., op.basis[P.variable_symbol(field)]...)
  B = Symmetric(Mr)
  positive = findall(ω -> real(ω) > 0, ωs)
  fractions = [_subspace_fraction(E.vectors[1:m, j], B, V)
               for j in positive]
  best = positive[partialsortperm(fractions, 1:4, rev=true)]
  lower = best[argmin(real.(ωs[best]))]
  upper = best[argmax(real.(ωs[best]))]
  (; ωs, ω=(ωs[lower], ωs[upper]), k=op.k, h=op.h, μ=n * M / ρw,
     λr=K / M, damping_symmetry=_relative_asymmetry(Cr),
     damping_min_eigenvalue=eigmin(Symmetric((Cr + Cr') / 2)) /
                            max(opnorm(Cr), floatmin()))
end

"""
    resonator_dispersion_convergence(; kh, mᵨ, Tᵨ, M, K, n=1.0, levels,
                                      order, aspect)

Both branch errors on nested meshes `nx ∈ levels`, `ny = max(1, nx ÷
aspect)`, and observed rates in the mesh size.
"""
function resonator_dispersion_convergence(; kh, mᵨ, Tᵨ, M, K, n=1.0,
                                            levels=(8, 16, 32), order=1,
                                            aspect=2)
  runs = map(levels) do nx
    resonator_membrane_dispersion(; kh, mᵨ, Tᵨ, M, K, n, nx,
                                    ny=max(1, nx ÷ aspect), order)
  end
  errors = [[r.relative_error[i] for r in runs] for i in 1:2]
  (; levels=collect(levels), runs, errors,
     rates=[_rates(e, levels) for e in errors], order, kh, M, K, n)
end

"""
    resonator_host_coefficients(ω_lower, ω_upper, k, h; μ, λr)
        -> (; A, Ω²)

The two host coefficients `A` (inertia per unit `k t`, i.e.
`1/(k t) + mᵨ`) and `Ω²` (stiffness per unit `k t`, i.e. `g + Tᵨ k²`)
that make both given frequencies roots of
`λ (A + μ λr/(λr − λ)) = Ω²`: two linear equations in `(A, Ω²)`.
Applied to discrete frequencies, they are the discrete host Rayleigh
quotients, since the resonator terms of the discrete operator are exact
for a common Fourier mode of `η` and `q`.
"""
function resonator_host_coefficients(ω_lower, ω_upper, k, h; μ, λr)
  λ₁, λ₂ = ω_lower^2, ω_upper^2
  r(λ) = μ * λr / (λr - λ)
  A = (λ₂ * r(λ₂) - λ₁ * r(λ₁)) / (λ₁ - λ₂)
  (; A, Ω²=λ₁ * (A + r(λ₁)))
end

# Cases of the full sweep. M is in kg per resonator, n = 1 /m, ρw = 1025,
# so μ = nM/ρw = 0.05 m. ωr = 10 rad/s is near the bare-membrane frequency
# (9.68 rad/s deep, k = 2π) and hybridises the branches; ωr = 5 and
# ωr = 20 put the lower and the upper branch, respectively, close to the
# resonance.
const RESONATOR_DISPERSION_CASES = (
  ("deep, ωr = 10", (kh=3.0, M=51.25, K=51.25 * 100, aspect=2)),
  ("deep, ωr = 5", (kh=3.0, M=51.25, K=51.25 * 25, aspect=2)),
  ("deep, ωr = 20", (kh=3.0, M=51.25, K=51.25 * 400, aspect=2)),
  ("shallow, ωr = 3", (kh=0.3, M=51.25, K=51.25 * 9, aspect=8)),
)

function _print_resonator_table(label, result)
  @printf("\n%s, order %d (kh = %.2f, μ = %.3g m, ωr = %.4g rad/s)\n",
          label, result.order, result.kh, result.n * result.M / 1025,
          sqrt(result.K / result.M))
  println("  nx   ndofs  ω₋_h          ω₋            rel. err.    rate  ",
          " ω₊_h          ω₊            rel. err.    rate   min frac.")
  for (i, r) in enumerate(result.runs)
    rate(b) = i == 1 ? "  -   " : @sprintf("%6.3f", result.rates[b][i-1])
    @printf("%4d  %6d  %.10f  %.10f  %+.4e %s  %.10f  %.10f  %+.4e %s  %.10f\n",
            result.levels[i], r.ndofs, r.ω[1], r.ω_exact[1],
            r.relative_error[1], rate(1), r.ω[2], r.ω_exact[2],
            r.relative_error[2], rate(2), minimum(r.mode_fraction))
  end
end

if abspath(PROGRAM_FILE) == @__FILE__
  common = (mᵨ=0.05, Tᵨ=0.25)
  for order in (1, 2)
    levels = order == 1 ? (8, 16, 32, 64, 128) : (4, 8, 16, 32, 64)
    for (label, kwargs) in RESONATOR_DISPERSION_CASES
      result = resonator_dispersion_convergence(; common..., kwargs...,
                                                  levels, order)
      _print_resonator_table(label, result)
    end
  end
  println("\nDamped field, deep, ωr = 10, P2, nx = 16: −Im ω vs first order")
  for ζ in (1e-3, 1e-2, 5e-2)
    d = resonator_membrane_damped(; kh=3.0, common..., M=51.25,
                                    K=51.25 * 100, ζ, nx=16, ny=8, order=2)
    for (i, branch) in enumerate((:lower, :upper))
      ω₀ = resonator_dispersion_exact(d.k, d.h; common..., μ=d.μ, λr=d.λr,
                                      branch)
      γ = resonator_decay_rate(d.k, d.h; common..., μ=d.μ, λr=d.λr, ζ, ω₀)
      @printf("  ζ = %.0e  %s  Re ω_h = %.10f  −Im ω_h = %.6e  γ₁ = %.6e",
              ζ, branch, real(d.ω[i]), -imag(d.ω[i]), γ)
      @printf("  ratio − 1 = %+.3e  max Im ω = %+.2e\n",
              -imag(d.ω[i]) / γ - 1, maximum(imag, d.ωs))
    end
  end
end
