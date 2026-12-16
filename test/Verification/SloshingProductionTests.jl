using Test

include(joinpath(@__DIR__, "..", "..", "verification",
                 "sloshing_convergence.jl"))

using .SloshingVerification

# Verification: sloshing eigenfrequencies of a closed rectangular tank from
# the production PotentialFlow + FreeSurface frequency-domain operator
# assembled by `build_problem`, against the closed form
#   ω² = g k tanh(k h),  k = π √((m/L)² + (n/W)²).
# Derivation, βₕ argument, error budget and the full sweep:
# verification_catalogue.md, "Sloshing in a closed rectangular tank".

function _check_sloshing_operator(r)
  # A(ω) = K - iωC - ω²M exactly; A(3) reproduced from A(1), A(2).
  @test r.quadratic_defect < 1e-13
  # Blocks the weak form leaves empty are exactly zero.
  @test r.zero_blocks == 0
  # ∫ βₕ (u ϕₜ - w κₜ): antisymmetric coupling blocks.
  @test r.antisymmetry < 1e-14
  # κ lives on the whole top boundary, so its DOFs are the surface DOFs
  # of ϕ; the condensed mass has no rows off the surface.
  @test r.n_κ == r.n_surface
  @test r.off_surface_mass < 1e-12
  # Condensed pencil symmetric up to roundoff.
  @test r.asymmetry < 1e-12
  # Pure Neumann Laplacian: one zero eigenvalue (constant potential), all
  # others positive.
  @test abs(r.null_eigenvalue) < 1e-10
  @test r.λ₁ > 0
  # Eigenvector i+1 is the trace of analytic mode i. Its deficit from 1 is
  # O(h^(2p+2)) (≤ 1.3e-4 observed on the coarsest P2 mesh of the sweep).
  @test all(>(0.999), r.fractions)
end

@testset "Verification: closed-tank sloshing, production operator" begin
  # L = 1 m, h = 0.5 m, W = 0.75 m (3D); k₁h = π/2. Thresholds on the
  # finest-level error exceed the observed value by 10–25%: the error is
  # deterministic (direct solvers, exact quadrature), so the margin only
  # absorbs cross-platform roundoff (< 1e-10 relative) and fails a change
  # of the error constant by more than that.
  cases = (
    ("2D", (W=nothing, order=1, levels=(8, 16, 32), nmodes=4),
     [6e-4, 1.8e-3, 4e-3, 7e-3]),
    ("2D", (W=nothing, order=2, levels=(8, 16, 32), nmodes=4),
     [8e-8, 1.2e-6, 6e-6, 2e-5]),
    ("3D", (W=0.75, order=1, levels=(4, 8, 16), nmodes=5),
     [2.3e-3, 3.6e-3, 4e-3, 7.5e-3, 8.2e-3]),
  )
  results = Dict{Tuple{String,Int},Any}()
  @testset "$dim, P$(kw.order)" for (dim, kw, max_error) in cases
    result = sloshing_convergence(; kw...)
    results[(dim, kw.order)] = result
    foreach(_check_sloshing_operator, result.runs)
    p = kw.order
    # Conforming Galerkin, exact quadrature, nested meshes: min–max gives
    # ω_h ≥ ω and monotone decrease under refinement, mode by mode.
    @test all(>(0), result.errors)
    @test all(<(0), diff(result.errors; dims=1))
    # Eigenvalue error O(h^(2p)) for analytic eigenfunctions; asserted for
    # the first three modes.
    rates = result.rates[:, 1:3]
    @test all(>(2p - 0.25), rates)
    @test all(abs.(rates[end, :] .- 2p) .< 0.03p)
    @test all(result.errors[end, :] .< max_error)
    # Well-resolved criterion: every listed mode within 1% on the finest
    # level.
    @test all(result.errors[end, :] .< 1e-2)
  end

  # Q_p elements on a uniform tensor-product mesh: the discrete 3D modes
  # that are constant in y are the 2D discrete modes, so the (1,0) and
  # (2,0) errors on matching meshes equal the 2D mode 1 and 2 errors
  # (consistency between the 2D and 3D paths, not an independent oracle).
  @testset "3D (m,0) modes equal 2D modes" begin
    r2 = results[("2D", 1)]
    r3 = results[("3D", 1)]
    i2 = findfirst(==(8), r2.levels)
    i3 = findfirst(==(8), r3.levels)
    j10 = findfirst(==((1, 0)), r3.mode_numbers)
    j20 = findfirst(==((2, 0)), r3.mode_numbers)
    @test r3.runs[i3].ω[j10] ≈ r2.runs[i2].ω[1] rtol = 1e-10
    @test r3.runs[i3].ω[j20] ≈ r2.runs[i2].ω[2] rtol = 1e-10
  end

  # Condensing κ gives Meff = g⁻¹[(1 − βₕ) M_Γ + βₕ Bᵀ Mκ⁻¹ B] and
  # Bᵀ Mκ⁻¹ B = M_Γ when κ and the trace of ϕ share a space, so the
  # condensed mass and the frequencies do not depend on βₕ (consistency:
  # compares the operator with itself at different βₕ).
  @testset "βₕ drops out" begin
    ref = sloshing_modes(; nx=16, ny=8, order=1, βₕ=0.5, nmodes=4)
    for βₕ in (0.1, 1.0)
      r = sloshing_modes(; nx=16, ny=8, order=1, βₕ, nmodes=4)
      @test r.Meff_surface ≈ ref.Meff_surface rtol = 1e-10
      @test r.ω ≈ ref.ω rtol = 1e-10
    end
  end
end
