using Test

include(joinpath(@__DIR__, "..", "..", "verification",
                 "membrane_dispersion_convergence.jl"))

# Verification: dispersion relation of the production PotentialFlow +
# Membrane (and PotentialFlow + FreeSurface) frequency-domain operator on a
# periodic cell, against the closed form
#   ω² (1 + mᵨ k tanh kh) = (g k + Tᵨ k³) tanh kh.
# Derivation, error budget and the full sweep: verification_catalogue.md,
# "Membrane–fluid dispersion relation".

function _check_operator_structure(r)
  # A(ω) = K - iωC - ω²M exactly; A(3) reproduced from A(1), A(2).
  @test r.quadratic_defect < 1e-13
  # Blocks the derivation requires to vanish are exactly zero.
  @test r.zero_blocks == 0
  # Kinematic coupling ∫(v ϕₜ - w ηₜ): antisymmetric off-diagonal blocks.
  @test r.antisymmetry < 1e-14
  # Condensed problem symmetric up to roundoff.
  @test r.asymmetry < 1e-12
  # The selected eigenvector is the cos/sin(kx) mode. Its deficit from 1 is
  # the squared distance between the discrete eigenvector and the nodal
  # cos/sin interpolant, O(h^(2p+2)) (≤ 3e-9 observed); any other mode is
  # orthogonal to it and captures at most the complementary fraction.
  @test r.mode_fraction > 0.999
end

@testset "Verification: membrane dispersion relation" begin
  @testset "$label, P$order" for (label, kh, order, levels, aspect,
                                   max_error) in (
      ("deep kh=3", 3.0, 1, (8, 16, 32), 2, 2.5e-3),
      ("shallow kh=0.3", 0.3, 1, (8, 16, 32), 8, 3.0e-3),
      ("deep kh=3", 3.0, 2, (4, 8, 16), 2, 1.0e-4))
    result = membrane_dispersion_convergence(; kh, mᵨ=0.05, Tᵨ=0.25,
                                               levels, order, aspect)
    foreach(_check_operator_structure, result.runs)
    # Conforming Galerkin, exact quadrature, nested meshes: min–max gives
    # ω_h ≥ ω and monotone decrease under refinement.
    @test all(>(0), result.errors)
    @test all(<(0), diff(result.errors))
    # Eigenvalue error O(h^(2p)) for an analytic eigenfunction.
    @test all(>(2order - 0.25), result.rates)
    @test abs(result.rates[end] - 2order) < 0.03 * order
    @test result.errors[end] < max_error
  end

  @testset "free-surface limit mᵨ = Tᵨ = 0, kh=$kh" for (kh, aspect) in
      ((3.0, 2), (0.3, 8))
    nx, order = 16, 1
    ny = nx ÷ aspect
    membrane = membrane_dispersion_frequency(; kh, mᵨ=0.0, Tᵨ=0.0, nx, ny,
                                               order)
    _check_operator_structure(membrane)
    k = 2π
    @test membrane.ω_exact ≈ sqrt(9.81 * k * tanh(kh)) rtol = 1e-14
    @test 0 < membrane.relative_error < 1e-2
    # The FreeSurface path must give the same discrete eigenvalue for any
    # βₕ (consistency, not an independent oracle: see the catalogue).
    for βₕ in (0.5, 1.0)
      surface = free_surface_dispersion_frequency(; kh, βₕ, nx, ny, order)
      _check_operator_structure(surface)
      @test surface.ω ≈ membrane.ω rtol = 1e-10
    end
  end
end
