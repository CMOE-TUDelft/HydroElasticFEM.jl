using Test

include(joinpath(@__DIR__, "..", "..", "verification",
                 "resonator_membrane_dispersion.jl"))

# Verification: dispersion relation of the production PotentialFlow +
# Membrane + ResonatorField frequency-domain operator on a periodic cell,
# against the independently derived relation (λ = ω², t = tanh kh,
# μ = nM/ρw, λr = K/M)
#   λ (1 + mᵨ k t + μ k t λr/(λr − λ)) = (g k + Tᵨ k³) t,
# solved by bisection on the brackets (0, λr) and (λr, S).
# Derivation, error budget and the full sweep: verification_catalogue.md,
# "Resonator-loaded membrane dispersion relation".

const LR_DEEP = (kh=3.0, mᵨ=0.05, Tᵨ=0.25)
const LR_M = 51.25                 # kg; with n = 1 /m, μ = nM/ρw = 0.05 m

function _check_resonator_structure(r)
  @test r.quadratic_defect < 1e-13
  # Zero blocks of the derivation; the undamped field adds no dashpot.
  @test r.zero_blocks == 0
  @test r.antisymmetry < 1e-14
  @test r.asymmetry < 1e-12
  # The two selected modes lie in span{cos kx, sin kx} for both η and q
  # (deficit O(h^(2p+2))), and the k-sector holds four modes (two
  # branches × cos/sin): the fifth best-captured mode is orthogonal to it.
  @test all(>(0.999), r.mode_fraction)
  @test r.fifth_fraction < 1e-3
end

@testset "Verification: resonator-loaded membrane dispersion" begin
  k, h = 2π, LR_DEEP.kh / 2π
  t = tanh(k * h)
  A′ = 1 / (k * t) + LR_DEEP.mᵨ          # host inertia per unit k t
  Ω′² = 9.81 + LR_DEEP.Tᵨ * k^2          # host stiffness per unit k t

  @testset "oracle: bisection equals the cleared quadratic" begin
    for λr in (25.0, 100.0, 400.0, 4e4), μ in (5e-7, 0.05)
      ωq = resonator_dispersion_quadratic(k, h; LR_DEEP.mᵨ, LR_DEEP.Tᵨ, μ,
                                          λr)
      for (i, branch) in enumerate((:lower, :upper))
        ω = resonator_dispersion_exact(k, h; LR_DEEP.mᵨ, LR_DEEP.Tᵨ, μ, λr,
                                       branch)
        @test ω ≈ ωq[i] rtol = 1e-13
        @test (branch === :lower) == (ω^2 < λr)
      end
    end
  end

  # Both branches, three nested meshes. ωr = 10 hybridises the branches
  # (bare membrane: 9.68 rad/s); ωr = 5 and ωr = 20 put the lower and the
  # upper branch near the resonance, where the frequency error is
  # attenuated by χ = A′/(A′ + μ λr²/(λr − λ)²) (0.025 and 0.26).
  @testset "ωr = $(round(Int, sqrt(λr))), P$order" for (λr, order, levels,
                                                         max_error) in (
      (100.0, 1, (8, 16, 32), (1.5e-3, 1.5e-3)),
      (100.0, 2, (4, 8, 16), (2e-5, 2e-5)),
      (25.0, 1, (8, 16, 32), (1.5e-4, 2.5e-3)),
      (400.0, 1, (8, 16, 32), (2.5e-3, 5e-4)))
    result = resonator_dispersion_convergence(; LR_DEEP..., M=LR_M,
                                                K=LR_M * λr, levels, order)
    foreach(_check_resonator_structure, result.runs)
    for b in 1:2
      # Eigenvalue error O(h^(2p)) for an analytic eigenfunction.
      @test all(>(2order - 0.25), result.rates[b])
      @test abs(result.rates[b][end] - 2order) < 0.03 * order
      @test abs(result.errors[b][end]) < max_error[b]
    end
  end

  bare = membrane_dispersion_frequency(; LR_DEEP.kh, LR_DEEP.mᵨ, LR_DEEP.Tᵨ,
                                         nx=16, ny=8, order=1)

  @testset "error propagation near resonance, ωr = $(round(Int, sqrt(λr)))" for
      λr in (25.0, 100.0, 400.0)
    r = resonator_membrane_dispersion(; LR_DEEP..., M=LR_M, K=LR_M * λr,
                                        nx=16, ny=8, order=1)
    # P1 on a uniform periodic mesh: every reduced block is circulant, so
    # η and q of a discrete k-mode are the same Fourier mode and the
    # resonator terms are exact. Both discrete branches then solve the
    # relation with discrete host coefficients (A′_h, Ω′²_h), which must
    # reproduce the bare-membrane discrete frequency Ω′_h/√A′_h.
    host = resonator_host_coefficients(r.ω..., k, h; r.μ, r.λr)
    @test sqrt(host.Ω² / host.A) ≈ bare.ω rtol = 1e-10
    # First-order sensitivity: δλ = (δΩ′² − λ δA′)/(A′ + μλr²/(λr − λ)²);
    # the remainder is second order in the host error (≤ 1e-2 here).
    δA, δΩ² = host.A - A′, host.Ω² - Ω′²
    for (i, ω) in enumerate(r.ω_exact)
      λ = ω^2
      predicted = (δΩ² - λ * δA) /
                  (2λ * (A′ + r.μ * r.λr^2 / (r.λr - λ)^2))
      @test r.relative_error[i] ≈ predicted rtol = 0.05
    end
  end

  @testset "no band gap under fluid loading" begin
    # Without the fluid there is no real k where λ m_eff < g, which
    # includes m_eff(λ) = mᵨ + μλr/(λr − λ) < 0, i.e.
    # λr < λ < λr(1 + μ/mᵨ). With it (and Tᵨ > 0),
    # G(k) = λ/(k tanh kh) + λ m_eff − g − Tᵨk² decreases strictly from
    # +∞ to −∞, so every ω ≠ ωr has exactly one real k. These upper
    # branches lie inside that interval and are propagating FE modes.
    for λr in (100.0, 400.0)
      r = resonator_membrane_dispersion(; LR_DEEP..., M=LR_M, K=LR_M * λr,
                                          nx=16, ny=8, order=1)
      λ₊ = r.ω_exact[2]^2
      @test λr < λ₊ < λr * (1 + r.μ / LR_DEEP.mᵨ)
      @test LR_DEEP.mᵨ + r.μ * λr / (λr - λ₊) < 0
      @test abs(r.relative_error[2]) < 1e-2
    end
  end

  @testset "limit n → 0: bare membrane and free resonator" begin
    λr, n = 400.0, 1e-5                        # μ = 5e-7 m
    r = resonator_membrane_dispersion(; LR_DEEP..., M=LR_M, K=LR_M * λr, n,
                                        nx=16, ny=8, order=1)
    _check_resonator_structure(r)
    λ₀ = Ω′² / A′
    # First order in μ: δω₋/ω₋ = −μλr/(2A′(λr − λ₀)),
    # (ω₊ − ωr)/ωr = μλr/(2(λr A′ − Ω′²)). Remainder O(μ) relative; the
    # discrete shift also carries the FE error of A′, Ω′² (≤ 1e-2).
    shift₋ = -r.μ * λr / (2A′ * (λr - λ₀))
    shift₊ = r.μ * λr / (2 * (λr * A′ - Ω′²))
    @test r.ω_exact[1] / bare.ω_exact - 1 ≈ shift₋ rtol = 1e-4
    @test r.ω_exact[2] / sqrt(λr) - 1 ≈ shift₊ rtol = 1e-4
    @test r.ω[1] / bare.ω - 1 ≈ shift₋ rtol = 0.05
    @test r.ω[2] / sqrt(λr) - 1 ≈ shift₊ rtol = 0.05
  end

  @testset "limit K → ∞: rigidly attached mass" begin
    λr = 4e4                                   # ωr = 200 rad/s
    r = resonator_membrane_dispersion(; LR_DEEP..., M=LR_M, K=LR_M * λr,
                                        nx=16, ny=8, order=1)
    _check_resonator_structure(r)
    μ = r.μ
    rigid = membrane_dispersion_frequency(; LR_DEEP.kh, mᵨ=LR_DEEP.mᵨ + μ,
                                            LR_DEEP.Tᵨ, nx=16, ny=8,
                                            order=1)
    # λ(A′ + μ + μλ/(λr − λ)) = Ω′²: first order in λ/λr,
    # δω₋/ω₋ = −μλ₀/(2λr(A′ + μ)) with λ₀ = Ω′²/(A′ + μ). Remainder
    # O(λ₀/λr) = 2e-3 relative.
    λ₀ = Ω′² / (A′ + μ)
    shift = -μ * λ₀ / (2λr * (A′ + μ))
    @test r.ω_exact[1] / rigid.ω_exact - 1 ≈ shift rtol = 1e-2
    @test r.ω[1] / rigid.ω - 1 ≈ shift rtol = 0.05
  end

  @testset "damped field: passivity and small-ζ decay rate" begin
    ζ = 1e-3
    d = resonator_membrane_damped(; LR_DEEP..., M=LR_M, K=LR_M * 100.0, ζ,
                                    nx=16, ny=8, order=2)
    # n C/ρw ∫(q̇ − η̇)(ξ − v): symmetric positive semidefinite dashpot, so
    # with Kr, Mr positive definite, Re s ≤ 0 for s = −iω. Equality needs
    # q ≡ η, and then the resonator row gives λ μ M_Γ q = 0, i.e. λ = 0,
    # which Kr positive definite (g > 0) excludes. Hence Im ω < 0.
    @test d.damping_symmetry < 1e-14
    @test d.damping_min_eigenvalue > -1e-14
    @test maximum(imag, d.ωs) < 0
    # −Im ω against the first-order rate γ (resonator_decay_rate). Budget:
    # O(ζ²) remainder ≈ 1e-6 + FE error of ω (≈ 1e-5, P2, nx = 16) times
    # the sensitivity of γ to the host coefficients (≤ 10).
    for (i, branch) in enumerate((:lower, :upper))
      ω₀ = resonator_dispersion_exact(d.k, d.h; LR_DEEP.mᵨ, LR_DEEP.Tᵨ,
                                      d.μ, d.λr, branch)
      γ = resonator_decay_rate(d.k, d.h; LR_DEEP.mᵨ, LR_DEEP.Tᵨ, d.μ, d.λr,
                               ζ, ω₀)
      @test -imag(d.ω[i]) ≈ γ rtol = 5e-4
    end
  end
end
