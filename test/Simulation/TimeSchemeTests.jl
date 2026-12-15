using Test
using Gridap
using Gridap.ODEs
import HydroElasticFEM
import HydroElasticFEM.Simulation as SM
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.AssemblyContexts as AC
import LinearAlgebra as LA

function _time_test_linear_ode(stiffness, damping, force)
  model = CartesianDiscreteModel((0.0, 1.0), (1,))
  Ω = Triangulation(model)
  dΩ = Measure(Ω, 2)
  V = TestFESpace(Ω, ReferenceFE(lagrangian, Float64, 0), conformity = :L2)
  X = TransientTrialFESpace(V)
  Y = V

  a(t, u, v) = ∫(stiffness * u * v)dΩ
  c(t, uₜ, v) = ∫(damping * uₜ * v)dΩ
  m(t, uₜₜ, v) = ∫(uₜₜ * v)dΩ
  l(t, v) = ∫(force(t) * v)dΩ
  op = TransientLinearFEOperator((a, c, m), l, X, Y;
                                 constant_forms = (true, true, true))
  return op, X
end

function _time_test_samples(op, X, tconfig, u0, u0t, u0tt)
  X₀ = X(tconfig.t₀)
  initial = (
    interpolate_everywhere(u0, X₀),
    interpolate_everywhere(u0t, X₀),
    interpolate_everywhere(u0tt, X₀),
  )
  solver = SM._ode_solver(tconfig, LUSolver())
  samples = Tuple{Float64,Float64}[]
  for (t, u) in solve(solver, op, tconfig.t₀, tconfig.tf, initial)
    push!(samples, (t, only(get_free_dof_values(u))))
  end
  return samples
end

function _average_acceleration_state_samples(samples, u0, u0t, u0tt, Δt)
  times = [0.0; first.(samples)]
  displacements = [u0; last.(samples)]
  velocities = [u0t]
  accelerations = [u0tt]
  for i in eachindex(samples)
    # Average-acceleration Newmark has β = 1/4 and γ = 1/2.
    aₙ₊₁ = 4 / Δt^2 * (
      displacements[i + 1] - displacements[i] - Δt * velocities[i]
    ) - accelerations[i]
    vₙ₊₁ = velocities[i] + Δt / 2 * (accelerations[i] + aₙ₊₁)
    push!(accelerations, aₙ₊₁)
    push!(velocities, vₙ₊₁)
  end
  return times, displacements, velocities, accelerations
end

# Generalized-α on the undamped SDOF ü + ω²u = 0 (Chung & Hulbert 1993,
# J. Appl. Mech. 60:371; the convention of Gridap's GeneralizedAlpha2):
#   (1-αm) aₙ₊₁ + αm aₙ + ω²((1-αf) uₙ₊₁ + αf uₙ) = 0,
#   uₙ₊₁ = uₙ + Δt vₙ + Δt²((1/2-β) aₙ + β aₙ₊₁),
#   vₙ₊₁ = vₙ + Δt((1-γ) aₙ + γ aₙ₊₁),
# with the parameters below.  In the scaled state x = (u, Δt v, Δt² a)
# one step is xₙ₊₁ = A(Ω) xₙ, Ω = ωΔt, and (derivation in the S3-04
# handover; checked with sympy)
#   det(λI - A) ∝ Ω²(λ+ρ∞)³ + (1+ρ∞)²(λ-1)²((2-ρ∞)λ + 2ρ∞ - 1).
function _ga_hand_parameters(ρ∞)
  αf = ρ∞ / (1 + ρ∞)
  αm = (2ρ∞ - 1) / (1 + ρ∞)
  γ = 1 / 2 - αm + αf
  β = (1 - αm + αf)^2 / 4
  return (αf = αf, αm = αm, γ = γ, β = β)
end

function _ga_hand_amplification(ρ∞, Ω)
  αf, αm, γ, β = _ga_hand_parameters(ρ∞)
  D = (1 - αm) + Ω^2 * (1 - αf) * β
  # Row of Δt² aₙ₊₁, from the balance with uₙ₊₁ eliminated.
  a = -[Ω^2, Ω^2 * (1 - αf), αm + Ω^2 * (1 - αf) * (1 / 2 - β)] ./ D
  u = [1.0, 1.0, 1 / 2 - β] .+ β .* a
  v = [0.0, 1.0, 1 - γ] .+ γ .* a
  return permutedims(hcat(u, v, a))
end

# One step of the package-selected integrator from each scaled basis
# state.  Δt = 1 and k = Ω² make the scaled and physical states equal.
function _ga_measured_amplification(ρ∞, Ω)
  op, _ = _time_test_linear_ode(Ω^2, 0.0, t -> 0.0)
  tconfig = PH.TimeConfig(Δt = 1.0, tf = 1.0, ρ∞ = ρ∞)
  solver = SM._ode_solver(tconfig, LUSolver())
  odeop = Gridap.FESpaces.get_algebraic_operator(op)
  A = zeros(3, 3)
  for j in 1:3
    us0 = ntuple(i -> [i == j ? 1.0 : 0.0], 3)
    cache = allocate_odecache(solver, odeop, 0.0, us0)
    state0, cache = ode_start(solver, odeop, 0.0, us0, cache)
    stateF = copy.(state0)
    tF, stateF, cache = ode_march!(
      stateF, solver, odeop, 0.0, state0, cache,
    )
    @assert tF ≈ 1.0
    A[:, j] .= only.(stateF)
  end
  return A
end

_ga_spectral_radius(A) = maximum(abs, LA.eigvals(A))
# Principal root: the eigenvalue in the upper half-plane (Ω small).
_ga_principal_root(A) = argmax(imag, LA.eigvals(A))

@testset "TimeConfig — scheme and αₕ" begin

  @testset "time_integration_parameters" begin
    ga = PH.time_integration_parameters(PH.TimeConfig(Δt = 0.1, tf = 1.0))
    @test (ga.γ, ga.β, ga.αf, ga.αm) == (0.5, 0.25, 0.5, 0.5)
    ga8 = PH.time_integration_parameters(PH.TimeConfig(Δt = 0.1, tf = 1.0, ρ∞ = 0.8))
    @test ga8.γ ≈ 0.5 - ga8.αm + ga8.αf
    nm = PH.time_integration_parameters(PH.TimeConfig(Δt = 0.1, tf = 1.0, scheme = :newmark,
                                                      γ = 0.6, β = 0.3025))
    @test (nm.γ, nm.β, nm.αf, nm.αm) == (0.6, 0.3025, 0.0, 0.0)
    @test_throws AssertionError PH.TimeConfig(Δt = 0.1, tf = 1.0, scheme = :euler)
    @test_throws AssertionError PH.TimeConfig(Δt = 0.1, tf = 1.0, αₕ = :magic)
    @test_throws AssertionError PH.TimeConfig(Δt = NaN, tf = 1.0)
  end

  @testset "stabilization_αₕ matches the hand-written formula" begin
    Δt, g, βₕ = 0.05, 9.81, 0.5
    tc = PH.TimeConfig(Δt = Δt, tf = 1.0, scheme = :newmark)
    @test PH.stabilization_αₕ(tc, g, βₕ) ≈ 0.5 / (0.25 * Δt) / g * (1 - βₕ) / βₕ
  end

  # 2D tank with one damping zone: αₕ is required there
  tank = G.TankDomain(L = 20.0, H = 5.0, nx = 10, ny = 2,
    damping_zones = [G.DampingZone(L = 5.0, x₀ = [15.0, 5.0], domain_symbol = :Γd)])
  trians = G.build_triangulations(tank, G.build_model(tank))
  dom = G.get_integration_domains(trians; degree = 2)
  fe = PH.FESpaceConfig(vector_type = Vector{Float64})
  dz = P.DampingZoneBC(domain = :dΓd_1, μ₁ = (x -> 1.0), μ₂ = (x -> 1.0),
                       η_in = (x -> 0.0), vz_in = (x -> 0.0))
  fs = P.FreeSurface(g = 9.81, βₕ = 0.4, fe = fe)
  pf_dz = P.PotentialFlow(g = 9.81, fe = fe, boundary_conditions = [dz])
  pf = P.PotentialFlow(g = 9.81, fe = fe)
  config = PH.TimeDomainConfig(t₀ = 0.0, tf = 1.0)

  @testset "automatic αₕ in build_time_context" begin
    tc = PH.TimeConfig(Δt = 0.1, tf = 1.0, scheme = :newmark)
    expected = PH.stabilization_αₕ(tc, 9.81, 0.4)

    ctx = SM.build_time_context(dom, P.PhysicsParameters[pf_dz, fs], config, tc)
    @test AC.stabilization_parameter(ctx) ≈ expected

    # no damping zone and αₕ = nothing: free surface stays unstabilised
    ctx = SM.build_time_context(dom, P.PhysicsParameters[pf, fs], config, tc)
    @test !AC.has_stabilization(ctx)

    # :auto opts in without damping zones
    tc_auto = PH.TimeConfig(Δt = 0.1, tf = 1.0, scheme = :newmark, αₕ = :auto)
    ctx = SM.build_time_context(dom, P.PhysicsParameters[pf, fs], config, tc_auto)
    @test AC.stabilization_parameter(ctx) ≈ expected

    # an explicit value wins
    tc_val = PH.TimeConfig(Δt = 0.1, tf = 1.0, αₕ = 1.25)
    ctx = SM.build_time_context(dom, P.PhysicsParameters[pf_dz, fs], config, tc_val)
    @test AC.stabilization_parameter(ctx) == 1.25

    # automatic αₕ needs g and βₕ from a FreeSurface
    @test_throws ErrorException SM.build_time_context(dom, P.PhysicsParameters[pf_dz], config, tc)
  end

  @testset "simulate Newmark agrees with explicit Gridap invocation (consistency)" begin
    Δt, tf = 0.1, 0.5
    inlet = P.PrescribedInletPotentialBC(domain = :dΓin, quantity = :traction,
                                         forcing = (t -> (x -> 0.1 * sin(2t))))
    pf_in = P.PotentialFlow(g = 9.81, fe = fe, boundary_conditions = [inlet, dz])
    physics = P.PhysicsParameters[pf_in, fs]
    tc = PH.TimeConfig(Δt = Δt, tf = tf, scheme = :newmark, γ = 0.5, β = 0.25)
    cfg = PH.TimeDomainConfig(t₀ = 0.0, tf = tf)
    prob = SM.build_problem(tank, physics, cfg; tconfig = tc)
    res = SM.simulate(prob, tc)

    # This reuses the package operator and Gridap integrator; it checks
    # simulate's integration path, not an independent numerical oracle.
    op = SM.get_fe_operator(prob)
    X0 = SM.get_test_fe_space(prob)(0.0)
    ref = solve(Newmark(LUSolver(), Δt, 0.5, 0.25), op, 0.0, tf,
                (zero(X0), zero(X0), zero(X0)))

    nsteps = 0
    for ((t1, u1), (t2, u2)) in zip(res.solution, ref)
      nsteps += 1
      @test t1 ≈ t2
      @test get_free_dof_values(u1) ≈ get_free_dof_values(u2)
    end
    @test nsteps == round(Int, tf / Δt)
    @test maximum(abs, get_free_dof_values(last(collect(res.solution))[2])) > 0
  end

  @testset "transient oscillator references and temporal convergence" begin
    schemes = [
      (:newmark, 1.0),
      (:generalized_alpha, 1.0),
      (:generalized_alpha, 0.5),
    ]

    @testset "zero equilibrium and exact constant acceleration" begin
      for (scheme, ρ∞) in schemes
        ω = 2π
        op, X = _time_test_linear_ode(ω^2, 0.0, t -> 0.0)
        tconfig = PH.TimeConfig(
          Δt = 1 / 16, tf = 1.0, scheme = scheme, ρ∞ = ρ∞,
        )
        equilibrium = _time_test_samples(op, X, tconfig, 0.0, 0.0, 0.0)
        @test all(iszero(last(sample)) for sample in equilibrium)

        op, X = _time_test_linear_ode(0.0, 0.0, t -> 3.0)
        tconfig = PH.TimeConfig(
          Δt = 0.1, tf = 1.0, scheme = scheme, ρ∞ = ρ∞,
        )
        forced = _time_test_samples(op, X, tconfig, 0.0, 0.0, 3.0)
        @test maximum(abs(x - 1.5 * t^2) for (t, x) in forced) < 1e-12
      end
    end

    @testset "undamped oscillator refinement, phase and amplitude" begin
      # Unit mass on one unit cell gives the scalar equation
      # ü + ω²u = 0 exactly, without spatial discretisation error.
      ω = 2π
      Δts = (1 / 16, 1 / 32, 1 / 64, 1 / 128)
      rate(errors) = log.(errors[1:end-1] ./ errors[2:end]) ./ log(2)

      for (scheme, ρ∞) in schemes
        displacement_errors = Float64[]
        phase_errors = Float64[]
        amplitude_errors = Float64[]

        for Δt in Δts
          op, X = _time_test_linear_ode(ω^2, 0.0, t -> 0.0)
          tconfig = PH.TimeConfig(
            Δt = Δt, tf = 1.0, scheme = scheme, ρ∞ = ρ∞,
          )
          samples = _time_test_samples(op, X, tconfig, 1.0, 0.0, -ω^2)
          times = first.(samples)
          values = last.(samples)

          @test last(times) ≈ 1.0
          push!(
            displacement_errors,
            maximum(
              abs(values[i] - cos(ω * times[i])) for i in eachindex(times)
            ),
          )

          i = findfirst(t -> isapprox(t, 0.25; atol = 1e-12), times)
          velocity = (values[i + 1] - values[i - 1]) / (2Δt)
          phase = atan(-velocity / ω, values[i])
          push!(
            phase_errors,
            abs(atan(sin(phase - π / 2), cos(phase - π / 2))),
          )
          push!(amplitude_errors, abs(hypot(values[i], velocity / ω) - 1.0))
        end

        @test all((rate(displacement_errors) .> 1.8) .&
                  (rate(displacement_errors) .< 2.2))
        @test all((rate(phase_errors) .> 1.8) .& (rate(phase_errors) .< 2.2))
        @test all((rate(amplitude_errors) .> 1.8) .&
                  (rate(amplitude_errors) .< 2.2))
      end
    end

    @testset "average-acceleration discrete energy/work balance" begin
      # For generalized-α with ρ∞=1, αf=αm=1/2, γ=1/2, β=1/4.
      # Its midpoint equation is ā + c v̄ + k ū = F̄, while
      # Δu=Δt v̄ and Δv=Δt ā. Multiplying by Δu gives
      # ΔE = F̄ Δu - c Δt v̄² for E=(v²+k u²)/2.
      ω = 2π
      k = ω^2
      Δt = 1 / 16
      damping = 0.5
      force_value = 2.0

      for (scheme, ρ∞) in ((:newmark, 1.0), (:generalized_alpha, 1.0))
        tconfig = PH.TimeConfig(
          Δt = Δt, tf = 1.0, scheme = scheme, ρ∞ = ρ∞,
        )
        op, X = _time_test_linear_ode(k, 0.0, t -> 0.0)
        conservative = _time_test_samples(op, X, tconfig, 1.0, 0.0, -k)
        times, u, v, a = _average_acceleration_state_samples(
          conservative, 1.0, 0.0, -k, Δt,
        )
        energy = 0.5 .* (v .^ 2 .+ k .* u .^ 2)
        @test maximum(abs.(energy .- energy[1])) < 1e-10
        @test maximum(abs.(a .+ k .* u)) < 1e-10

        op, X = _time_test_linear_ode(k, damping, t -> 0.0)
        damped = _time_test_samples(op, X, tconfig, 1.0, 0.0, -k)
        times, u, v, a = _average_acceleration_state_samples(
          damped, 1.0, 0.0, -k, Δt,
        )
        dissipation = sum(
          damping * Δt * ((v[i] + v[i + 1]) / 2)^2
          for i in 1:(length(times) - 1)
        )
        energy = 0.5 .* (v .^ 2 .+ k .* u .^ 2)
        @test energy[end] - energy[1] ≈ -dissipation atol = 1e-10
        @test maximum(abs.(a .+ damping .* v .+ k .* u)) < 1e-10

        tconfig = PH.TimeConfig(
          Δt = 0.1, tf = 1.0, scheme = scheme, ρ∞ = ρ∞,
        )
        op, X = _time_test_linear_ode(k, damping, t -> force_value)
        forced = _time_test_samples(op, X, tconfig, 0.0, 0.0, force_value)
        times, u, v, a = _average_acceleration_state_samples(
          forced, 0.0, 0.0, force_value, tconfig.Δt,
        )
        work = force_value * (u[end] - u[1])
        dissipation = sum(
          damping * tconfig.Δt * ((v[i] + v[i + 1]) / 2)^2
          for i in 1:(length(times) - 1)
        )
        energy = 0.5 .* (v .^ 2 .+ k .* u .^ 2)
        @test energy[end] - energy[1] ≈ work - dissipation atol = 1e-10
        @test maximum(abs.(a .+ damping .* v .+ k .* u .- force_value)) < 1e-10
      end

      op, X = _time_test_linear_ode(k, 0.0, t -> 0.0)
      tconfig = PH.TimeConfig(Δt = 0.5, tf = 1.0, scheme = :newmark)
      coarse = _time_test_samples(op, X, tconfig, 1.0, 0.0, -k)
      @test all(isfinite(last(sample)) for sample in coarse)
    end
  end
end

@testset "generalized-α amplification of ü + ω²u = 0 (verification)" begin
  # Oracle: A(Ω) and its characteristic polynomial derived by hand from
  # the scheme definition (helpers above), and asymptotic expansions of
  # its roots derived from that polynomial.  The measured matrix comes
  # from one step of SM._ode_solver(tconfig, …) on the 1-DOF operator.
  # Floating-point budget: entries of A are O(1) rational functions of Ω
  # evaluated in ≲ 20 operations, so ‖A_meas - A_hand‖∞ ≲ 20ε‖A‖∞; we
  # allow 1e-13 relative (observed ≤ 2e-16).  Eigenvalue rounding is
  # ≲ ε‖A‖/sep² for the near-triple root at large Ω (sep ≈ √3 c Ω^(-2/3),
  # see below), ≤ 1e-12 at Ω = 1e3 (observed 8e-13); this is negligible
  # against every truncation budget below.
  ρ∞s = (0.0, 0.5, 0.8, 1.0)

  @testset "parameter mapping ρ∞ → (αf, αm, γ, β)" begin
    for ρ∞ in ρ∞s
      hand = _ga_hand_parameters(ρ∞)
      tconfig = PH.TimeConfig(Δt = 1.0, tf = 1.0, ρ∞ = ρ∞)
      solver = SM._ode_solver(tconfig, LUSolver())
      @test solver isa GeneralizedAlpha2
      @test all((solver.αf, solver.αm, solver.γ, solver.β) .≈
                (hand.αf, hand.αm, hand.γ, hand.β))
      # αₕ uses the same family parameters as the integrator.
      ph = PH.time_integration_parameters(tconfig)
      @test all((ph.αf, ph.αm, ph.γ, ph.β) .≈
                (hand.αf, hand.αm, hand.γ, hand.β))
    end
  end

  @testset "one package step equals the hand-derived A(Ω)" begin
    for ρ∞ in ρ∞s, Ω in (0.025, 0.05, 0.1, 1.0, 1e2, 1e3)
      A_hand = _ga_hand_amplification(ρ∞, Ω)
      A_meas = _ga_measured_amplification(ρ∞, Ω)
      @test LA.opnorm(A_meas - A_hand, Inf) <=
            1e-13 * LA.opnorm(A_hand, Inf)
    end
  end

  @testset "public solve path is governed by the measured A (consistency)" begin
    # Same package path as simulate (TransientFESolution); checks that
    # the per-step matrix measured above drives the user-facing output.
    Ω, n = 0.5, 20
    x0 = [1.0, 0.3, -0.2]   # deliberately inconsistent a₀ ≠ -ω²u₀
    for ρ∞ in ρ∞s
      op, X = _time_test_linear_ode(Ω^2, 0.0, t -> 0.0)
      tconfig = PH.TimeConfig(Δt = 1.0, tf = n, ρ∞ = ρ∞)
      samples = _time_test_samples(op, X, tconfig, x0...)
      A = _ga_measured_amplification(ρ∞, Ω)
      predicted = [(A^k * x0)[1] for k in 1:n]
      @test length(samples) == n
      # ‖A‖ ≤ 2 here, so n-step rounding stays below n·2ⁿ·ε ≈ 1e-9 in
      # the worst case; observed ~1e-15.  atol = 1e-12 (|u| = O(1)).
      @test maximum(abs.(last.(samples) .- predicted)) < 1e-12
    end
  end

  @testset "ρ(A) → ρ∞ as Ω → ∞" begin
    # Ω²(λ+ρ∞)³ dominates, so all three roots tend to -ρ∞.  Setting
    # λ = -ρ∞ + δ, x = Ω^(-2/3) gives δ³ = (1+ρ∞)⁵(1-ρ∞) x³ + O(x⁴):
    # δ = c x e^(2πik/3) + O(x²), c = (1+ρ∞)^(5/3) (1-ρ∞)^(1/3).  The
    # next term gives, for 0 < ρ∞ < 1,
    #   ρ(A) = ρ∞ + (c/2) x + d₂ x² + O(x³),
    #   d₂ = 3c²/(8ρ∞) - (1+ρ∞)⁴(4-3ρ∞)/(6c),
    # and for ρ∞ = 0: ρ(A) = x + (2/3) x² + O(x³).  For ρ∞ = 1 the
    # polynomial is (λ+1)(Ω²(λ+1)² + 4(λ-1)²): ρ(A) = 1 for all Ω.
    # Budget: |O(x³)| ≤ 0.9 x³ for these ρ∞ (60-digit roots of the
    # polynomial, Ω ∈ [1e2, 1e4]); we allow 2x³ (2e-4 at Ω = 1e2,
    # 2e-6 at Ω = 1e3), well below the x² term (≈ 1e-3 at Ω = 1e2).
    for ρ∞ in ρ∞s
      radii = Float64[]
      for Ω in (1e2, 1e3)
        A = _ga_measured_amplification(ρ∞, Ω)
        ρA = _ga_spectral_radius(A)
        push!(radii, ρA)
        x = Ω^(-2 / 3)
        if ρ∞ == 1.0
          # Near-triple root at -1, separation ≈ 4/Ω: rounding
          # ≲ ε/sep² ≈ 3e-11 at Ω = 1e3.
          @test abs(ρA - 1) <= 1e-10
          continue
        end
        c = (1 + ρ∞)^(5 / 3) * (1 - ρ∞)^(1 / 3)
        lead, d₂ = if ρ∞ == 0
          1.0, 2 / 3
        else
          c / 2, 3c^2 / (8ρ∞) - (1 + ρ∞)^4 * (4 - 3ρ∞) / (6c)
        end
        @test abs(ρA - (ρ∞ + lead * x + d₂ * x^2)) <= 2x^3
        # All three roots cluster at -ρ∞: |δ| = c x (1 + |y₁/y₀| x +
        # O(x²)) with |y₁/y₀| = (1+ρ∞)⁴(4-3ρ∞)/(3c²) ≤ 2.31 here.
        @test maximum(abs, LA.eigvals(A) .+ ρ∞) <= c * x * (1 + 3x)
      end
      if ρ∞ < 1
        # Observed algebraic rate of ρ(A) - ρ∞ between Ω = 1e2 and 1e3:
        # 2/3 + (d₂/lead)(x₁ - x₂)/ln 10 + O(x²); |shift| ≤ 0.015 here.
        @test all(radii .> ρ∞)
        if all(radii .> ρ∞)
          rate = log10((radii[1] - ρ∞) / (radii[2] - ρ∞))
          @test abs(rate - 2 / 3) <= 0.03
        end
      end
    end
  end

  Ωs = (0.1, 0.05, 0.025)

  @testset "ρ(A) = 1 - k₄Ω⁴ + O(Ω⁶) as Ω → 0" begin
    # λ = exp(s) with s = iΩ + Σ cₖΩᵏ solved order by order from the
    # characteristic polynomial (sympy):
    #   log|λ| = -k₄ Ω⁴ (1 - m₆ Ω²) + O(Ω⁸),
    #   k₄ = (1-ρ∞)³ / (2(1+ρ∞)³), m₆ = (4ρ∞² - 7ρ∞ + 4) / (1+ρ∞)²,
    # so p = 4 (the spurious root tends to (2ρ∞-1)/(ρ∞-2), |·| ≤ 1/2
    # for ρ∞ < 1, so the principal pair sets ρ(A)).  For ρ∞ = 1, k₄ = 0
    # and ρ(A) = 1 exactly (spurious root λ = -1 for all Ω).
    # Budget: |(1-ρ)/(k₄Ω⁴) - 1| ≤ m₆Ω² + O(Ω⁴); allow 2m₆Ω².  Rounding
    # of 1 - ρ is ≲ 1e-15, i.e. ≤ 4e-6 relative at ρ∞ = 0.8, Ω = 0.025,
    # below 2m₆Ω² = 3.7e-4.  Observed p for Ω and Ω/2:
    # 4 - (3/4) m₆ Ω² / ln 2 + O(Ω⁴), |shift| ≤ 0.044; allow 0.1.
    for ρ∞ in ρ∞s
      gaps = [1 - _ga_spectral_radius(_ga_measured_amplification(ρ∞, Ω))
              for Ω in Ωs]
      if ρ∞ == 1.0
        @test maximum(abs, gaps) <= 1e-13
        continue
      end
      k₄ = (1 - ρ∞)^3 / (2 * (1 + ρ∞)^3)
      m₆ = (4ρ∞^2 - 7ρ∞ + 4) / (1 + ρ∞)^2
      for (Ω, gap) in zip(Ωs, gaps)
        @test abs(gap / (k₄ * Ω^4) - 1) <= 2m₆ * Ω^2
      end
      p = log2.(gaps[1:end-1] ./ gaps[2:end])
      @test all(abs.(p .- 4) .<= 0.1)
    end
  end

  @testset "relative period error is second order" begin
    # From the same expansion, arg λ = Ω - e₂Ω³ + a₅Ω⁵ + O(Ω⁷) with
    #   e₂ = (11ρ∞² - 14ρ∞ + 11) / (24(1+ρ∞)²),
    #   a₅ = (683ρ∞⁴ - 2428ρ∞³ + 3618ρ∞² - 2428ρ∞ + 683)/(640(1+ρ∞)⁴),
    # so T̄/T - 1 = Ω/arg λ - 1 = e₂Ω² (1 + mₑΩ²) + O(Ω⁶),
    # mₑ = (e₂² - a₅)/e₂ (e₂ = 1/12 at ρ∞ = 1: trapezoidal rule).
    # Budget: allow 2|mₑ|Ω² relative (|mₑ| ≤ 1.87 here); rounding of
    # arg λ is ≲ 1e-15, ≤ 1e-9 relative.  Observed order:
    # 2 - (3/4) mₑ Ω² / ln 2 + O(Ω⁴), |shift| ≤ 0.021; allow 0.05.
    for ρ∞ in ρ∞s
      e₂ = (11ρ∞^2 - 14ρ∞ + 11) / (24 * (1 + ρ∞)^2)
      a₅ = (683ρ∞^4 - 2428ρ∞^3 + 3618ρ∞^2 - 2428ρ∞ + 683) /
           (640 * (1 + ρ∞)^4)
      mₑ = (e₂^2 - a₅) / e₂
      errors = Float64[]
      for Ω in Ωs
        λ = _ga_principal_root(_ga_measured_amplification(ρ∞, Ω))
        period_error = Ω / angle(λ) - 1
        push!(errors, period_error)
        @test abs(period_error / (e₂ * Ω^2) - 1) <= 2abs(mₑ) * Ω^2
      end
      q = log2.(errors[1:end-1] ./ errors[2:end])
      @test all(abs.(q .- 2) .<= 0.05)
    end
  end
end

# Contract (TimeConfig docstring, PI decision (a) in s3-00b): `Δt` is
# finite and positive; `ρ∞` is a real number in [0, 1]. Values outside
# these ranges are rejected at construction, so the integrator (Gridap
# would clamp ρ∞ to [0, 1] with a warning and pass NaN through) and
# `time_integration_parameters` (which feeds αₕ) cannot disagree.
# Evidence level: unit (contract).
@testset "TimeConfig — Δt and ρ∞ ranges (contract)" begin
  for Δt in (0.0, -0.1, NaN, Inf, -Inf)
    @test_throws AssertionError(
      "Δt must be finite and positive (got $Δt)"
    ) PH.TimeConfig(Δt = Δt, tf = 1.0)
  end
  for ρ∞ in (-0.5, 1.5, NaN, Inf, -Inf, prevfloat(0.0), nextfloat(1.0))
    @test_throws AssertionError(
      "ρ∞ must be in [0, 1] (got $ρ∞)"
    ) PH.TimeConfig(Δt = 0.1, tf = 1.0, ρ∞ = ρ∞)
  end
  # The closed range is accepted, endpoints included, for either scheme
  # (ρ∞ is only used by :generalized_alpha but is always checked).
  for ρ∞ in (0.0, 0.5, 1.0)
    @test PH.TimeConfig(Δt = 0.1, tf = 1.0, ρ∞ = ρ∞).ρ∞ === ρ∞
    @test PH.TimeConfig(Δt = 0.1, tf = 1.0, ρ∞ = ρ∞,
                        scheme = :newmark).ρ∞ === ρ∞
  end
  @test PH.TimeConfig(Δt = floatmin(), tf = 1.0).Δt === floatmin()
end
