using Test
using Gridap
using Gridap.ODEs
import HydroElasticFEM
import HydroElasticFEM.Simulation as SM
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.AssemblyContexts as AC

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
