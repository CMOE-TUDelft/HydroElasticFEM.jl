using Test
using Gridap
using Gridap.ODEs
using LinearAlgebra
using WaveSpec
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Simulation as SM
import HydroElasticFEM.Simulation.FEOperators as FO
import HydroElasticFEM.PostProcessing as PP

# =========================================================================
# Rigid bodies in the time domain.
#
# A beam (x ∈ [19, 25]) rigidly connected to pontoon 1 ([25, 29]), hinged
# (penalty joint) to pontoon 2 ([29, 35]), which carries a resonator, a PTO
# damper to the ground and a mooring spring.  The tank is driven by an
# inlet flux cos(ωt) and has a radiation condition at the outlet.
#
# The time-domain run starts on the frequency-domain steady state, so if
# every time-domain form equals the frequency-domain one, the solution stays
# on Re(û e^{−iωt}) up to the (second-order) time-integration error.
# =========================================================================

const _RT = (ρw = 1025.0, g = 9.81, H0 = 10.0, ω = 1.5, mᵨ = 0.9)

function _rt_setup(vector_type, forcing)
  p = _RT
  fe = PH.FESpaceConfig(order = 2, vector_type = vector_type)
  tank = G.TankDomain(L = 60.0, H = p.H0, nx = 60, ny = 4, map = x -> VectorValue(x[1], x[2] - p.H0),
    structure_domains = [G.StructureDomain(L = L, x₀ = [x0, 0.0], domain_symbol = s)
                         for (x0, L, s) in ((19.0, 6.0, :Γ_s), (25.0, 4.0, :Γ_1), (29.0, 6.0, :Γ_2))],
    resonator_domains = [G.ResonatorDomain(location = [33.0, 0.0], trian_symbol = :Γ_2, delta_symbol = :δ1)])
  spec = WaveSpec.ContinuousSpectrums.RegularWave(0.2, 2π / p.ω)
  ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
  k = WaveSpec.AiryWaves.solve_wavenumber(p.ω, p.H0)
  sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                     1, 1, [p.ω], [k], [0.0], p.H0, 1)
  bcs = [P.RadiationBC(domain = :dΓout),
         P.PrescribedInletPotentialBC(domain = :dΓin, quantity = :normal_gradient, forcing = forcing)]
  pontoon(x0, L, sym, dsym) =
    P.RigidBody(mass = p.ρw * p.mᵨ * L, inertia = p.ρw * p.mᵨ * L^3 / 12, x_G = [x0 + L / 2, 0.0],
                modes = (:heave, :pitch), ρw = p.ρw, g = p.g, symbol = sym, space_domain_symbol = dsym, fe = fe)
  b1, b2 = pontoon(25.0, 4.0, :ξ1, :Γ_1), pontoon(29.0, 6.0, :ξ2, :Γ_2)
  beam = P.EulerBernoulliBeam(L = 6.0, mᵨ = p.mᵨ, EIᵨ = 50.0, g = p.g, fe = fe, symbol = :η, space_domain_symbol = :Γ_s)
  ra = P.ResonatorArray([P.ResonatorSingle(M = 400.0, K = 400.0 * 1.4^2, C = 30.0, ρw = p.ρw, symbol = :q1,
                                           host_domain_symbol = :Γ_2, delta_domain_symbol = :δ1, fe = fe)])
  physics = P.PhysicsParameters[
    P.PotentialFlow(ρw = p.ρw, g = p.g, sea_state = sea, boundary_conditions = bcs, fe = fe),
    P.FreeSurface(ρw = p.ρw, g = p.g, βₕ = 0.5, fe = fe, space_domain_symbol = :Γκ),
    beam, b1, b2, ra,
    P.RigidElasticConnection(body = b1, structure = beam, location = [25.0, 0.0]),
    P.RigidBodyJoint(body_a = b1, body_b = b2, point = [29.0, 0.0], method = :penalty, penalty = 1.0e7),
    P.RigidBodySpring(body_a = b2, p_a = [35.0, 0.0], B = 2.0e3, direction = [0.0, 1.0]),
    P.RigidBodySpring(body_a = b2, p_a = [31.0, 0.0], K = 1.0e3, direction = [0.0, 1.0])]
  return tank, physics, b1, b2
end

# Relative deviation of the body motions (and the resonator) from
# Re(û e^{−iωt}) over one period with `steps` steps.
function _rt_deviation(û, ref, steps)
  ω = _RT.ω
  T = 2π / ω
  tank, physics, _, _ = _rt_setup(Vector{Float64}, t -> (x -> cos(ω * t)))
  prob = SM.build_problem(tank, physics, PH.TimeDomainConfig(t₀ = 0.0, tf = T))
  fmap = SM.get_field_map(prob)
  X0 = SM.get_test_fe_space(prob)(0.0)
  init(a) = (u = FEFunction(X0, real.(a * û)); [u[i] for i in 1:length(fmap)])
  tc = PH.TimeConfig(Δt = T / steps, t₀ = 0.0, tf = T, ρ∞ = 1.0,
                     u0 = init(1.0), u0t = init(-im * ω), u0tt = init(-ω^2))
  dev = 0.0
  for (t, uh) in SM.simulate(prob, tc).solution
    v = reduce(vcat, [get_free_dof_values(uh[fmap[s]]) for s in (:ξ1, :ξ2, :q1)])
    dev = max(dev, norm(v .- real.(ref .* exp(-im * ω * t))))
  end
  dev / norm(ref)
end

@testset "Rigid bodies — time domain stays on the frequency-domain steady state" begin
  tank, physics, _, _ = _rt_setup(Vector{ComplexF64}, x -> 1.0 + 0im)
  res = SM.simulate(SM.build_problem(tank, physics, PH.FreqDomainConfig(ω = _RT.ω)))
  ref = reduce(vcat, [get_free_dof_values(res.solution[res.fmap[s]]) for s in (:ξ1, :ξ2, :q1)])
  @test norm(ref) > 0
  û = get_free_dof_values(res.solution)
  e30 = _rt_deviation(û, ref, 30)
  e60 = _rt_deviation(û, ref, 60)
  @test e60 < 0.01
  @test log2(e30 / e60) > 1.8                  # second order in Δt
end

# =========================================================================
# IncidentSea-driven problem with body DOFs: the precomputed spectral
# forcing equals the assembled right-hand side (bodies have no rhs).
# =========================================================================
@testset "Rigid bodies — spectral forcing with body DOFs" begin
  p = _RT
  H = p.H0
  ωc = [0.9, 1.4]
  kc = [WaveSpec.AiryWaves.solve_wavenumber(w, H) for w in ωc]
  sea = P.IncidentSea(ωc, kc, zeros(2), [0.05, 0.03], [0.2, 1.0], kc, H; dim = 2, z_surface = H,
                      ramp = t -> min(t / 2, 1.0))
  tank = G.TankDomain(L = 60.0, H = H, nx = 30, ny = 4,
    structure_domains = [G.StructureDomain(L = 4.0, x₀ = [25.0, H], domain_symbol = :Γ_1)],
    damping_zones = [G.DampingZone(L = 10.0, x₀ = [50.0, H], domain_symbol = :Γd_out)])
  fe = PH.FESpaceConfig(vector_type = Vector{Float64})
  bcs = [P.PrescribedInletPotentialBC(domain = :dΓin, quantity = :velocity, forcing = P.incident_velocity(sea)),
         P.DampingZoneBC(domain = :dΓd_1, μ₁ = (x -> 2.0), μ₂ = (x -> 1.0), η_in = (x -> 0.0), vz_in = (x -> 0.0))]
  body = P.RigidBody(mass = p.ρw * 3.6, inertia = p.ρw * 4.8, x_G = [27.0, H], modes = (:heave, :pitch),
                     symbol = :ξ, space_domain_symbol = :Γ_1, fe = fe)
  physics = P.PhysicsParameters[P.PotentialFlow(fe = fe, boundary_conditions = bcs), P.FreeSurface(fe = fe), body,
                                P.RigidBodySpring(body_a = body, p_a = [29.0, H], B = 1.0e3, direction = [0.0, 1.0])]
  Δt = 0.1
  tc = PH.TimeConfig(Δt = Δt, tf = 1.0, αₕ = 0.5 / (0.25 * Δt) / 9.81)
  prob = SM.build_problem(tank, physics, PH.TimeDomainConfig(tf = 1.0); tconfig = tc)
  op = SM.get_fe_operator(prob)
  @test op isa FO.SpectralForcingTFEOperator

  X, Y = SM.get_trial_fe_space(prob), SM.get_test_fe_space(prob)
  res_fn = Gridap.ODEs.get_res(op.op)
  op_std = Gridap.ODEs.TransientLinearFEOperator(Gridap.ODEs.get_forms(op.op), (t, v) -> res_fn(t, nothing, v),
                                                 X, Y; constant_forms = (false, false, false))
  X0 = X(0.0)
  u0 = (zero(X0), zero(X0), zero(X0))
  solver = GeneralizedAlpha2(LUSolver(), Δt, 0.9)
  s_alg = [copy(get_free_dof_values(u)) for (_, u) in solve(solver, op, 0.0, 1.0, u0)]
  s_std = [copy(get_free_dof_values(u)) for (_, u) in solve(solver, op_std, 0.0, 1.0, u0)]
  ξ_idx = (n = [num_free_dofs(V) for V in Y.spaces]; sum(n[1:2])+1:sum(n[1:3]))
  @test maximum(abs, s_std[end][ξ_idx]) > 0          # the body moves
  for (a, b) in zip(s_alg, s_std)
    @test norm(a - b) <= 1e-10 * norm(b)
  end
end

# =========================================================================
# Free decay of a finite-draft box in heave (breadth 4, draft 2, ρV = m).
# The natural frequency solves ω² = C / (m + A(ω)) (A from the frequency-
# domain radiation problem on the same mesh), with damping ratio
# ζ = B / (2 (m + A) ω).  The first cycle of the time-domain decay has the
# damped frequency ω √(1 − ζ²) and the logarithmic decrement 2πζ; later
# cycles drift by a few percent (fluid memory: A and B depend on ω).
# =========================================================================
@testset "Rigid bodies — free decay of a box in heave" begin
  ρw, g, H0 = _RT.ρw, _RT.g, _RT.H0
  tank = G.TankDomain(L = 80.0, H = H0, nx = 160, ny = 20, map = x -> VectorValue(x[1], x[2] - H0),
    body_cutouts = [G.BodyCutout(L = 4.0, d = 2.0, x₀ = [38.0, 0.0], domain_symbol = :Γ_1)])
  function physics(ω, vector_type)
    fe = PH.FESpaceConfig(order = 2, vector_type = vector_type)
    spec = WaveSpec.ContinuousSpectrums.RegularWave(0.2, 2π / ω)
    ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
    k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
    sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                       1, 1, [ω], [k], [0.0], H0, 1)
    body = P.RigidBody(mass = ρw * 8.0, inertia = 1.0, x_G = [40.0, -1.0], modes = (:heave,),
                       hydrostatics = :from_mesh, symbol = :ξ, space_domain_symbol = :Γ_1, fe = fe)
    P.PhysicsParameters[
      P.PotentialFlow(ρw = ρw, g = g, sea_state = sea, fe = fe,
                      boundary_conditions = [P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout)]),
      P.FreeSurface(ρw = ρw, g = g, βₕ = 0.5, fe = fe, space_domain_symbol = :Γκ), body], body
  end
  # natural frequency (fixed point of ω² = C/(m + A(ω)))
  m, C = ρw * 8.0, ρw * g * 4.0
  ω, ζ = 1.65, 0.0
  for _ in 1:3
    phys, body = physics(ω, Vector{ComplexF64})
    A, B = PP.radiation_coefficients(tank, phys[1:2], body, PH.FreqDomainConfig(ω = ω))
    ω = sqrt(C / (m + A[1]))
    ζ = B[1] / (2 * (m + A[1]) * ω)
  end
  @test 0.05 < ζ < 0.15
  ωd = ω * sqrt(1 - ζ^2)

  # time-domain decay from ξ = 0.1 at rest
  T = 2π / ω
  phys, body = physics(ω, Vector{Float64})
  prob = SM.build_problem(tank, phys, PH.TimeDomainConfig(t₀ = 0.0, tf = 2.2T))
  fmap = SM.get_field_map(prob)
  X0 = SM.get_test_fe_space(prob)(0.0)
  v0 = zeros(num_free_dofs(X0))
  v0[sum(num_free_dofs(X0.spaces[i]) for i in 1:fmap[:ξ]-1)+1] = 0.1
  u, z = FEFunction(X0, v0), zero(X0)
  tc = PH.TimeConfig(Δt = T / 40, t₀ = 0.0, tf = 2.2T, ρ∞ = 1.0,
                     u0 = [u[i] for i in 1:3], u0t = [z[i] for i in 1:3], u0tt = [z[i] for i in 1:3])
  ts, ξs = [0.0], [0.1]
  for (t, uh) in SM.simulate(prob, tc).solution
    push!(ts, t)
    push!(ξs, get_free_dof_values(uh[fmap[:ξ]])[1])
  end
  down = [ts[i] + (ts[i+1] - ts[i]) * ξs[i] / (ξs[i] - ξs[i+1]) for i in 1:length(ts)-1 if ξs[i] > 0 >= ξs[i+1]]
  peaks = [ξs[i] for i in 2:length(ξs)-1 if ξs[i-1] < ξs[i] >= ξs[i+1] && ξs[i] > 0]
  @test length(down) >= 2 && length(peaks) >= 2
  @test 2π / (down[2] - down[1]) ≈ ωd rtol = 0.015
  @test log(peaks[1] / peaks[2]) / 2π ≈ ζ rtol = 0.05
end
