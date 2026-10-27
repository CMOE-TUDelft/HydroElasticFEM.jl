using Test
using Gridap
using LinearAlgebra
using WaveSpec
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Simulation as SM
import HydroElasticFEM.Simulation.FEOperators as FO
import HydroElasticFEM.PostProcessing as PP

const _RR_FE = PH.FESpaceConfig(order = 2, vector_type = Vector{ComplexF64})

# --------------------------------------------------------------------------
# Coupling blocks on a finite-draft box: a resonator on the box bottom moves
# with the vertical displacement of the body point above it, ξ·U(x_p).
# --------------------------------------------------------------------------
@testset "Resonators on a rigid body — coupling blocks" begin
  ρw = 1025.0
  tank = G.TankDomain(L = 8.0, H = 2.0, nx = 32, ny = 8, map = x -> VectorValue(x[1], x[2] - 2.0),
    body_cutouts = [G.BodyCutout(L = 2.0, d = 0.5, x₀ = [3.0, 0.0], domain_symbol = :Γ_b)],
    resonator_domains = [G.ResonatorDomain(location = [3.5, -0.5], trian_symbol = :Γ_b, delta_symbol = :δ1)])
  tr = G.build_triangulations(tank, G.build_model(tank))
  body = P.RigidBody(mass = ρw * 1.0, inertia = 0.5, x_G = [4.0, -0.25], x_ref = [4.0, 0.0],
                     hydrostatics = :none, symbol = :ξ, space_domain_symbol = :Γ_b, fe = _RR_FE)
  K, C = 300.0, 12.0
  ra = P.ResonatorArray([
    P.ResonatorSingle(M = 50.0, K = K, C = C, ρw = ρw, symbol = :q1, host_domain_symbol = :Γ_b,
                      delta_domain_symbol = :δ1, fe = _RR_FE),
    P.ResonatorSingle(M = 50.0, K = K, C = C, ρw = ρw, symbol = :q2, host_domain_symbol = :Γη,
                      delta_domain_symbol = :δ1, fe = _RR_FE)])
  @test [r.symbol for r in P.attached_resonators(ra, body)] == [:q1]
  @test P.has_stiffness_form(ra, body) && P.has_damping_form(ra, body)
  undamped = P.ResonatorArray([P.ResonatorSingle(M = 50.0, K = K, symbol = :q1, host_domain_symbol = :Γ_b,
                                                 delta_domain_symbol = :δ1, fe = _RR_FE)])
  @test P.has_stiffness_form(undamped, body) && !P.has_damping_form(undamped, body)
  other = P.RigidBody(mass = 1.0, inertia = 1.0, x_G = [0.0, 0.0], hydrostatics = :none, space_domain_symbol = :Γ_c)
  @test !P.has_stiffness_form(ra, other) && !P.has_damping_form(ra, other)

  physics = P.PhysicsParameters[P.PotentialFlow(fe = _RR_FE), body, ra]
  dom = G.get_integration_domains(tr; degree = SM.get_integration_degrees(tr, physics))
  X, Y, fmap = SM.build_fe_spaces(physics, tr, PH.FreqDomainConfig(ω = 1.0))
  offs = cumsum([0; [num_free_dofs(V) for V in Y.spaces]])
  asm(f) = (A = assemble_matrix((x, y) -> f(FO.FieldMap(x, fmap), FO.FieldMap(y, fmap)), X, Y);
            (i, j) -> Matrix(A[offs[fmap[i]]+1:offs[fmap[i]+1], offs[fmap[j]]+1:offs[fmap[j]+1]]))
  U = [0.0, 1.0, -(3.5 - 4.0)]                     # vertical shape at x_p (surge, heave, pitch)
  for (form, k) in ((P.stiffness, K), (P.damping, C))
    blk = asm((x, y) -> form(ra, body, dom, x, y))
    @test blk(:ξ, :ξ) ≈ k / ρw * U * U'
    @test vec(blk(:ξ, :q1)) ≈ -k / ρw * U
    @test vec(blk(:q1, :ξ)) ≈ -k * U
    @test iszero(blk(:q2, :ξ)) && iszero(blk(:ξ, :q2))
  end
end

# --------------------------------------------------------------------------
# Zero-draft pontoon with two resonators in waves: the coupled solve equals
# the impedance formula built from A, B, X of the same pontoon without
# resonators,
#   [−ω²(M + A) − iωB + C − Σ_r κ_r U_r U_rᵀ] ξ = X,
#   κ_r = k̃_r ω² m_r / (k̃_r − ω² m_r),   k̃_r = K_r − iω C_r,
# and each resonator moves as q_r = k̃_r / (k̃_r − ω² m_r) U_r·ξ.
# --------------------------------------------------------------------------
@testset "Resonators on a rigid body — pontoon vs. impedance formula" begin
  ρw, g, H0, ω, η0 = 1025.0, 9.81, 10.0, 1.5, 0.1
  x0, L, mᵨ = 22.0, 4.0, 0.9
  xps = (22.5, 25.5)
  ms, Ks, Cs = (200.0, 300.0), (200.0 * 1.4^2, 300.0 * 1.6^2), (40.0, 0.0)
  tank = G.TankDomain(L = 60.0, H = H0, nx = 60, ny = 4, map = x -> VectorValue(x[1], x[2] - H0),
    structure_domains = [G.StructureDomain(L = L, x₀ = [x0, 0.0], domain_symbol = :Γ_1)],
    resonator_domains = [G.ResonatorDomain(location = [xp, 0.0], trian_symbol = :Γ_1, delta_symbol = Symbol("δ$i"))
                         for (i, xp) in enumerate(xps)])
  cfg = PH.FreqDomainConfig(ω = ω)
  function fluid(; incident = true)
    spec = WaveSpec.ContinuousSpectrums.RegularWave(2η0, 2π / ω)
    ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
    k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
    sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                       1, 1, [ω], [k], [0.0], H0, 1)
    ϕI(x) = -im * g * η0 / ω * cosh(k * (x[2] + H0)) / cosh(k * H0) * exp(im * k * x[1])
    bcs = Any[P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout)]
    incident && push!(bcs, P.PrescribedInletPotentialBC(domain = :dΓin, forcing = x -> -2im * k * ϕI(x),
                                                        quantity = :traction))
    P.PhysicsParameters[
      P.PotentialFlow(ρw = ρw, g = g, sea_state = sea, boundary_conditions = [bcs...], fe = _RR_FE,
                      space_domain_symbol = :Ω),
      P.FreeSurface(ρw = ρw, g = g, βₕ = 0.5, fe = _RR_FE, space_domain_symbol = :Γκ)]
  end
  body = P.RigidBody(mass = ρw * mᵨ * L, inertia = ρw * mᵨ * L^3 / 12, x_G = [x0 + L / 2, 0.0],
                     modes = (:heave, :pitch), ρw = ρw, g = g, symbol = :ξ, space_domain_symbol = :Γ_1, fe = _RR_FE)
  ra = P.ResonatorArray([P.ResonatorSingle(M = ms[i], K = Ks[i], C = Cs[i], ρw = ρw, symbol = Symbol("q$i"),
                                           host_domain_symbol = :Γ_1, delta_domain_symbol = Symbol("δ$i"), fe = _RR_FE)
                         for i in 1:2])

  prob = SM.build_problem(tank, P.PhysicsParameters[fluid()..., body, ra], cfg)
  res = SM.simulate(prob)
  ξ = collect(SM.body_motion(res, body))
  q = [get_free_dof_values(res.solution[res.fmap[Symbol("q$i")]])[1] for i in 1:2]

  # A, B, X of the bare pontoon (same mesh)
  prob_d = SM.build_problem(tank, fluid(), cfg)
  X = PP.excitation_force(prob_d, SM.simulate(prob_d), body)
  A, B = PP.radiation_coefficients(tank, fluid(incident = false), body, cfg)
  M = P._active_block(body, P.rigid_body_mass_matrix(body))
  Cr = P.restoring_matrix(body, SM.get_integration_domains(prob))
  Us = [collect(Tuple(P.vertical_shape(body)([xp, 0.0]))) for xp in xps]
  k̃ = [Ks[i] - im * ω * Cs[i] for i in 1:2]
  κ = [k̃[i] * ω^2 * ms[i] / (k̃[i] - ω^2 * ms[i]) for i in 1:2]
  Z = -ω^2 * (M + A) - im * ω * B + Cr
  ξ_ref = (Z - sum(κ[i] * Us[i] * Us[i]' for i in 1:2)) \ X
  @test ξ ≈ ξ_ref rtol = 1e-8
  @test q ≈ [k̃[i] / (k̃[i] - ω^2 * ms[i]) * (Us[i]' * ξ_ref) for i in 1:2] rtol = 1e-8
  # the resonators matter
  @test norm(Z \ X - ξ_ref) > 5e-2 * norm(ξ_ref)
end
