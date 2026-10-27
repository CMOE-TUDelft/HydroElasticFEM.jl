using Test
using Gridap
using LinearAlgebra
using WaveSpec
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Simulation as SM
import HydroElasticFEM.Simulation.FEOperators as FO

# --------------------------------------------------------------------------
# Rigid body ↔ elastic beam connection (2D, beam end)
#
# Beam on x ∈ [25, 31] (EIᵨ = 50), zero-draft (heave, pitch) body on
# x ∈ [31, 35] with the mass and inertia of the same plate (mᵨ = 0.9).
# Reference: one beam on [25, 35] whose part x > 31 is very stiff
# (EIᵨ = 1e7), with a joint at x = 31: a free hinge, or a stiff rotational
# spring for the rigid connection.  (Without the joint, the C/DG facet at
# x = 31 averages EIᵨ across a 1:2e5 jump and the reference is off by ~4 %.)
# --------------------------------------------------------------------------

const _REC = (ρw = 1025.0, g = 9.81, mᵨ = 0.9, EI = 50.0, x0 = 25.0, xc = 31.0, x1 = 35.0,
              H0 = 10.0, LΩ = 60.0, ω = 1.5, η0 = 0.1)
const _REC_FE = PH.FESpaceConfig(order = 2, vector_type = Vector{ComplexF64})

_rec_tank(segs; joints = G.JointDomain[]) =
  G.TankDomain(L = _REC.LΩ, H = _REC.H0, nx = 60, ny = 4, map = x -> VectorValue(x[1], x[2] - _REC.H0),
    structure_domains = [G.StructureDomain(L = L, x₀ = [x0, 0.0], domain_symbol = s) for (x0, L, s) in segs],
    joint_domains = joints)

function _rec_fluid()
  p = _REC
  ω, H0, g = p.ω, p.H0, p.g
  spec = WaveSpec.ContinuousSpectrums.RegularWave(2p.η0, 2π / ω)
  ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
  k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
  sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                     1, 1, [ω], [k], [0.0], H0, 1)
  # complex incident amplitude (e^{−iωt}), inlet traction −2ik ϕ̂_I
  ϕI(x) = -im * g * p.η0 / ω * cosh(k * (x[2] + H0)) / cosh(k * H0) * exp(im * k * x[1])
  bcs = [P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout),
         P.PrescribedInletPotentialBC(domain = :dΓin, forcing = x -> -2im * k * ϕI(x), quantity = :traction)]
  P.PhysicsParameters[
    P.PotentialFlow(ρw = p.ρw, g = g, sea_state = sea, boundary_conditions = [bcs...], fe = _REC_FE,
                    space_domain_symbol = :Ω),
    P.FreeSurface(ρw = p.ρw, g = g, βₕ = 0.5, fe = _REC_FE, space_domain_symbol = :Γκ)]
end

function _rec_parts()
  p = _REC
  Lb, Lr = p.xc - p.x0, p.x1 - p.xc
  beam = P.EulerBernoulliBeam(L = Lb, mᵨ = p.mᵨ, EIᵨ = p.EI, g = p.g, fe = _REC_FE,
                              symbol = :η, space_domain_symbol = :Γ_s)
  body = P.RigidBody(mass = p.ρw * p.mᵨ * Lr, inertia = p.ρw * p.mᵨ * Lr^3 / 12,
                     x_G = [p.xc + Lr / 2, 0.0], modes = (:heave, :pitch), ρw = p.ρw, g = p.g,
                     symbol = :ξ, space_domain_symbol = :Γ_r, fe = _REC_FE)
  beam, body
end

@testset "Rigid–elastic connection — constructor and assembled block" begin
  beam, body = _rec_parts()
  c = P.RigidElasticConnection(body = body, structure = beam, location = [31.0, 0.0])
  @test c.rotation === :rigid && c.penalty == 1.0e4
  @test P.variable_symbols(c) == () && P.variable_symbol(c) === nothing
  @test P.has_stiffness_form(c) && !P.has_mass_form(c) && !P.has_damping_form(c) && !P.has_rhs_form(c)
  @test_nowarn P.print_parameters(c)
  @test P.RigidElasticConnection(body = body, structure = beam, location = [31.0, 0.0], rotation = 2).rotation === 2.0
  @test_throws ArgumentError P.RigidElasticConnection(body = body, structure = beam, location = [31.0, 0.0], rotation = :hinge)
  @test_throws ArgumentError P.RigidElasticConnection(body = body, structure = beam, location = [31.0, 0.0], penalty = 0.0)
  @test_throws ArgumentError P.RigidElasticConnection(body = body, structure = beam, location = [31.0])
  mem = P.Membrane(L = 6.0, mᵨ = 0.9, Tᵨ = 1.0, fe = _REC_FE, symbol = :η, space_domain_symbol = :Γ_s)
  @test_throws ArgumentError P.RigidElasticConnection(body = body, structure = mem, location = [31.0, 0.0])
  b3 = P.RigidBody(mass = 1.0, inertia = Matrix(1.0I, 3, 3), x_G = [0.0, 0.0, 0.0], hydrostatics = :none)
  @test_throws ArgumentError P.RigidElasticConnection(body = b3, structure = beam, location = [31.0, 0.0])
  plate3 = P.KirchhoffLovePlate(E = 1.0e6, ν = 0.0, hb = 1.0, fe = _REC_FE, space_domain_symbol = :Γ_s)
  @test_throws ArgumentError P.RigidElasticConnection(body = b3, structure = plate3, location = [31.0, 0.0, 0.0])
  @test_throws ArgumentError P.RigidElasticConnection(body = b3, structure = plate3, location = ([1.0, 0.0, 0.0], [1.0, 0.0, 0.0]))
  @test P.RigidElasticConnection(body = b3, structure = plate3, location = ([1.0, 0.0, 0.0], [1.0, 2.0, 0.0])).location isa Tuple
  @test_throws ArgumentError P.RigidElasticConnection(body = body, structure = plate3, location = [31.0, 0.0])
  # horizontal slope of the vertical displacement: ∇(ξ_heave − α (x − x_r)) = (−α, 0),
  # 3D: ∇(ξ₃ + α_x r_y − α_y r_x) = (−α_y, α_x, 0)
  bf = P.RigidBody(mass = 1.0, inertia = 1.0, x_G = [0.0, 0.0], hydrostatics = :none)
  @test P.slope_shape(bf)([3.0, 0.0]) == TensorValue{3,2}(0.0, 0.0, -1.0, 0.0, 0.0, 0.0)
  @test P.slope_shape(body)([3.0, 0.0]) == TensorValue{2,2}(0.0, -1.0, 0.0, 0.0)
  b3f = P.RigidBody(mass = 1.0, inertia = Matrix(1.0I, 3, 3), x_G = [0.0, 0.0, 0.0], hydrostatics = :none)
  ξ3 = VectorValue(1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
  @test ξ3 ⋅ P.slope_shape(b3f)([1.0, 2.0, 0.0]) == VectorValue(-5.0, 4.0, 0.0)

  # body–body block = k_t U Uᵀ + k_r S Sᵀ at the connection point
  tank = _rec_tank([(_REC.x0, 6.0, :Γ_s), (_REC.xc, 4.0, :Γ_r)])
  tr = G.build_triangulations(tank, G.build_model(tank))
  physics = P.PhysicsParameters[P.PotentialFlow(fe = _REC_FE), beam, body, c]
  dom = G.get_integration_domains(tr; degree = SM.get_integration_degrees(tr, physics))
  X, Y, fmap = SM.build_fe_spaces(physics, tr, PH.FreqDomainConfig(ω = 1.0))
  K = assemble_matrix((x, y) -> P.stiffness(c, dom, FO.FieldMap(x, fmap), FO.FieldMap(y, fmap)), X, Y)
  offs = cumsum([0; [num_free_dofs(V) for V in Y.spaces]])
  blk(i, j) = Matrix(K[offs[i]+1:offs[i+1], offs[j]+1:offs[j+1]])
  k_t, k_r = P.connection_stiffnesses(c, dom)
  @test k_t ≈ 1.0e4 * _REC.EI && k_r ≈ 1.0e4 * _REC.EI           # h = 1
  U = [1.0, -(31.0 - 33.0)]
  S = [0.0, -1.0]
  @test blk(fmap[:ξ], fmap[:ξ]) ≈ k_t * U * U' + k_r * S * S'
  # beam–body block: only the DOFs of the end cell of the beam
  Kηξ = blk(fmap[:η], fmap[:ξ])
  @test count(r -> norm(r) > 0, eachrow(Kηξ)) == 3
  @test blk(fmap[:ξ], fmap[:η]) ≈ transpose(Kηξ)
end

@testset "Rigid–elastic connection — body + beam vs. beam with a stiff segment" begin
  p = _REC
  cfg = PH.FreqDomainConfig(ω = p.ω)
  beam, body = _rec_parts()
  tank = _rec_tank([(p.x0, p.xc - p.x0, :Γ_s), (p.xc, p.x1 - p.xc, :Γ_r)])
  solve(c) = SM.simulate(SM.build_problem(tank, P.PhysicsParameters[_rec_fluid()..., beam, body, c], cfg))
  conn(; kw...) = P.RigidElasticConnection(; body = body, structure = beam, location = [p.xc, 0.0], kw...)

  EIx(x) = x[1] < p.xc ? p.EI : 1.0e7
  function reference(kᵣ)
    beam_r = P.EulerBernoulliBeam(L = p.x1 - p.x0, mᵨ = p.mᵨ, EIᵨ = EIx, g = p.g, fe = _REC_FE,
                                  symbol = :η, space_domain_symbol = :Γ_s,
                                  joints = [P.JointRotationalSpring(:dΛj_1, :n_Λ_j_1, kᵣ)])
    t = _rec_tank([(p.x0, p.x1 - p.x0, :Γ_s)];
                  joints = [G.JointDomain(location = [p.xc, 0.0], domain_symbol = :dΛj_1, normal_symbol = :n_Λ_j_1)])
    res_r = SM.simulate(SM.build_problem(t, P.PhysicsParameters[_rec_fluid()..., beam_r], cfg))
    res_r.solution[res_r.fmap[:η]]
  end

  xs_b = collect(range(p.x0, p.xc - 0.25, length = 7))
  xs_r = collect(range(p.xc + 0.25, p.x1, length = 5))
  uz(ξ, x) = P.rigid_body_displacement(body, ξ, [x, 0.0])[2]
  function profile(res)
    ξ = collect(SM.body_motion(res, body))
    ηh = res.solution[res.fmap[:η]]
    [ηh(Point.(xs_b, 0.0)); [uz(ξ, x) for x in xs_r]]
  end
  ref(ηh) = ηh(Point.([xs_b; xs_r], 0.0))
  relerr(a, b) = maximum(abs, a .- b) / maximum(abs, b)

  # rigid connection = stiff segment behind a stiff rotational spring
  # (kᵣ = the connection's rigid-rotation penalty β EIᵨ/h, h = 1)
  res = solve(conn())
  w = profile(res)
  @test relerr(w, ref(reference(1.0e4 * p.EI))) < 1e-4
  # free rotation = stiff segment behind a free hinge
  w_h = profile(solve(conn(rotation = :free)))
  @test relerr(w_h, ref(reference(0.0))) < 1e-4
  @test relerr(w_h, w) > 2e-2                       # the rotation condition matters
  # rotational spring = the same spring at the joint
  w_s = profile(solve(conn(rotation = 20.0)))
  @test relerr(w_s, ref(reference(20.0))) < 1e-4
  @test min(relerr(w_s, w), relerr(w_s, w_h)) > 1e-2

  # deflection mismatch at the connection ∝ 1/β
  gap(res) = (ξ = collect(SM.body_motion(res, body));
              abs(res.solution[res.fmap[:η]](Point(p.xc, 0.0)) - uz(ξ, p.xc)))
  g4 = gap(res)
  g5 = gap(solve(conn(penalty = 1.0e5)))
  @test g4 / g5 ≈ 10 rtol = 0.05
  @test g4 < 1e-3 * abs(uz(collect(SM.body_motion(res, body)), p.xc))
end

# --------------------------------------------------------------------------
# 3D plate edge: a plate (x ∈ [25, 31]) and a zero-draft body ([31, 35]),
# both spanning the width W = 1 of a 3D channel, connected along the edge
# x = 31.  With ν = 0 and dy = dx, the y-independent solution equals the 2D
# one (1D plate + body + point connection) to round-off.
# --------------------------------------------------------------------------
@testset "Rigid–elastic connection — 3D plate edge equals the 2D beam end" begin
  p = _REC
  ρw, H0, ω = p.ρw, p.H0, p.ω
  E = 12 * p.EI * ρw                                # D/ρw = E hb³/(12 ρw) = EIᵨ with hb = 1
  plate(dim; kw...) = P.KirchhoffLovePlate(; E = E, ν = 0.0, hb = 1.0, ρ = ρw, ρb = p.mᵨ * ρw, g = p.g,
    ambient_dim = dim, manifold_dim = dim - 1, symbol = :η, space_domain_symbol = :Γ_s, fe = _REC_FE, kw...)
  function fluid(dim)
    spec = WaveSpec.ContinuousSpectrums.RegularWave(2p.η0, 2π / ω)
    ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
    k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
    sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                       1, 1, [ω], [k], [0.0], H0, 1)
    ϕI(x) = -im * p.g * p.η0 / ω * cosh(k * (x[end] + H0)) / cosh(k * H0) * exp(im * k * x[1])
    bcs = [P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout),
           P.PrescribedInletPotentialBC(domain = :dΓin, forcing = x -> -2im * k * ϕI(x), quantity = :traction)]
    P.PhysicsParameters[
      P.PotentialFlow(dim = dim, ρw = ρw, g = p.g, sea_state = sea, boundary_conditions = [bcs...], fe = _REC_FE),
      P.FreeSurface(dim = dim, ρw = ρw, g = p.g, βₕ = 0.5, fe = _REC_FE, space_domain_symbol = :Γκ)]
  end
  m, Iyy = ρw * p.mᵨ * 4.0, ρw * p.mᵨ * 4.0^3 / 12
  cfg = PH.FreqDomainConfig(ω = ω)

  # 2D: 1D plate + body + point connection
  tank2 = _rec_tank([(p.x0, 6.0, :Γ_s), (p.xc, 4.0, :Γ_r)])
  pl2 = plate(2)
  b2 = P.RigidBody(mass = m, inertia = Iyy, x_G = [33.0, 0.0], modes = (:heave, :pitch), ρw = ρw, g = p.g,
                   symbol = :ξ, space_domain_symbol = :Γ_r, fe = _REC_FE)
  res2 = SM.simulate(SM.build_problem(tank2, P.PhysicsParameters[fluid(2)..., pl2, b2,
    P.RigidElasticConnection(body = b2, structure = pl2, location = [p.xc, 0.0])], cfg))

  # 3D: channel of width 1
  tank3 = G.TankDomain(L = p.LΩ, W = 1.0, H = H0, nx = 60, ny = 1, nz = 4,
    map = x -> VectorValue(x[1], x[2], x[3] - H0),
    structure_domains = [G.StructureDomain(L = L, W = 1.0, x₀ = [x0, 0.0, 0.0], domain_symbol = s)
                         for (x0, L, s) in ((p.x0, 6.0, :Γ_s), (p.xc, 4.0, :Γ_r))])
  pl3 = plate(3)
  b3 = P.RigidBody(mass = m, inertia = Diagonal([1.0, Iyy, 1.0]), x_G = [33.0, 0.5, 0.0], modes = (:heave, :pitch),
                   ρw = ρw, g = p.g, symbol = :ξ, space_domain_symbol = :Γ_r, fe = _REC_FE)
  edge = ([p.xc, 0.0, 0.0], [p.xc, 1.0, 0.0])
  res3 = SM.simulate(SM.build_problem(tank3, P.PhysicsParameters[fluid(3)..., pl3, b3,
    P.RigidElasticConnection(body = b3, structure = pl3, location = edge)], cfg))

  ξ2, ξ3 = collect(SM.body_motion(res2, b2)), collect(SM.body_motion(res3, b3))
  @test ξ3 ≈ ξ2 rtol = 1e-8
  xs = collect(range(p.x0, p.xc, length = 7))
  η2 = res2.solution[res2.fmap[:η]](Point.(xs, 0.0))
  η3 = res3.solution[res3.fmap[:η]](Point.(xs, 0.3, 0.0))
  @test η3 ≈ η2 rtol = 1e-8
  # the 1D plate is the Euler–Bernoulli beam of the 2D tests
  beam, _ = _rec_parts()
  res_b = SM.simulate(SM.build_problem(tank2, P.PhysicsParameters[fluid(2)..., beam, b2,
    P.RigidElasticConnection(body = b2, structure = beam, location = [p.xc, 0.0])], cfg))
  @test collect(SM.body_motion(res_b, b2)) ≈ ξ2 rtol = 1e-8

  # an edge segment that is not on the plate boundary
  bad = P.RigidElasticConnection(body = b3, structure = pl3, location = ([30.5, 0.0, 0.0], [30.5, 1.0, 0.0]))
  @test_throws ErrorException SM.simulate(SM.build_problem(tank3, P.PhysicsParameters[fluid(3)..., pl3, b3, bad], cfg))
end
