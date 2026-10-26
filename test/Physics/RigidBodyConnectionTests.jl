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

const _RC_FE = PH.FESpaceConfig(order = 2, vector_type = Vector{ComplexF64})

# Tank with zero-draft bodies on the free surface: one StructureDomain per
# (x₀, L, symbol).
_rc_tank(segs; LΩ = 60.0, H0 = 10.0, nx = 60, ny = 4, joints = G.JointDomain[]) =
  G.TankDomain(L = LΩ, H = H0, nx = nx, ny = ny, map = x -> VectorValue(x[1], x[2] - H0),
    structure_domains = [G.StructureDomain(L = L, x₀ = [x0, 0.0], domain_symbol = s) for (x0, L, s) in segs],
    joint_domains = joints)

# Zero-draft (heave, pitch) pontoon of mass ρw mᵨ L on [x0, x0 + L].
_rc_pontoon(x0, L, sym, dom_sym; mᵨ = 0.9, ρw = 1025.0, kwargs...) =
  P.RigidBody(mass = ρw * mᵨ * L, inertia = ρw * mᵨ * L^3 / 12, x_G = [x0 + L / 2, 0.0],
              modes = (:heave, :pitch), symbol = sym, space_domain_symbol = dom_sym,
              ρw = ρw, fe = _RC_FE, kwargs...)

function _rc_fluid(; H0 = 10.0, ω = 1.5, η0 = 0.1, incident = true, ρw = 1025.0, g = 9.81)
  spec = WaveSpec.ContinuousSpectrums.RegularWave(2η0, 2π / ω)
  ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
  spread = WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0)
  k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
  sea = WaveSpec.AiryWaves.AiryState(ds, spread, 1, 1, [ω], [k], [0.0], H0, 1)
  # complex incident amplitude (e^{−iωt}), inlet traction −2ik ϕ̂_I
  ϕI(x) = -im * g * η0 / ω * cosh(k * (x[2] + H0)) / cosh(k * H0) * exp(im * k * x[1])
  bcs = Any[P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout)]
  incident && push!(bcs, P.PrescribedInletPotentialBC(domain = :dΓin, forcing = x -> -2im * k * ϕI(x),
                                                      quantity = :traction))
  P.PhysicsParameters[
    P.PotentialFlow(ρw = ρw, g = g, sea_state = sea, boundary_conditions = [bcs...], fe = _RC_FE, space_domain_symbol = :Ω),
    P.FreeSurface(ρw = ρw, g = g, βₕ = 0.5, fe = _RC_FE, space_domain_symbol = :Γκ)]
end

# Block (i, j) of a multi-field matrix.
function _rc_blocks(Y)
  offs = cumsum([0; [num_free_dofs(V) for V in Y.spaces]])
  (A, i, j) -> Matrix(A[offs[i]+1:offs[i+1], offs[j]+1:offs[j+1]])
end

@testset "Rigid-body connections — constructors and kinematics" begin
  b2 = P.RigidBody(mass = 1.0, inertia = 1.0, x_G = [1.0, 2.0], x_ref = [0.5, 1.5], hydrostatics = :none)
  b2s = P.RigidBody(mass = 1.0, inertia = 1.0, x_G = [1.0, 2.0], modes = (:pitch, :heave), hydrostatics = :none)
  b3 = P.RigidBody(mass = 1.0, inertia = Matrix(1.0I, 3, 3), x_G = [1.0, -2.0, 0.5],
                   x_ref = [0.3, 0.2, -0.1], hydrostatics = :none)
  b3s = P.RigidBody(mass = 1.0, inertia = Matrix(1.0I, 3, 3), x_G = [1.0, -2.0, 0.5],
                    modes = (:yaw, :heave, :roll), hydrostatics = :none)
  # T ξ = (u(p), α)
  for b in (b2, b2s, b3, b3s)
    D = b.ambient_dim
    for _ in 1:3
      ξ, p = randn(P.num_modes(b)), randn(D)
      q = P.point_motion_matrix(b, p) * ξ
      @test q[1:D] ≈ P.rigid_body_displacement(b, ξ, p)
      qfull = zeros(D == 2 ? 3 : 6); qfull[P._mode_indices(b)] .= ξ
      @test q[D+1:end] ≈ qfull[D+1:end]
    end
  end
  @test_throws ArgumentError P.point_motion_matrix(b2, [1.0, 2.0, 3.0])

  # Springs
  b2b = P.RigidBody(mass = 1.0, inertia = 1.0, x_G = [4.0, 2.0], hydrostatics = :none, symbol = :ξb)
  s = P.RigidBodySpring(body_a = b2, body_b = b2b, p_a = [1.0, 2.0], K = 3.0, direction = [0.0, 2.0], B_rot = 5.0)
  @test s.K ≈ [0 0 0; 0 3 0; 0 0 0] && s.B ≈ [0 0 0; 0 0 0; 0 0 5]
  @test P.has_stiffness_form(s) && P.has_damping_form(s) && !P.has_mass_form(s) && !P.has_rhs_form(s)
  @test P.variable_symbols(s) == () && P.variable_symbol(s) === nothing
  @test_nowarn P.print_parameters(s)
  sg = P.RigidBodySpring(body_a = b2, p_a = [0.0, 0.0], K = [1.0 2.0; 2.0 5.0])
  @test sg.body_b === :ground && !P.has_damping_form(sg)
  @test_throws ArgumentError P.RigidBodySpring(body_a = b2, p_a = [0.0, 0.0])                  # all zero
  @test_throws ArgumentError P.RigidBodySpring(body_a = b2, body_b = b2, p_a = [0.0, 0.0], K = 1.0)
  @test_throws ArgumentError P.RigidBodySpring(body_a = b2, body_b = b3, p_a = [0.0, 0.0], K = 1.0)
  @test_throws ArgumentError P.RigidBodySpring(body_a = b2, body_b = :wall, p_a = [0.0, 0.0], K = 1.0)
  @test_throws ArgumentError P.RigidBodySpring(body_a = b2, p_a = [0.0, 0.0], K = ones(3, 3))

  # Joints
  j = P.RigidBodyJoint(body_a = b2, body_b = b2b, point = [2.0, 2.0])
  @test P.num_constraints(j) == 2 && P.variable_symbols(j) == (:λ,) && P.variable_symbol(j) === nothing
  @test P.constraint_matrix(j) == [1 0 0; 0 1 0]
  @test_nowarn P.print_parameters(j)
  @test P.num_constraints(P.RigidBodyJoint(body_a = b2, point = [2.0, 2.0], kind = :fixed)) == 3
  @test P.variable_symbols(P.RigidBodyJoint(body_a = b2, point = [2.0, 2.0], method = :penalty, penalty = 1.0)) == ()
  # (heave, pitch) bodies with x_ref at the hinge height: surge row dropped
  hp(x) = P.RigidBody(mass = 1.0, inertia = 1.0, x_G = [x, 0.0], modes = (:heave, :pitch), symbol = Symbol("ξ$x"))
  jhp = P.RigidBodyJoint(body_a = hp(1.0), body_b = hp(3.0), point = [2.0, 0.0])
  @test P.constraint_matrix(jhp) == [0 1 0]
  # 3D hinge: 5 orthonormal rows, rotation about the axis is free
  jh3 = P.RigidBodyJoint(body_a = b3, point = [0.0, 0.0, 0.0], axis = [1.0, 1.0, 0.0])
  H = P.constraint_matrix(jh3)
  @test size(H) == (5, 6) && H * H' ≈ I(5)
  @test norm(H * [0, 0, 0, 1, 1, 0]) < 1e-14
  @test P.num_constraints(P.RigidBodyJoint(body_a = b3, point = zeros(3), kind = :ball)) == 3
  @test P.num_constraints(P.RigidBodyJoint(body_a = b3, point = zeros(3), kind = :fixed)) == 6
  @test_throws ArgumentError P.RigidBodyJoint(body_a = b3, point = zeros(3))                      # no axis
  @test_throws ArgumentError P.RigidBodyJoint(body_a = b2, point = zeros(2), kind = :ball)
  @test_throws ArgumentError P.RigidBodyJoint(body_a = b2, point = zeros(2), method = :penalty)
  @test_throws ArgumentError P.RigidBodyJoint(body_a = b2, point = zeros(2), method = :lagrange)
end

@testset "Rigid-body connections — assembled blocks" begin
  ρw = 1025.0
  tank = _rc_tank([(10.0, 4.0, :Γ_1), (20.0, 6.0, :Γ_2)]; LΩ = 40.0, nx = 20, ny = 2)
  tr = G.build_triangulations(tank, G.build_model(tank))
  b1 = P.RigidBody(mass = 1.0e3, inertia = 2.0e3, x_G = [12.0, 0.0], hydrostatics = :none,
                   symbol = :ξ1, space_domain_symbol = :Γ_1, fe = _RC_FE)
  b2 = P.RigidBody(mass = 2.0e3, inertia = 5.0e3, x_G = [23.0, 0.0], x_ref = [22.0, 0.5], modes = (:heave, :pitch),
                   hydrostatics = :none, symbol = :ξ2, space_domain_symbol = :Γ_2, fe = _RC_FE)
  K = [3.0e3 1.0e2; 1.0e2 7.0e3]
  s12 = P.RigidBodySpring(body_a = b1, body_b = b2, p_a = [14.0, -0.5], p_b = [20.0, 0.0],
                          K = K, K_rot = 4.0e2, B = 2.0e2)
  sg = P.RigidBodySpring(body_a = b2, p_a = [26.0, 0.0], K = 5.0e3, direction = [1.0, 1.0])
  j = P.RigidBodyJoint(body_a = b1, body_b = b2, point = [17.0, 0.0], symbol = :λ12)
  # (a fluid space is included: Gridap cannot assemble on a multi-field space
  # made only of ConstantFESpaces)
  physics = P.PhysicsParameters[P.PotentialFlow(fe = _RC_FE), b1, b2, s12, sg, j]
  dom = G.get_integration_domains(tr; degree = SM.get_integration_degrees(tr, physics))
  X, Y, fmap = SM.build_fe_spaces(physics, tr, PH.FreqDomainConfig(ω = 1.0))
  @test fmap == Dict(:ϕ => 1, :ξ1 => 2, :ξ2 => 3, :λ12 => 4)
  @test num_free_dofs(Y.spaces[4]) == 2
  blk0 = _rc_blocks(Y)
  blk(A, i, j) = blk0(A, i + 1, j + 1)            # body/multiplier blocks after ϕ
  asm(f) = assemble_matrix((x, y) -> f(FO.FieldMap(x, fmap), FO.FieldMap(y, fmap)), X, Y)

  Ta, Tb = P.point_motion_matrix(b1, s12.p_a), P.point_motion_matrix(b2, s12.p_b)
  Kf = [K zeros(2); 0 0 4.0e2]
  Ks = asm((x, y) -> P.stiffness(s12, dom, x, y))
  @test blk(Ks, 1, 1) ≈ Ta' * Kf * Ta / ρw
  @test blk(Ks, 1, 2) ≈ -Ta' * Kf * Tb / ρw
  @test blk(Ks, 2, 1) ≈ -Tb' * Kf * Ta / ρw
  @test blk(Ks, 2, 2) ≈ Tb' * Kf * Tb / ρw
  Bs = asm((x, y) -> P.damping(s12, dom, x, y))
  Bf = [2.0e2 0 0; 0 2.0e2 0; 0 0 0]
  @test blk(Bs, 1, 2) ≈ -Ta' * Bf * Tb / ρw
  Kg = asm((x, y) -> P.stiffness(sg, dom, x, y))
  Tg = P.point_motion_matrix(b2, sg.p_a)
  @test blk(Kg, 2, 2) ≈ Tg' * [2.5e3 2.5e3 0; 2.5e3 2.5e3 0; 0 0 0] * Tg / ρw
  @test norm(blk(Kg, 1, 1)) == 0

  Kj = asm((x, y) -> P.stiffness(j, dom, x, y))
  Ca, Cb = j.H * P.point_motion_matrix(b1, j.point), j.H * P.point_motion_matrix(b2, j.point)
  @test blk(Kj, 3, 1) ≈ Ca && blk(Kj, 3, 2) ≈ -Cb
  @test blk(Kj, 1, 3) ≈ Ca' && blk(Kj, 2, 3) ≈ -Cb'
  @test norm(blk(Kj, 3, 3)) == 0

  # multiplier joints are frequency-domain only
  @test_throws ArgumentError SM.build_entity_spaces(j, 5, tr, PH.TimeDomainConfig())
  jp = P.RigidBodyJoint(body_a = b1, body_b = b2, point = [17.0, 0.0], method = :penalty, penalty = 1.0e6)
  @test isempty(SM.build_entity_spaces(jp, 5, tr, PH.TimeDomainConfig()))
  Kp = asm((x, y) -> P.stiffness(jp, dom, x, y))
  @test blk(Kp, 1, 2) ≈ -1.0e6 * Ca' * Cb / ρw
end

# Dry bodies (no fluid coupling): assembled mass and stiffness of the body
# (and multiplier) unknowns.  A passive fluid space is added because Gridap
# cannot assemble on a multi-field space made only of ConstantFESpaces.
function _rc_dry_matrices(physics, tr)
  spaces = P.PhysicsParameters[P.PotentialFlow(fe = _RC_FE); physics]
  dom = G.get_integration_domains(tr; degree = SM.get_integration_degrees(tr, spaces))
  X, Y, fmap = SM.build_fe_spaces(spaces, tr, PH.FreqDomainConfig(ω = 1.0))
  M = assemble_matrix((x, y) -> FO.assemble_mass(physics, dom, fmap, x, y), X, Y)
  K = assemble_matrix((x, y) -> FO.assemble_stiffness(physics, dom, fmap, x, y), X, Y)
  r = num_free_dofs(Y.spaces[1])+1:num_free_dofs(Y)
  return Matrix(M)[r, r], Matrix(K)[r, r], fmap, Y
end

@testset "Rigid-body connections — dry eigenvalues and constraints" begin
  ρw = 1025.0
  tank = _rc_tank([(10.0, 4.0, :Γ_1), (20.0, 6.0, :Γ_2)]; LΩ = 40.0, nx = 20, ny = 2)
  tr = G.build_triangulations(tank, G.build_model(tank))
  heave_body(m, x, sym, dsym) = P.RigidBody(mass = m, inertia = 1.0, x_G = [x, 0.0], modes = (:heave,),
                                            hydrostatics = :none, symbol = sym, space_domain_symbol = dsym, fe = _RC_FE)
  # ground — k1 — m1 — k2 — m2
  m1, m2, k1, k2 = 2.0e3, 5.0e2, 4.0e4, 1.0e4
  b1, b2 = heave_body(m1, 12.0, :ξ1, :Γ_1), heave_body(m2, 23.0, :ξ2, :Γ_2)
  physics = P.PhysicsParameters[b1, b2,
    P.RigidBodySpring(body_a = b1, p_a = [12.0, 0.0], K = k1, direction = [0.0, 1.0]),
    P.RigidBodySpring(body_a = b1, body_b = b2, p_a = [12.0, 0.0], p_b = [23.0, 0.0], K = k2)]
  M, K, _, _ = _rc_dry_matrices(physics, tr)
  ω² = sort(real(eigvals(K, M)))
  Ma, Ka = [m1 0; 0 m2], [k1+k2 -k2; -k2 k2]
  @test ω² ≈ sort(eigvals(Ka, Ma)) rtol = 1e-10
  @test M ≈ Ma / ρw

  # Two (surge, heave, pitch) bodies, each on springs to the ground, hinged at
  # p: forced harmonic response at ω satisfies the constraint to round-off,
  # and the penalty solution converges to it like 1/β.
  bodyf(x, sym, dsym) = P.RigidBody(mass = 1.0e3, inertia = 3.0e3, x_G = [x, -0.3], x_ref = [x, 0.0],
                                    hydrostatics = :none, symbol = sym, space_domain_symbol = dsym, fe = _RC_FE)
  c1, c2 = bodyf(12.0, :ξ1, :Γ_1), bodyf(23.0, :ξ2, :Γ_2)
  springs = [P.RigidBodySpring(body_a = c, p_a = c.x_G .+ [dx, 0.0], K = [2.0e4 0; 0 5.0e4])
             for c in (c1, c2) for dx in (-1.0, 1.0)]
  p = [17.0, 0.2]
  ω = 2.0
  function forced(joint)
    physics = P.PhysicsParameters[c1, c2, springs..., joint]
    M, K, fmap, Y = _rc_dry_matrices(physics, tr)
    F = zeros(ComplexF64, size(K, 1)); F[1:3] = [1.0, -2.0, 0.5]       # load on body 1
    u = (K - ω^2 * M) \ F
    u[1:3], u[4:6], u[7:end]
  end
  ξ1, ξ2, λ = forced(P.RigidBodyJoint(body_a = c1, body_b = c2, point = p))
  Ta, Tb = P.point_motion_matrix(c1, p), P.point_motion_matrix(c2, p)
  @test norm((Ta*ξ1 - Tb*ξ2)[1:2]) < 1e-12 * norm(ξ1)
  @test norm((Ta*ξ1 - Tb*ξ2)[3]) > 1e-3 * norm(ξ1)          # rotation free
  errs = map((1.0e7, 1.0e8)) do β
    ξ1p, ξ2p, λp = forced(P.RigidBodyJoint(body_a = c1, body_b = c2, point = p, method = :penalty, penalty = β))
    @test isempty(λp)                                        # no multiplier unknown
    norm([ξ1p; ξ2p] - [ξ1; ξ2]) / norm([ξ1; ξ2])
  end
  @test errs[1] < 1e-2
  @test errs[1] / errs[2] ≈ 10 rtol = 0.05
end

# --------------------------------------------------------------------------
# Hinged pontoons = two rigid segments of a stiff beam with a free hinge
# (kᵣ = 0 joint, as in KhabakhpashevaBeamJointExample).
# --------------------------------------------------------------------------
@testset "Rigid-body connections — hinged pontoons vs. hinged stiff beam" begin
  ρw, g, mᵨ = 1025.0, 9.81, 0.9
  xb0, L1, L2 = 25.0, 4.0, 6.0
  xh = xb0 + L1
  ω = 1.5
  cfg = PH.FreqDomainConfig(ω = ω)

  tank_b = _rc_tank([(xb0, L1 + L2, :Γ_b)];
    joints = [G.JointDomain(location = [xh, 0.0], domain_symbol = :dΛj_1, normal_symbol = :n_Λ_j_1)])
  beam = P.EulerBernoulliBeam(L = L1 + L2, mᵨ = mᵨ, EIᵨ = 1.0e9, g = g, fe = _RC_FE,
                              joints = [P.JointRotationalSpring(:dΛj_1, :n_Λ_j_1, 0.0)])
  res_b = SM.simulate(SM.build_problem(tank_b, P.PhysicsParameters[_rc_fluid(ω = ω)..., beam], cfg))
  ηb = res_b.solution[3]

  tank_r = _rc_tank([(xb0, L1, :Γ_1), (xh, L2, :Γ_2)])
  b1 = _rc_pontoon(xb0, L1, :ξ1, :Γ_1; mᵨ = mᵨ)
  b2 = _rc_pontoon(xh, L2, :ξ2, :Γ_2; mᵨ = mᵨ)
  solve(joint) = (phys = P.PhysicsParameters[_rc_fluid(ω = ω)..., b1, b2, joint];
                  SM.simulate(SM.build_problem(tank_r, phys, cfg)))
  hinge = P.RigidBodyJoint(body_a = b1, body_b = b2, point = [xh, 0.0])
  @test P.num_constraints(hinge) == 1            # (heave, pitch) bodies: vertical only
  res_r = solve(hinge)
  q1, q2 = collect(SM.body_motion(res_r, b1)), collect(SM.body_motion(res_r, b2))

  # hinge: equal vertical displacement, different rotations
  uz(b, q, x) = P.rigid_body_displacement(b, q, [x, 0.0])[2]
  @test abs(uz(b1, q1, xh) - uz(b2, q2, xh)) < 1e-10 * abs(q1[1])
  @test abs(q1[2] - q2[2]) > 0.05 * abs(q1[2])

  xs = [range(xb0 + 0.3, xh - 0.3, length = 4); range(xh + 0.3, xb0 + L1 + L2 - 0.3, length = 5)]
  η_beam = ηb(Point.(xs, 0.0))
  η_body = [x < xh ? uz(b1, q1, x) : uz(b2, q2, x) for x in xs]
  @test maximum(abs, η_beam .- η_body) < 2e-3 * maximum(abs, η_body)
  # …and an unhinged (rigid) beam does not match
  stiff = P.EulerBernoulliBeam(L = L1 + L2, mᵨ = mᵨ, EIᵨ = 1.0e9, g = g, fe = _RC_FE)
  tank_s = _rc_tank([(xb0, L1 + L2, :Γ_b)])
  η_stiff = SM.simulate(SM.build_problem(tank_s, P.PhysicsParameters[_rc_fluid(ω = ω)..., stiff], cfg)).solution[3]
  @test maximum(abs, η_stiff(Point.(xs, 0.0)) .- η_body) > 2e-2 * maximum(abs, η_body)

  # penalty joint → multiplier joint, reactions consistent
  R = SM.joint_reaction(res_r, hinge)
  @test length(R) == 1 && abs(R[1]) > 0
  errs = map((1.0e7, 1.0e8)) do β
    jp = P.RigidBodyJoint(body_a = b1, body_b = b2, point = [xh, 0.0], method = :penalty, penalty = β)
    res_p = solve(jp)
    qp = [collect(SM.body_motion(res_p, b1)); collect(SM.body_motion(res_p, b2))]
    (norm(qp - [q1; q2]) / norm([q1; q2]), abs(SM.joint_reaction(res_p, jp)[1] - R[1]) / abs(R[1]))
  end
  @test errs[1][1] < 1e-2 && errs[1][2] < 1e-1
  @test errs[1][1] / errs[2][1] ≈ 10 rtol = 0.1
  @test errs[2][2] < errs[1][2]
end

# --------------------------------------------------------------------------
# Two connected bodies in waves: the coupled solve equals the response from
# the multi-body hydrodynamic coefficients (radiation of each body measured
# on both) plus the connection matrices.  Also checks reciprocity A₁₂ = A₂₁ᵀ.
# --------------------------------------------------------------------------
@testset "Rigid-body connections — two bodies vs. multi-body coefficients" begin
  ρw, g, ω = 1025.0, 9.81, 1.5
  cfg = PH.FreqDomainConfig(ω = ω)
  tank = _rc_tank([(22.0, 4.0, :Γ_1), (30.0, 6.0, :Γ_2)])
  Kx = zeros(3, 3); Kx[1, 1] = 3.0e3
  b1 = P.RigidBody(mass = ρw * 0.9 * 4.0, inertia = ρw * 0.9 * 4.0^3 / 12, x_G = [24.0, 0.0],
                   K_ext = Kx, symbol = :ξ1, space_domain_symbol = :Γ_1, fe = _RC_FE)
  b2 = _rc_pontoon(30.0, 6.0, :ξ2, :Γ_2)
  bodies = (b1, b2)
  spring = P.RigidBodySpring(body_a = b1, body_b = b2, p_a = [26.0, 0.0], p_b = [30.0, 0.0],
                             K = 2.0e4, B = 5.0e3, K_rot = 1.0e4)
  mooring = P.RigidBodySpring(body_a = b2, p_a = [36.0, 0.0], K = 1.0e3, direction = [1.0, 1.0])

  prob = SM.build_problem(tank, P.PhysicsParameters[_rc_fluid(ω = ω)..., b1, b2, spring, mooring], cfg)
  res = SM.simulate(prob)
  dom = SM.get_integration_domains(prob)
  ξ = [collect(SM.body_motion(res, b1)); collect(SM.body_motion(res, b2))]

  # Excitation (both bodies fixed) and radiation (each mode of each body)
  prob_d = SM.build_problem(tank, _rc_fluid(ω = ω), cfg)
  res_d = SM.simulate(prob_d)
  X = [PP.excitation_force(prob_d, res_d, b1); PP.excitation_force(prob_d, res_d, b2)]
  n1, n = P.num_modes(b1), P.num_modes(b1) + P.num_modes(b2)
  Z = zeros(ComplexF64, n, n)
  col = 0
  for b in bodies, mode in b.modes
    col += 1
    pr, rs = PP.solve_radiation(tank, _rc_fluid(ω = ω, incident = false), b, cfg; mode = mode)
    Z[:, col] = [PP.hydrodynamic_force(pr, rs, b1); PP.hydrodynamic_force(pr, rs, b2)]
  end
  A, B = real(Z) / ω^2, imag(Z) / ω
  @test A ≈ transpose(A) rtol = 1e-8
  @test B ≈ transpose(B) rtol = 1e-8
  @test norm(A[1:n1, n1+1:end]) > 1e-3 * norm(A)        # the bodies interact

  blkdiag(U, V) = [U zeros(size(U, 1), size(V, 2)); zeros(size(V, 1), size(U, 2)) V]
  Mb = blkdiag((P._active_block(b, P.rigid_body_mass_matrix(b)) for b in bodies)...)
  Cb = blkdiag((P.restoring_matrix(b, dom) for b in bodies)...)
  T1, T2 = P.point_motion_matrix(b1, spring.p_a), P.point_motion_matrix(b2, spring.p_b)
  Tm = P.point_motion_matrix(b2, mooring.p_a)
  Kc = [T1'*spring.K*T1 -T1'*spring.K*T2; -T2'*spring.K*T1 T2'*spring.K*T2] .+ blkdiag(zeros(n1, n1), Tm'*mooring.K*Tm)
  Bc = [T1'*spring.B*T1 -T1'*spring.B*T2; -T2'*spring.B*T1 T2'*spring.B*T2]
  ξ_ref = (-ω^2 * (Mb + A) - im * ω * (B + Bc) + Cb + Kc) \ X
  @test ξ ≈ ξ_ref rtol = 1e-8
  # the connection matters
  ξ_free = (-ω^2 * (Mb + A) - im * ω * B + Cb + blkdiag(zeros(n1, n1), Tm'*mooring.K*Tm)) \ X
  @test norm(ξ - ξ_free) > 1e-2 * norm(ξ)
end
