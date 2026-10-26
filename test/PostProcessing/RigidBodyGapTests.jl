using Test
using Gridap
using LinearAlgebra
using WaveSpec
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Simulation as SM
import HydroElasticFEM.PostProcessing as PP

# --------------------------------------------------------------------------
# Two boxes (breadth 2, draft 1) with a narrow gap (0.5) in water of depth 6:
# piston-mode resonance of the gap, and two finite-draft bodies coupled
# through the fluid and a fixed joint.
# --------------------------------------------------------------------------

const _GP = (H0 = 6.0, LΩ = 40.0, Bb = 2.0, d = 1.0, b = 0.5, x1 = 18.0, η0 = 0.01, ρw = 1025.0, g = 9.81)
const _GP_FE = PH.FESpaceConfig(order = 2, vector_type = Vector{ComplexF64})

_gp_tank(nx, ny) = G.TankDomain(L = _GP.LΩ, H = _GP.H0, nx = nx, ny = ny,
  map = x -> VectorValue(x[1], x[2] - _GP.H0),
  body_cutouts = [G.BodyCutout(L = _GP.Bb, d = _GP.d, x₀ = [_GP.x1, 0.0], domain_symbol = :Γ_1),
                  G.BodyCutout(L = _GP.Bb, d = _GP.d, x₀ = [_GP.x1 + _GP.Bb + _GP.b, 0.0], domain_symbol = :Γ_2)])

function _gp_fluid(ω; incident = true)
  p = _GP
  spec = WaveSpec.ContinuousSpectrums.RegularWave(2p.η0, 2π / ω)
  ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
  k = WaveSpec.AiryWaves.solve_wavenumber(ω, p.H0)
  sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                     1, 1, [ω], [k], [0.0], p.H0, 1)
  # complex incident amplitude (e^{−iωt}), inlet traction −2ik ϕ̂_I
  ϕI(x) = -im * p.g * p.η0 / ω * cosh(k * (x[2] + p.H0)) / cosh(k * p.H0) * exp(im * k * x[1])
  bcs = Any[P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout)]
  incident && push!(bcs, P.PrescribedInletPotentialBC(domain = :dΓin, forcing = x -> -2im * k * ϕI(x),
                                                      quantity = :traction))
  P.PhysicsParameters[
    P.PotentialFlow(ρw = p.ρw, g = p.g, sea_state = sea, boundary_conditions = [bcs...], fe = _GP_FE,
                    space_domain_symbol = :Ω),
    P.FreeSurface(ρw = p.ρw, g = p.g, βₕ = 0.5, fe = _GP_FE, space_domain_symbol = :Γκ)]
end

# |η| at the gap centre / η0, both boxes fixed (diffraction).
function _gp_gap_response(tank, ω)
  res = SM.simulate(SM.build_problem(tank, _gp_fluid(ω), PH.FreqDomainConfig(ω = ω)))
  abs(res.solution[2](Point(_GP.x1 + _GP.Bb + _GP.b / 2, 0.0))) / _GP.η0
end

# Peak of a sampled response (parabola through the three samples around the maximum).
function _gp_peak(ωs, r)
  i = clamp(argmax(r), 2, length(r) - 1)
  y1, y2, y3 = log.(r[i-1:i+1])
  h = ωs[i+1] - ωs[i]
  ωs[i] + h * (y1 - y3) / (2 * (y1 - 2y2 + y3)), maximum(r)
end

@testset "Two boxes: gap piston-mode resonance" begin
  p = _GP
  ωs = collect(2.3:0.05:2.7)
  r1 = [_gp_gap_response(_gp_tank(160, 24), ω) for ω in ωs]
  r2 = [_gp_gap_response(_gp_tank(320, 48), ω) for ω in ωs]
  ωp1, a1 = _gp_peak(ωs, r1)
  ωp2, a2 = _gp_peak(ωs, r2)
  # sharp resonance inside the sweep, far above the incident amplitude
  @test 2.35 < ωp2 < 2.65
  @test a2 > 5.0
  @test r2[1] < 0.5 * a2 && r2[end] < 0.5 * a2
  # converged in the mesh (observed: 2.4996 vs 2.4983, peak |η|/η0 ≈ 11.5)
  @test ωp1 ≈ ωp2 rtol = 0.01
  # piston-mode estimate for a gap of width b between hulls of draft d and
  # breadth B (deep water), ω² = g / (d + (b/π)(3/2 + ln(B/(2b)))), in the
  # form of Molin (2001), as recalled (formula not re-checked against the
  # paper); approximate, so only a loose band (observed: FEM 7.4 % below)
  ωM = sqrt(p.g / (p.d + p.b / π * (1.5 + log(p.Bb / (2p.b)))))
  @test ωp2 ≈ ωM rtol = 0.12
end

# Finite-draft box floating freely at the waterline, about its waterline centre.
function _gp_box(x0, sym, dsym)
  p = _GP
  m = p.ρw * p.Bb * p.d
  P.RigidBody(mass = m, inertia = m * (p.Bb^2 + p.d^2) / 12, x_G = [x0 + p.Bb / 2, -p.d / 2],
              x_ref = [x0 + p.Bb / 2, 0.0], hydrostatics = :from_mesh, ρw = p.ρw, g = p.g,
              symbol = sym, space_domain_symbol = dsym, fe = _GP_FE)
end

@testset "Two boxes: multi-body coefficients and a fixed joint" begin
  p = _GP
  ω = 2.0
  cfg = PH.FreqDomainConfig(ω = ω)
  tank = _gp_tank(160, 24)
  b1 = _gp_box(p.x1, :ξ1, :Γ_1)
  b2 = _gp_box(p.x1 + p.Bb + p.b, :ξ2, :Γ_2)
  bodies = (b1, b2)
  joint = P.RigidBodyJoint(body_a = b1, body_b = b2, point = [p.x1 + p.Bb + p.b / 2, 0.0], kind = :fixed)
  @test P.num_constraints(joint) == 3

  prob = SM.build_problem(tank, P.PhysicsParameters[_gp_fluid(ω)..., b1, b2, joint], cfg)
  res = SM.simulate(prob)
  dom = SM.get_integration_domains(prob)
  ξ1, ξ2 = collect(SM.body_motion(res, b1)), collect(SM.body_motion(res, b2))
  Ca, Cb = joint.H * P.point_motion_matrix(b1, joint.point), joint.H * P.point_motion_matrix(b2, joint.point)
  @test norm(Ca * ξ1 - Cb * ξ2) < 1e-10 * norm(ξ1)       # moves as one body

  # Multi-body hydrodynamic coefficients
  prob_d = SM.build_problem(tank, _gp_fluid(ω), cfg)
  res_d = SM.simulate(prob_d)
  X = [PP.excitation_force(prob_d, res_d, b1); PP.excitation_force(prob_d, res_d, b2)]
  Z = zeros(ComplexF64, 6, 6)
  col = 0
  for b in bodies, mode in b.modes
    col += 1
    pr, rs = PP.solve_radiation(tank, _gp_fluid(ω; incident = false), b, cfg; mode = mode)
    Z[:, col] = [PP.hydrodynamic_force(pr, rs, b1); PP.hydrodynamic_force(pr, rs, b2)]
  end
  A, B = real(Z) / ω^2, imag(Z) / ω
  @test A ≈ transpose(A) rtol = 1e-8                       # reciprocity, also across bodies
  @test B ≈ transpose(B) rtol = 1e-8
  @test norm(B[1:3, 4:6]) > 0.1 * norm(B[1:3, 1:3])        # strong interaction through the gap

  # Constrained response from the coefficients: saddle-point system with the
  # joint rows; the multiplier gives the joint reaction.
  blkdiag(U, V) = [U zeros(size(U, 1), size(V, 2)); zeros(size(V, 1), size(U, 2)) V]
  M = blkdiag((P.rigid_body_mass_matrix(b) for b in bodies)...)
  C = blkdiag((P.restoring_matrix(b, dom) for b in bodies)...)
  S = -ω^2 * (M + A) - im * ω * B + C
  Cj = [Ca -Cb]
  sol = [S Cj'; Cj zeros(3, 3)] \ [X; zeros(3)]
  @test [ξ1; ξ2] ≈ sol[1:6] rtol = 1e-8
  # reaction on body a: the constraint force −Cjᵀ μ enters as +T_aᵀ F, F = −μ
  @test SM.joint_reaction(res, joint) ≈ -sol[7:9] rtol = 1e-6
end
