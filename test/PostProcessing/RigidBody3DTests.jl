using Test
using Gridap
using LinearAlgebra
using WaveSpec
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Simulation as SM
import HydroElasticFEM.PostProcessing as PP

const _R3_FE = PH.FESpaceConfig(order = 2, vector_type = Vector{ComplexF64})

# Fluid of a 2D or 3D tank (vertical coordinate last) with radiation at both
# ends and, optionally, an incident Airy wave from the inlet (complex
# amplitude, e^{−iωt}; inlet traction −2ik ϕ̂_I).
function _r3_fluid(ω, H0; incident::Bool, dim = 2, ρw = 1025.0, g = 9.81, η0 = 0.1)
  spec = WaveSpec.ContinuousSpectrums.RegularWave(2η0, 2π / ω)
  ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
  k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
  sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                     1, 1, [ω], [k], [0.0], H0, 1)
  ϕI(x) = -im * g * η0 / ω * cosh(k * (x[end] + H0)) / cosh(k * H0) * exp(im * k * x[1])
  bcs = Any[P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout)]
  incident && push!(bcs, P.PrescribedInletPotentialBC(domain = :dΓin, forcing = x -> -2im * k * ϕI(x),
                                                      quantity = :traction))
  P.PhysicsParameters[
    P.PotentialFlow(dim = dim, ρw = ρw, g = g, sea_state = sea, boundary_conditions = [bcs...], fe = _R3_FE,
                    space_domain_symbol = :Ω),
    P.FreeSurface(dim = dim, ρw = ρw, g = g, βₕ = 0.5, fe = _R3_FE, space_domain_symbol = :Γκ)]
end

# Added mass, damping and excitation of `body` in `tank`.
function _r3_coefficients(tank, body, ω, H0)
  cfg = PH.FreqDomainConfig(ω = ω)
  dim = body.ambient_dim
  A, B = PP.radiation_coefficients(tank, _r3_fluid(ω, H0; incident = false, dim), body, cfg)
  prob_d = SM.build_problem(tank, _r3_fluid(ω, H0; incident = true, dim), cfg)
  X = PP.excitation_force(prob_d, SM.simulate(prob_d), body)
  A, B, X
end

# --------------------------------------------------------------------------
# A box spanning the whole width W of a 3D channel (lateral walls on its
# sides) has a y-independent solution, which the 3D P2 space contains: its
# surge, heave and pitch coefficients and motions are W times the 2D ones on
# the same (x, z) mesh, to round-off.
# --------------------------------------------------------------------------
@testset "3D rigid body — channel-wide box equals the 2D barge" begin
  ρw, H0, ω, Lb, d, W = 1025.0, 10.0, 1.5, 10.0, 2.0, 1.0
  m2 = ρw * Lb * d
  I2 = m2 * (Lb^2 + d^2) / 12
  tank2 = G.TankDomain(L = 80.0, H = H0, nx = 80, ny = 10, map = x -> VectorValue(x[1], x[2] - H0),
    body_cutouts = [G.BodyCutout(L = Lb, d = d, x₀ = [35.0, 0.0])])
  tank3 = G.TankDomain(L = 80.0, W = W, H = H0, nx = 80, ny = 1, nz = 10,
    map = x -> VectorValue(x[1], x[2], x[3] - H0),
    body_cutouts = [G.BodyCutout(L = Lb, W = W, d = d, x₀ = [35.0, 0.0, 0.0])])
  b2 = P.RigidBody(mass = m2, inertia = I2, x_G = [40.0, -d / 2], x_ref = [40.0, 0.0],
                   hydrostatics = :from_mesh, fe = _R3_FE)
  b3 = P.RigidBody(mass = m2 * W, inertia = Diagonal([1.0, I2 * W, 1.0]), x_G = [40.0, W / 2, -d / 2],
                   x_ref = [40.0, W / 2, 0.0], modes = (:surge, :heave, :pitch), hydrostatics = :from_mesh,
                   fe = _R3_FE)
  A2, B2, X2 = _r3_coefficients(tank2, b2, ω, H0)
  A3, B3, X3 = _r3_coefficients(tank3, b3, ω, H0)
  @test A3 ≈ W * A2 rtol = 1e-8
  @test B3 ≈ W * B2 rtol = 1e-8
  @test X3 ≈ W * X2 rtol = 1e-8

  # coupled solves
  solve(tank, b) = (prob = SM.build_problem(tank, P.PhysicsParameters[_r3_fluid(ω, H0; incident = true, dim = b.ambient_dim)..., b],
                                            PH.FreqDomainConfig(ω = ω));
                    (collect(SM.body_motion(SM.simulate(prob), b)), P.restoring_matrix(b, SM.get_integration_domains(prob))))
  ξ2, C2 = solve(tank2, b2)
  ξ3, C3 = solve(tank3, b3)
  @test C3 ≈ W * C2 rtol = 1e-10
  @test ξ3 ≈ ξ2 rtol = 1e-8
end

# --------------------------------------------------------------------------
# Free-floating box with all six modes in a 3D tank: A and B symmetric, B
# positive semidefinite, the (surge, heave, pitch) and (sway, roll, yaw)
# groups uncoupled (the box and the tank are symmetric about y = W/2), and
# the coupled solve equals the response from (A, B, X).  Head waves move
# only the symmetric modes.
# --------------------------------------------------------------------------
@testset "3D rigid body — six-mode box" begin
  ρw, H0, ω = 1025.0, 4.0, 2.0
  L, Wb, d = 4.0, 2.0, 1.0
  tank = G.TankDomain(L = 24.0, W = 8.0, H = H0, nx = 24, ny = 8, nz = 4,
    map = x -> VectorValue(x[1], x[2], x[3] - H0),
    body_cutouts = [G.BodyCutout(L = L, W = Wb, d = d, x₀ = [10.0, 3.0, 0.0])])
  m = ρw * L * Wb * d
  body = P.RigidBody(mass = m, inertia = m * Diagonal([Wb^2 + d^2, L^2 + d^2, L^2 + Wb^2]) / 12,
                     x_G = [12.0, 4.0, -d / 2], x_ref = [12.0, 4.0, 0.0], hydrostatics = :from_mesh, fe = _R3_FE)
  @test P.num_modes(body) == 6
  A, B, X = _r3_coefficients(tank, body, ω, H0)
  @test A ≈ transpose(A) rtol = 1e-8
  @test B ≈ transpose(B) rtol = 1e-8
  @test minimum(eigvals(Symmetric((B + B') / 2))) > -1e-8 * norm(B)
  sym, anti = [1, 3, 5], [2, 4, 6]
  @test norm(A[sym, anti]) < 1e-8 * norm(A)
  @test norm(B[sym, anti]) < 1e-8 * norm(B)
  @test norm(X[anti]) < 1e-8 * norm(X)

  prob = SM.build_problem(tank, P.PhysicsParameters[_r3_fluid(ω, H0; incident = true, dim = 3)..., body],
                          PH.FreqDomainConfig(ω = ω))
  ξ = collect(SM.body_motion(SM.simulate(prob), body))
  M = P.rigid_body_mass_matrix(body)
  C = P.restoring_matrix(body, SM.get_integration_domains(prob))
  @test C[3, 3] ≈ ρw * 9.81 * L * Wb rtol = 1e-10
  @test ξ ≈ (-ω^2 * (M + A) - im * ω * B + C) \ X rtol = 1e-8
  @test norm(ξ[anti]) < 1e-8 * norm(ξ)
end
