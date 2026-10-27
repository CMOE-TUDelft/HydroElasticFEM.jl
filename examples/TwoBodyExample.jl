module TwoBodyExample

using Gridap
using LinearAlgebra
using Printf
using WaveSpec

import HydroElasticFEM.Geometry as G
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Physics as P
import HydroElasticFEM.Simulation as S
import HydroElasticFEM.PostProcessing as PP

"""
Tutorial: connected rigid bodies (2D)
=====================================

Two zero-draft pontoons on the free surface of a 2D tank, in heave and
pitch, driven by a regular incident wave.

- `hinged_pontoons()` — the pontoons are hinged at their common end with a
  `RigidBodyJoint`.  With `method = :multiplier` the joint reaction is an
  unknown of the problem (`joint_reaction`); `method = :penalty` (the only
  option in the time domain) converges to it like `1/β`.
- `two_body_wec()` — a wave energy converter: the pontoons are not hinged but
  linked by a power take-off, a linear damper on their relative vertical
  motion (`RigidBodySpring` with `B`), plus a weak spring.  Prints the
  absorbed power and the capture width (absorbed power / incident energy
  flux) for a range of PTO damping coefficients.

Run with `julia --project -e 'include("examples/TwoBodyExample.jl");
TwoBodyExample.hinged_pontoons(); TwoBodyExample.two_body_wec()'`.
"""

const ρw, g, H0 = 1025.0, 9.81, 10.0
const FE = PH.FESpaceConfig(order = 2, vector_type = Vector{ComplexF64})

# Tank with two pontoons, [x0, x0 + L1] and [x0 + L1 + gap, … + L2].
tank(; x0 = 34.0, L1 = 4.0, L2 = 6.0, gap = 0.0) =
  G.TankDomain(L = 80.0, H = H0, nx = 80, ny = 5, map = x -> VectorValue(x[1], x[2] - H0),
    structure_domains = [G.StructureDomain(L = L1, x₀ = [x0, 0.0], domain_symbol = :Γ_1),
                         G.StructureDomain(L = L2, x₀ = [x0 + L1 + gap, 0.0], domain_symbol = :Γ_2)])

function fluid(ω; η0 = 0.1)
  spec = WaveSpec.ContinuousSpectrums.RegularWave(2η0, 2π / ω)
  ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
  k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
  sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                     1, 1, [ω], [k], [0.0], H0, 1)
  # complex incident amplitude (e^{−iωt}); inlet traction −2ik ϕ̂_I
  ϕI(x) = -im * g * η0 / ω * cosh(k * (x[2] + H0)) / cosh(k * H0) * exp(im * k * x[1])
  bcs = [P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout),
         P.PrescribedInletPotentialBC(domain = :dΓin, quantity = :traction, forcing = x -> -2im * k * ϕI(x))]
  P.PhysicsParameters[
    P.PotentialFlow(ρw = ρw, g = g, sea_state = sea, boundary_conditions = bcs, fe = FE),
    P.FreeSurface(ρw = ρw, g = g, βₕ = 0.5, fe = FE, space_domain_symbol = :Γκ)], k
end

pontoon(x0, L, sym, dsym; mᵨ = 0.9) =
  P.RigidBody(mass = ρw * mᵨ * L, inertia = ρw * mᵨ * L^3 / 12, x_G = [x0 + L / 2, 0.0],
              modes = (:heave, :pitch), ρw = ρw, g = g, symbol = sym, space_domain_symbol = dsym, fe = FE)

"""
    hinged_pontoons(; ω = 1.5, βs = (1e6, 1e7, 1e8))

Motions and hinge reaction (vertical force per unit width) of two hinged
pontoons, exact (Lagrange multiplier) and with penalty joints.
"""
function hinged_pontoons(; ω = 1.5, βs = (1.0e6, 1.0e7, 1.0e8))
  t = tank()
  b1, b2 = pontoon(34.0, 4.0, :ξ1, :Γ_1), pontoon(38.0, 6.0, :ξ2, :Γ_2)
  fl, _ = fluid(ω)
  cfg = PH.FreqDomainConfig(ω = ω)
  function solve(joint)
    res = S.simulate(S.build_problem(t, P.PhysicsParameters[fl..., b1, b2, joint], cfg))
    [collect(S.body_motion(res, b1)); collect(S.body_motion(res, b2))], S.joint_reaction(res, joint)
  end
  hinge = P.RigidBodyJoint(body_a = b1, body_b = b2, point = [38.0, 0.0])
  ξ, R = solve(hinge)
  @printf("%-12s %12s %12s %12s %12s %14s\n", "", "|ξ3,1|", "|α1|", "|ξ3,2|", "|α2|", "|R| (N/m)")
  @printf("%-12s %12.5f %12.5f %12.5f %12.5f %14.2f\n", "multiplier", abs.(ξ)..., abs(R[1]))
  for β in βs
    ξp, Rp = solve(P.RigidBodyJoint(body_a = b1, body_b = b2, point = [38.0, 0.0], method = :penalty, penalty = β))
    @printf("%-12s %12.5f %12.5f %12.5f %12.5f %14.2f\n", @sprintf("β = %.0e", β), abs.(ξp)..., abs(Rp[1]))
  end
  return (; ξ, R)
end

"""
    two_body_wec(; ω = 1.5, Bs = [1e3, 3e3, 1e4, 3e4, 1e5], gap = 2.0)

Two pontoons linked by a vertical PTO damper `B` (and a spring `K = 1e3`)
between their facing ends.  The absorbed power is
`P = ½ω² Re(ξᴴ B_c ξ)`, with `B_c` the damping matrix of the connection on
the two bodies' modes.
"""
function two_body_wec(; ω = 1.5, Bs = [1.0e3, 3.0e3, 1.0e4, 3.0e4, 1.0e5], gap = 2.0, η0 = 0.1)
  t = tank(; gap)
  x2 = 38.0 + gap
  b1, b2 = pontoon(34.0, 4.0, :ξ1, :Γ_1), pontoon(x2, 6.0, :ξ2, :Γ_2)
  fl, k = fluid(ω; η0)
  cfg = PH.FreqDomainConfig(ω = ω)
  flux = PP.energy_flux(η0, k, H0; ρw = ρw, g = g)
  @printf("%10s %14s %16s\n", "B (Ns/m²)", "P (W/m)", "capture width")
  out = []
  for B in Bs
    pto = P.RigidBodySpring(body_a = b1, body_b = b2, p_a = [38.0, 0.0], p_b = [x2, 0.0],
                            K = 1.0e3, B = B, direction = [0.0, 1.0])
    res = S.simulate(S.build_problem(t, P.PhysicsParameters[fl..., b1, b2, pto], cfg))
    ξ = [collect(S.body_motion(res, b1)); collect(S.body_motion(res, b2))]
    Ta, Tb = P.point_motion_matrix(b1, pto.p_a), P.point_motion_matrix(b2, pto.p_b)
    T = [Ta -Tb]                                    # relative motion of the PTO points
    Pabs = PP.rigid_body_dissipated_power(ξ, ω, T' * pto.B * T)
    @printf("%10.0f %14.3f %16.4f\n", B, Pabs, Pabs / flux)
    push!(out, (B = B, power = Pabs, capture_width = Pabs / flux))
  end
  return out
end

end # module
