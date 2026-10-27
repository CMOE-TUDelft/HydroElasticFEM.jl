module RigidPontoonExample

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
Tutorial: a floating rigid pontoon (2D, zero draft)
===================================================

A pontoon of length `Lp` and mass `mᵨ ρw Lp` (per unit width) floats on the
free surface of a 2D tank, in heave and pitch.  The tank has radiation
conditions at both ends and is driven by a regular incident wave of
amplitude `η0`.

- `pontoon_raos()` — heave and pitch RAOs over a range of frequencies, and
  the same motions from a free-free `EulerBernoulliBeam` with a very large
  rigidity (the rigid limit of the elastic structure).
- `pontoon_with_resonators()` — the pontoon carrying two mass–spring–damper
  resonators; the coupled solve is compared with the impedance formula built
  from the added mass `A`, damping `B` and excitation `X` of the bare
  pontoon.

Run with `julia --project -e 'include("examples/RigidPontoonExample.jl");
RigidPontoonExample.pontoon_raos(); RigidPontoonExample.pontoon_with_resonators()'`.
"""

const ρw, g = 1025.0, 9.81
const FE = PH.FESpaceConfig(order = 2, vector_type = Vector{ComplexF64})

# Tank of depth H0 (free surface at z = 0) with the pontoon (and optionally
# resonator points) on the free surface.
function tank(; H0 = 10.0, LΩ = 80.0, x0 = 38.0, Lp = 4.0, nx = 80, ny = 5, resonators = Float64[])
  G.TankDomain(L = LΩ, H = H0, nx = nx, ny = ny, map = x -> VectorValue(x[1], x[2] - H0),
    structure_domains = [G.StructureDomain(L = Lp, x₀ = [x0, 0.0], domain_symbol = :Γ_p)],
    resonator_domains = [G.ResonatorDomain(location = [xr, 0.0], trian_symbol = :Γ_p, delta_symbol = Symbol("δ$i"))
                         for (i, xr) in enumerate(resonators)])
end

"""
    fluid(ω; H0 = 10.0, η0 = 0.1, incident = true)

`PotentialFlow` and `FreeSurface` with radiation conditions at both ends and
(if `incident`) a regular wave of amplitude `η0` entering at the inlet.  The
incident potential is given as a complex Airy amplitude (time dependence
`e^{−iωt}`), `ϕ̂_I = −i g η0/ω cosh k(z+H)/cosh kH e^{ikx}`; the inlet
traction `−2ik ϕ̂_I` sends it in through the radiation condition.
"""
function fluid(ω; H0 = 10.0, η0 = 0.1, incident = true)
  spec = WaveSpec.ContinuousSpectrums.RegularWave(2η0, 2π / ω)
  ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
  k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
  sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                     1, 1, [ω], [k], [0.0], H0, 1)
  ϕI(x) = -im * g * η0 / ω * cosh(k * (x[2] + H0)) / cosh(k * H0) * exp(im * k * x[1])
  bcs = Any[P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout)]
  incident && push!(bcs, P.PrescribedInletPotentialBC(domain = :dΓin, quantity = :traction,
                                                      forcing = x -> -2im * k * ϕI(x)))
  P.PhysicsParameters[
    P.PotentialFlow(ρw = ρw, g = g, sea_state = sea, boundary_conditions = [bcs...], fe = FE),
    P.FreeSurface(ρw = ρw, g = g, βₕ = 0.5, fe = FE, space_domain_symbol = :Γκ)]
end

"""
    pontoon(; x0 = 38.0, Lp = 4.0, mᵨ = 0.9)

Zero-draft pontoon in heave and pitch about its centre, with the mass and
inertia of a uniform plate of mass `mᵨ ρw` per unit area.  Zero-draft
hydrostatics (`∫ g (ζ·N)(ξ·N)` on the wetted surface) is the default.
"""
pontoon(; x0 = 38.0, Lp = 4.0, mᵨ = 0.9) =
  P.RigidBody(mass = ρw * mᵨ * Lp, inertia = ρw * mᵨ * Lp^3 / 12, x_G = [x0 + Lp / 2, 0.0],
              modes = (:heave, :pitch), ρw = ρw, g = g, symbol = :ξ, space_domain_symbol = :Γ_p, fe = FE)

"""
    pontoon_raos(; ωs = 0.8:0.4:2.4, η0 = 0.1)

Heave RAO `|ξ₃|/η0` and pitch RAO `|α| L/(2η0)` of the pontoon, and of the
rigid limit of a floating Euler–Bernoulli beam (`EIᵨ = 1e9`; heave and pitch
from the deflection at the two ends).  Returns a vector of named tuples.
"""
function pontoon_raos(; ωs = 0.8:0.4:2.4, η0 = 0.1, Lp = 4.0, x0 = 38.0)
  t = tank(; Lp, x0)
  body = pontoon(; Lp, x0)
  beam = P.EulerBernoulliBeam(L = Lp, mᵨ = 0.9, EIᵨ = 1.0e9, g = g, fe = FE, symbol = :η,
                              space_domain_symbol = :Γ_p)
  out = []
  @printf("%6s %12s %12s %12s %12s\n", "ω", "heave RAO", "(beam)", "pitch RAO", "(beam)")
  for ω in ωs
    cfg = PH.FreqDomainConfig(ω = ω)
    ξ = collect(S.body_motion(S.simulate(S.build_problem(t, P.PhysicsParameters[fluid(ω; η0)..., body], cfg)), body))
    res_b = S.simulate(S.build_problem(t, P.PhysicsParameters[fluid(ω; η0)..., beam], cfg))
    ηh = res_b.solution[res_b.fmap[:η]]
    ηa, ηb = ηh(Point(x0, 0.0)), ηh(Point(x0 + Lp, 0.0))
    ξ_beam = [(ηa + ηb) / 2, -(ηb - ηa) / Lp]          # u_z = ξ₃ − α (x − x_G)
    r = (ω = ω, heave = abs(ξ[1]) / η0, heave_beam = abs(ξ_beam[1]) / η0,
         pitch = abs(ξ[2]) * Lp / 2 / η0, pitch_beam = abs(ξ_beam[2]) * Lp / 2 / η0)
    @printf("%6.2f %12.4f %12.4f %12.4f %12.4f\n", r.ω, r.heave, r.heave_beam, r.pitch, r.pitch_beam)
    push!(out, r)
  end
  return out
end

"""
    pontoon_with_resonators(; ω = 1.5, xr = [38.5, 41.5], M = [200, 300], K = …, C = [40, 0])

Pontoon with resonators at `xr` (attached through `ResonatorDomain`s on the
pontoon surface, `host_domain_symbol = :Γ_p`).  The resonators act on the
pontoon through the vertical displacement under each of them,
`u_z(x_r) = ξ·U(x_r)` (`vertical_shape`).  Prints the motion from the
coupled solve, from the impedance formula

    [−ω²(M + A) − iωB + C − Σ_r κ_r U_r U_rᵀ] ξ = X,
    κ_r = k̃_r ω² m_r / (k̃_r − ω² m_r),   k̃_r = K_r − iω C_r,

and without the resonators.
"""
function pontoon_with_resonators(; ω = 1.5, xr = [38.5, 41.5], M = [200.0, 300.0],
                                 K = [200.0 * 1.4^2, 300.0 * 1.6^2], C = [40.0, 0.0])
  t = tank(resonators = xr)
  body = pontoon()
  n = length(xr)
  ra = P.ResonatorArray([P.ResonatorSingle(M = M[i], K = K[i], C = C[i], ρw = ρw, symbol = Symbol("q$i"),
                                           host_domain_symbol = :Γ_p, delta_domain_symbol = Symbol("δ$i"), fe = FE)
                         for i in 1:n])
  cfg = PH.FreqDomainConfig(ω = ω)
  prob = S.build_problem(t, P.PhysicsParameters[fluid(ω)..., body, ra], cfg)
  ξ = collect(S.body_motion(S.simulate(prob), body))

  A, B = PP.radiation_coefficients(t, fluid(ω; incident = false), body, cfg)
  prob_d = S.build_problem(t, fluid(ω), cfg)
  X = PP.excitation_force(prob_d, S.simulate(prob_d), body)
  dom = S.get_integration_domains(prob)
  Mb = P.rigid_body_mass_matrix(body)[P._mode_indices(body), P._mode_indices(body)]
  Z = -ω^2 * (Mb + A) - im * ω * B + P.restoring_matrix(body, dom)
  for i in 1:n
    U = collect(Tuple(P.vertical_shape(body)([xr[i], 0.0])))
    k̃ = K[i] - im * ω * C[i]
    Z -= k̃ * ω^2 * M[i] / (k̃ - ω^2 * M[i]) * U * U'
  end
  ξ_formula = Z \ X
  ξ_bare = PP.rigid_body_response(body, dom, ω, A, B, X)
  println("            heave                      pitch")
  for (name, v) in (("coupled", ξ), ("formula", ξ_formula), ("no resonators", ξ_bare))
    @printf("%-14s %10.5f%+10.5fi  %10.5f%+10.5fi\n", name, real(v[1]), imag(v[1]), real(v[2]), imag(v[2]))
  end
  return (; ξ, ξ_formula, ξ_bare)
end

end # module
