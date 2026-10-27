module RigidBargeExample

using Gridap
using LinearAlgebra
using Printf
using WaveSpec

using HydroElasticFEM: PKG_ROOT
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Physics as P
import HydroElasticFEM.Simulation as S
import HydroElasticFEM.PostProcessing as PP

# Independent reference: matched eigenfunction expansion for a 2D box
# (Zheng, You & Shen 2004), used by the test suite.
include(joinpath(PKG_ROOT, "test", "PostProcessing", "BoxEigenfunctionReference.jl"))

"""
Tutorial: a finite-draft barge (2D)
===================================

A rectangular barge (breadth `Lb`, draft `d`) is cut out of the Cartesian
tank with `BodyCutout`; its wetted surface (bottom and sides) is tagged
`:Γ_b`.  `hydrostatics = :from_mesh` builds the hydrostatic matrix from
integrals over that surface.

- `barge_coefficients()` — added mass and radiation damping in surge, heave
  and pitch (about the waterline centre) from three radiation problems,
  against the eigenfunction-matching reference.  The error decreases like
  h^{4/3} (corner singularity) as the mesh is refined.
- `barge_free_decay()` — time-domain heave free decay of a narrower box
  (breadth 4, draft 2; the wide barge is too strongly damped for a clean
  decay); its frequency and damping are compared with `ω² = C / (m + A(ω))`
  and `ζ = B / (2 (m + A) ω)` from the frequency-domain coefficients.  The
  first cycle agrees to about 1 %; later cycles drift by a few percent
  because `A` and `B` depend on frequency (fluid memory).

Run with `julia --project -e 'include("examples/RigidBargeExample.jl");
RigidBargeExample.barge_coefficients(); RigidBargeExample.barge_free_decay()'`.
"""

const ρw, g, H0 = 1025.0, 9.81, 10.0

tank(; nx = 160, ny = 20, Lb = 10.0, d = 2.0, x0 = 35.0) =
  G.TankDomain(L = 80.0, H = H0, nx = nx, ny = ny, map = x -> VectorValue(x[1], x[2] - H0),
    body_cutouts = [G.BodyCutout(L = Lb, d = d, x₀ = [x0, 0.0], domain_symbol = :Γ_b)])

function fluid(ω, vector_type)
  fe = PH.FESpaceConfig(order = 2, vector_type = vector_type)
  spec = WaveSpec.ContinuousSpectrums.RegularWave(0.2, 2π / ω)
  ds = WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spec; mess = false)
  k = WaveSpec.AiryWaves.solve_wavenumber(ω, H0)
  sea = WaveSpec.AiryWaves.AiryState(ds, WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0),
                                     1, 1, [ω], [k], [0.0], H0, 1)
  P.PhysicsParameters[
    P.PotentialFlow(ρw = ρw, g = g, sea_state = sea, fe = fe,
                    boundary_conditions = [P.RadiationBC(domain = :dΓin), P.RadiationBC(domain = :dΓout)]),
    P.FreeSurface(ρw = ρw, g = g, βₕ = 0.5, fe = fe, space_domain_symbol = :Γκ)]
end

# Freely floating barge (ρV = m), reference point at the waterline centre.
function barge(vector_type; Lb = 10.0, d = 2.0, x0 = 35.0, modes = (:surge, :heave, :pitch))
  m = ρw * Lb * d
  P.RigidBody(mass = m, inertia = m * (Lb^2 + d^2) / 12, x_G = [x0 + Lb / 2, -d / 2],
              x_ref = [x0 + Lb / 2, 0.0], modes = modes, hydrostatics = :from_mesh, ρw = ρw, g = g,
              symbol = :ξ, space_domain_symbol = :Γ_b,
              fe = PH.FESpaceConfig(order = 2, vector_type = vector_type))
end

"""
    barge_coefficients(; ω = 1.5, meshes = ((80, 10), (160, 20), (320, 20)))

Diagonal added mass and damping of the barge on each mesh, and the
eigenfunction-matching reference.  Returns `(A, B, Aref, Bref)` of the
finest mesh.
"""
function barge_coefficients(; ω = 1.5, meshes = ((80, 10), (160, 20), (320, 20)))
  Aref, Bref = box_radiation_reference(b = 5.0, d = 2.0, h = H0, ω = ω, ρ = ρw, g = g, M = 60)
  body = barge(Vector{ComplexF64})
  A = B = nothing
  @printf("%10s %10s %10s %10s %10s %10s %10s\n", "mesh", "A11", "A22", "A33", "B11", "B22", "B33")
  for (nx, ny) in meshes
    A, B = PP.radiation_coefficients(tank(; nx, ny), fluid(ω, Vector{ComplexF64}), body,
                                     PH.FreqDomainConfig(ω = ω))
    @printf("%10s %10.1f %10.1f %10.1f %10.1f %10.1f %10.1f\n", "$(nx)×$(ny)", diag(A)..., diag(B)...)
  end
  @printf("%10s %10.1f %10.1f %10.1f %10.1f %10.1f %10.1f\n", "reference", diag(Aref)..., diag(Bref)...)
  return (; A, B, Aref, Bref)
end

"""
    barge_free_decay(; Lb = 4.0, ξ0 = 0.1, periods = 4, steps = 40)

Heave free decay of a box of breadth `Lb` and draft 2 from `ξ0` at rest.  Prints the period and the
logarithmic decrement of each cycle and the frequency-domain prediction.
Returns the time series `(t, ξ)`.
"""
function barge_free_decay(; Lb = 4.0, ξ0 = 0.1, periods = 4, steps = 40)
  # natural frequency from the frequency-domain added mass (fixed point)
  x0 = 40.0 - Lb / 2
  bodyc = barge(Vector{ComplexF64}; Lb, x0, modes = (:heave,))
  m, C = bodyc.mass, ρw * g * Lb
  ω, ζ = 1.5, 0.0
  t = tank(; Lb, x0)
  for _ in 1:4
    A, B = PP.radiation_coefficients(t, fluid(ω, Vector{ComplexF64}), bodyc, PH.FreqDomainConfig(ω = ω))
    ω = sqrt(C / (m + A[1]))
    ζ = B[1] / (2 * (m + A[1]) * ω)
  end
  @printf("frequency domain: ω_n = %.4f rad/s, ζ = %.4f, damped ω = %.4f rad/s\n", ω, ζ, ω * sqrt(1 - ζ^2))

  # time domain (the radiation conditions are tuned to ω_n)
  T = 2π / ω
  body = barge(Vector{Float64}; Lb, x0, modes = (:heave,))
  prob = S.build_problem(t, P.PhysicsParameters[fluid(ω, Vector{Float64})..., body],
                         PH.TimeDomainConfig(t₀ = 0.0, tf = periods * T))
  fmap = S.get_field_map(prob)
  X0 = S.get_test_fe_space(prob)(0.0)
  v0 = zeros(num_free_dofs(X0))
  v0[sum(num_free_dofs(X0.spaces[i]) for i in 1:fmap[:ξ]-1)+1] = ξ0
  u, z = FEFunction(X0, v0), zero(X0)
  nf = length(fmap)
  tc = PH.TimeConfig(Δt = T / steps, t₀ = 0.0, tf = periods * T, ρ∞ = 1.0,
                     u0 = [u[i] for i in 1:nf], u0t = [z[i] for i in 1:nf], u0tt = [z[i] for i in 1:nf])
  ts, ξs = [0.0], [ξ0]
  for (tn, uh) in S.simulate(prob, tc).solution
    push!(ts, tn)
    push!(ξs, get_free_dof_values(uh[fmap[:ξ]])[1])
  end
  down = [ts[i] + (ts[i+1] - ts[i]) * ξs[i] / (ξs[i] - ξs[i+1]) for i in 1:length(ts)-1 if ξs[i] > 0 >= ξs[i+1]]
  peaks = [ξs[i] for i in 2:length(ξs)-1 if ξs[i-1] < ξs[i] >= ξs[i+1] && ξs[i] > 0]
  for i in 1:min(length(down), length(peaks))-1
    @printf("time domain, cycle %d: ω = %.4f rad/s, ζ = %.4f\n", i, 2π / (down[i+1] - down[i]),
            log(peaks[i] / peaks[i+1]) / 2π)
  end
  return (t = ts, ξ = ξs)
end

end # module
