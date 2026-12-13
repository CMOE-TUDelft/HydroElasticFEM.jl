using Gridap
using Gridap.FESpaces
using WaveSpec
using Printf

import HydroElasticFEM.Geometry as D
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Physics as P
import HydroElasticFEM.Simulation.FEOperators as FO

function _verification_airystate(; depth, period)
  spectrum = WaveSpec.ContinuousSpectrums.RegularWave(0.2, period)
  discrete_spectrum =
    WaveSpec.SpectralSpreading.DiscreteSpectralSpreading(spectrum; mess=false)
  spreading = WaveSpec.AngularSpreading.DiscreteAngularSpreading(0.0)
  ω = [2π / period]
  k = [WaveSpec.AiryWaves.solve_wavenumber(ω[1], depth)]
  θ = [0.0]
  WaveSpec.AiryWaves.AiryState(discrete_spectrum, spreading, 1, 1, ω, k, θ,
                                depth, 1)
end

"""
    potential_flow_airy_convergence(; levels=(4, 8, 16, 32), order=1)

Verify the linear potential-flow Laplace operator, prescribed inlet/free-surface
normal gradients, and outlet radiation condition against the exact Airy
velocity potential in a rectangular tank. Return absolute and relative L2
errors and observed mesh-refinement rates.
"""
function potential_flow_airy_convergence(; levels=(4, 8, 16, 32), order=1)
  L = 1.0
  depth = 1.0
  g = 9.81
  period = 2π / sqrt(g * tanh(1.0))
  state = _verification_airystate(; depth, period)
  k = state.k[1]
  vertical_shape(z) = cosh(k * z) / cosh(k * depth)
  exact(x) = exp(im * k * x[1]) * vertical_shape(x[2])

  boundary_conditions = P.AbstractPotentialFlowBC[
    P.PrescribedInletPotentialBC(
      domain=:dΓin,
      forcing=x -> -im * k * vertical_shape(x[2]),
      quantity=:normal_gradient,
    ),
    P.PrescribedInletPotentialBC(
      domain=:dΓfs,
      forcing=x -> k * tanh(k * depth) * exp(im * k * x[1]),
      quantity=:normal_gradient,
    ),
    P.RadiationBC(domain=:dΓout),
  ]
  fluid = P.PotentialFlow(
    g=g,
    sea_state=state,
    boundary_conditions=boundary_conditions,
    fe=PH.FESpaceConfig(order=order, vector_type=Vector{ComplexF64}),
  )

  errors = Float64[]
  exact_norms = Float64[]
  for nel in levels
    tank = D.TankDomain(L=L, H=depth, nx=nel, ny=nel)
    trians = D.build_triangulations(tank, D.build_model(tank))
    dom = D.get_integration_domains(trians; degree=2 * order + 2)
    Ω = trians[:Ω]
    dΩ = Measure(Ω, 2 * order + 2)

    reffe = ReferenceFE(lagrangian, Float64, order)
    V = TestFESpace(Ω, reffe, conformity=:H1,
                    vector_type=Vector{ComplexF64})
    U = TrialFESpace(V)
    X = MultiFieldFESpace([U])
    Y = MultiFieldFESpace([V])
    fmap = Dict(P.variable_symbol(fluid) => 1)

    a((u,), (v,)) = P.stiffness(
      fluid, dom, FO.FieldMap((u,), fmap), FO.FieldMap((v,), fmap))
    zero_forcing(x) = 0.0 + 0.0im
    l((v,)) = P.rhs(
      fluid, dom, FO.FieldMap((zero_forcing,), fmap), FO.FieldMap((v,), fmap))
    uh = solve(LUSolver(), AffineFEOperator(a, l, X, Y))[1]

    error_field = (uh - exact) * conj(uh - exact)
    exact_abs2(x) = real(exact(x) * conj(exact(x)))
    exact_field = exact_abs2
    push!(errors, sqrt(real(sum(∫(error_field)dΩ))))
    push!(exact_norms, sqrt(real(sum(∫(exact_field)dΩ))))
  end

  rates = [log(errors[i] / errors[i + 1]) / log(levels[i + 1] / levels[i])
           for i in eachindex(errors)[1:end-1]]
  relative_errors = errors ./ exact_norms
  (; levels=collect(levels), errors, relative_errors, rates)
end

if abspath(PROGRAM_FILE) == @__FILE__
  result = potential_flow_airy_convergence()
  println("nel       absolute L2 error   relative L2 error   observed rate")
  for i in eachindex(result.levels)
    rate = i == 1 ? "-" : string(round(result.rates[i - 1], digits=4))
    @printf("%-10d %-19.8e %-20.8e %s\n", result.levels[i],
            result.errors[i], result.relative_errors[i], rate)
  end
end
