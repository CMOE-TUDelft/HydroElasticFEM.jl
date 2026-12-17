using Gridap
using Gridap.Geometry
using Gridap.FESpaces
using Printf

import HydroElasticFEM.Geometry as D
import HydroElasticFEM.ParameterHandler as PH
import HydroElasticFEM.Physics as P
import HydroElasticFEM.Simulation.FEOperators as FO

"""
    membrane_exact_solution(x; L, Tρ, g, q)

Closed-form solution of `-Tρ*u'' + g*u = q` with homogeneous Dirichlet
conditions on `[0, L]`.
"""
function membrane_exact_solution(x; L, Tᵨ, g, q)
  λ = sqrt(g / Tᵨ)
  q / g * (1 - cosh(λ * (x[1] - L / 2)) / cosh(λ * L / 2))
end

function _membrane_problem(; L, nel, order)
  model = CartesianDiscreteModel((0, L), (nel,))
  Ω = Triangulation(model)
  dΩ = Measure(Ω, 2 * order + 2)
  dom = D.IntegrationDomains(dΓη=dΩ)

  reffe = ReferenceFE(lagrangian, Float64, order)
  V = TestFESpace(model, reffe, dirichlet_tags="boundary",
                  vector_type=Vector{Float64})
  U = TrialFESpace(V, 0.0)
  (; Ω, dΩ, dom, X=MultiFieldFESpace([U]), Y=MultiFieldFESpace([V]))
end

"""
    membrane_convergence(; L=1.0, Tρ=1.0, g=1.0, q=1.0,
                          levels=(4, 8, 16, 32), order=1)

Solve the membrane manufactured solution problem and return absolute and
relative L2 errors and observed rates. The reference solution is analytical
and is not evaluated by HydroElasticFEM's physics implementation.
"""
function membrane_convergence(; L=1.0, Tᵨ=1.0, g=1.0, q=1.0,
                                levels=(4, 8, 16, 32), order=1)
  membrane = P.Membrane(L=L, mᵨ=1.0, Tᵨ=Tᵨ, g=g,
                        fe=PH.FESpaceConfig(order=order,
                                            vector_type=Vector{Float64}))
  exact(x) = membrane_exact_solution(x; L, Tᵨ, g, q)
  errors = Float64[]
  exact_norms = Float64[]

  for nel in levels
    problem = _membrane_problem(; L, nel, order)
    symbol = P.variable_symbol(membrane)
    fmap = Dict(symbol => 1)
    a((u,), (v,)) = P.stiffness(membrane, problem.dom,
                                FO.FieldMap((u,), fmap),
                                FO.FieldMap((v,), fmap))
    load((v,)) = P.rhs(membrane, problem.dom,
                       FO.FieldMap((x -> q,), fmap),
                       FO.FieldMap((v,), fmap))
    operator = AffineFEOperator(a, load, problem.X, problem.Y)
    uh = solve(LUSolver(), operator)[1]
    error_field = (uh - exact) * (uh - exact)
    push!(errors, sqrt(sum(∫(error_field)problem.dΩ)))
    exact_squared(x) = exact(x) * exact(x)
    exact_field = exact_squared
    push!(exact_norms, sqrt(sum(∫(exact_field)problem.dΩ)))
  end

  rates = [log(errors[i] / errors[i + 1]) / log(levels[i + 1] / levels[i])
           for i in eachindex(errors)[1:end-1]]
  relative_errors = errors ./ exact_norms
  (; levels=collect(levels), errors, relative_errors, rates)
end

if abspath(PROGRAM_FILE) == @__FILE__
  result = membrane_convergence()
  println("nel       absolute L2 error   relative L2 error   observed rate")
  for i in eachindex(result.levels)
    rate = i == 1 ? "-" : string(round(result.rates[i - 1], digits=4))
    @printf("%-10d %-19.8e %-20.8e %s\n", result.levels[i],
            result.errors[i], result.relative_errors[i], rate)
  end
end
