using Test

include(joinpath(@__DIR__, "..", "..", "verification",
                 "potential_flow_airy_convergence.jl"))

@testset "Verification: potential flow Airy solution" begin
  result = potential_flow_airy_convergence(levels=(4, 8, 16, 32), order=1)

  @test all(isfinite, result.errors)
  @test all(diff(result.errors) .< 0)
  @test all(result.rates .> 1.7)
  @test maximum(abs.(result.rates[end-1:end] .- 2.0)) < 0.02
  @test result.relative_errors[end] < 1e-3
end
