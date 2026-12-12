using Test

include(joinpath(@__DIR__, "..", "..", "verification", "membrane_convergence.jl"))

@testset "Verification: membrane manufactured solution" begin
  result = membrane_convergence(levels=(4, 8, 16), order=1)

  @test all(isfinite, result.errors)
  @test result.errors[2] < result.errors[1]
  @test result.errors[3] < result.errors[2]
  @test result.rates[1] > 1.7
  @test result.rates[2] > 1.7
end
