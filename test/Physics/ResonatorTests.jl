using Test
import HydroElasticFEM.Geometry as G
import HydroElasticFEM.Physics as P

@testset "ResonatorSingle struct" begin
  resn = P.ResonatorSingle(M=1e3, K=5.9e3, C=0.0)
  @test resn.M == 1e3
  @test resn.ωn1 ≈ sqrt(5.9e3 / 1e3)

  # Defaults: C and derived ωn1
  resn_def = P.ResonatorSingle(M=1e3, K=5.9e3)
  @test resn_def.C == 0.0
  @test resn_def.ωn1 ≈ sqrt(5.9e3 / 1e3)
end

# Contract from d1b67d7, as accepted by the coordinator (s3-00-integration):
# signed or zero finite M, K and C; finite ρw > 0; ωn1 = √(K/M) as a
# Float64, or `nothing` when M = 0 or K/M < 0. Oracle: closed-form √(K/M).
@testset "Resonator parameter contract" begin
  quiet(r) = redirect_stdout(() -> P.print_parameters(r), devnull)
  for (M, K, expected) in ((1.0, -4.0, nothing), (-1.0, 4.0, nothing),
                           (-1.0, -4.0, 2.0), (1.0, 0.0, 0.0),
                           (4.0, 9.0, 1.5))
    r = P.ResonatorSingle(M=M, K=K, C=-3.0, ρw=2.0)
    @test r.C == -3.0
    @test r.ωn1 == expected
    @test only(P.resonator_array(1, M, K, -3.0; ρw=2.0)).ωn1 == expected
    @test only(P.resonator_array(1, [M], [K], [-3.0]; ρw=2.0)).ωn1 ==
          expected
    @test quiet(r) === nothing
  end
  for K in (0.0, 4.0, -4.0)
    r = P.ResonatorSingle(M=0.0, K=K)
    @test isnothing(r.ωn1)
    @test isnothing(only(P.resonator_array(1, 0.0, K, 0.0)).ωn1)
    @test quiet(r) === nothing
  end

  # Explicit ωn1: finite real (converted to Float64) or nothing.
  @test P.ResonatorSingle(M=1.0, K=1.0, ωn1=3).ωn1 === 3.0
  @test isnothing(P.ResonatorSingle(M=1.0, K=1.0, ωn1=nothing).ωn1)
  @test_throws ArgumentError P.ResonatorSingle(M=0.0, K=1.0, ωn1=1.0)
  @test_throws ArgumentError P.ResonatorSingle(M=1.0, K=-1.0, ωn1=2im)
  @test_throws ArgumentError P.ResonatorSingle(M=1.0, K=1.0, ωn1=Inf)
  # K/M overflows Float64, so no finite default frequency exists.
  @test_throws ArgumentError P.ResonatorSingle(M=nextfloat(0.0),
                                                K=floatmax(Float64))

  @test_throws ArgumentError("resonator ρw must be positive (got -1.0)") (
    P.ResonatorSingle(M=1.0, K=1.0, ρw=-1.0))
  for (name, value) in ((:M, Inf), (:K, NaN), (:C, -Inf),
                        (:ρw, Inf), (:ρw, 0.0), (:ρw, -1025.0))
    params = merge((M=1.0, K=2.0, C=0.0, ρw=1.0),
                   NamedTuple{(name,)}((value,)))
    @test_throws ArgumentError P.ResonatorSingle(; params...)
    @test_throws ArgumentError P.resonator_array(
      1, params.M, params.K, params.C; ρw=params.ρw)
    @test_throws ArgumentError P.resonator_array(
      1, [params.M], [params.K], [params.C]; ρw=params.ρw)
  end
  @test_throws ArgumentError P.resonator_array(2, 1.0, 1.0, 0.0;
                                               variable_symbols=[:q1])
  @test_throws ArgumentError P.resonator_array(
    2, [1.0, 1.0], [1.0, 1.0], [0.0, 0.0]; variable_symbols=[:q1])
end

# Audit of every constructor path against the PI policy (s3-02): the
# error is an ArgumentError naming the parameter and the offending value,
# whichever path (keyword default for ωn1, explicit ωn1, array helpers)
# reaches it first. Evidence level: unit (contract).
@testset "Resonator contract: informative errors on every path" begin
  msg(name, value) =
    "resonator $name must be a finite real value (got $value)"
  # Non-real M or K previously failed inside the ωn1 default with a
  # MethodError from _resonator_frequency, before any validation ran.
  for (name, value) in ((:M, "a"), (:K, "a"), (:M, 1.0 + 0im),
                        (:K, nothing), (:M, missing))
    params = merge((M=1.0, K=2.0), NamedTuple{(name,)}((value,)))
    @test_throws ArgumentError(msg(name, value)) P.ResonatorSingle(;
                                                       params...)
  end
  # ωn1 = √(K/M) ≥ 0 is real only when M ≠ 0 and K/M ≥ 0 (policy: it is
  # `nothing` otherwise), so an explicit value may not contradict that.
  @test_throws ArgumentError(
    "resonator ωn1 must be nothing when K/M < 0 (got 3.0 for K/M = -4.0)"
  ) P.ResonatorSingle(M=1.0, K=-4.0, ωn1=3.0)
  @test_throws ArgumentError(
    "resonator ωn1 must be nonnegative (got -2.0)"
  ) P.ResonatorSingle(M=1.0, K=4.0, ωn1=-2.0)
  @test P.ResonatorSingle(M=1.0, K=-4.0, ωn1=nothing).ωn1 === nothing
  @test P.ResonatorSingle(M=1.0, K=0.0, ωn1=0.0).ωn1 === 0.0
  # Array helpers name the mismatched argument and its length.
  @test_throws ArgumentError(
    "K must have length N = 2 (got length 1)"
  ) P.resonator_array(2, [1.0, 1.0], [1.0], [0.0, 0.0])
  @test_throws ArgumentError(
    "variable_symbols must have length N = 2 (got length 1)"
  ) P.resonator_array(2, [1.0, 1.0], [1.0, 1.0], [0.0, 0.0];
                      variable_symbols=[:q1])
  @test_throws ArgumentError(
    "delta_domain_symbols must have length N = 2 (got length 3)"
  ) P.resonator_array(2, 1.0, 1.0, 0.0;
                      delta_domain_symbols=[:a, :b, :c])
  # The vector helper names the offending entry.
  @test_throws ArgumentError(msg("K[2]", NaN)) P.resonator_array(
    2, [1.0, 1.0], [1.0, NaN], [0.0, 0.0])
  @test_throws ArgumentError(msg("C[1]", -Inf)) P.resonator_array(
    1, [1.0], [1.0], [-Inf])
  # The direct ResonatorArray constructor holds validated ResonatorSingle
  # objects only, so it cannot bypass the contract.
  @test_throws MethodError P.ResonatorArray([1.0])
end

@testset "resonator_array" begin
  arr = P.resonator_array(3, 100.0, 500.0, 10.0; delta_domain_symbols=[:δ1, :δ2, :δ3])
  @test length(arr) == 3
  @test arr[1] isa P.ResonatorSingle
  @test arr[2].M == 100.0
  @test arr[3].ωn1 ≈ sqrt(500.0 / 100.0)

  # Vector variant
  arr2 = P.resonator_array(2, [100.0, 200.0], [500.0, 600.0], [10.0, 20.0]; delta_domain_symbols=[:δ1, :δ2])
  @test arr2[1].M == 100.0
  @test arr2[2].M == 200.0

  # N == 0 is disallowed
  @test_throws ArgumentError P.resonator_array(0, 100.0, 500.0, 10.0)
  @test_throws ArgumentError P.resonator_array(0, Float64[], Float64[], Float64[])
  @test_throws ArgumentError P.resonator_array(2, [100.0], [500.0, 600.0], [10.0, 20.0])
end

@testset "has_*_form traits for empty resonator array" begin
  empty_resn = P.ResonatorArray(P.ResonatorSingle[])
  @test !P.has_mass_form(empty_resn)
  @test !P.has_damping_form(empty_resn)
  @test !P.has_stiffness_form(empty_resn)
  @test !P.has_rhs_form(empty_resn)
end

@testset "ResonatorArray forcing opt-in (forced)" begin
  r = P.ResonatorSingle(M = 1.0, K = 2.0)
  # Default: no rhs form (backward compatible)
  @test !P.ResonatorArray([r]).forced
  @test !P.has_rhs_form(P.ResonatorArray([r]))
  @test !P.has_rhs_form(P.resonator_array(2, 1.0, 2.0, 0.0))
  @test !P.has_rhs_form(P.resonator_array(2, [1.0, 1.0], [2.0, 2.0], [0.0, 0.0]))
  # Opt-in
  @test P.has_rhs_form(P.ResonatorArray([r]; forced = true))
  @test P.has_rhs_form(P.ResonatorArray([r], true))
  @test P.has_rhs_form(P.resonator_array(2, 1.0, 2.0, 0.0; forced = true))
  @test P.has_rhs_form(P.resonator_array(2, [1.0, 1.0], [2.0, 2.0], [0.0, 0.0]; forced = true))
  @test !P.has_rhs_form(P.ResonatorArray(P.ResonatorSingle[]; forced = true))
end
